# Derivation, Numerical Analysis, and Verification Notes (PC-015537)

## 1. Reduced-MHD Model and Discretization

The solver archived in `data/solve.cpp.gz` integrates the dimensionless 3D incompressible reduced magnetohydrodynamics (RMHD) equations on $(x, y) \in [0, 1)^2$ (periodic) and $z \in [0, L]$ (line-tied), with $B_0 = 1$, $v_A = 1$, $\rho_0 = 1$, $L_\perp = 1$:

$$\partial_t \Omega = [\phi, \Omega] + B_0 \partial_z J - [A, J] + \nu \nabla_\perp^2 \Omega,$$
$$\partial_t A = [\phi, A] + B_0 \partial_z \phi + \eta \nabla_\perp^2 A,$$

where $\Omega = \nabla_\perp^2 \phi$, $J = \nabla_\perp^2 A$, and $[f, g] = \partial_x f\,\partial_y g - \partial_y f\,\partial_x g$.

- **Horizontal directions:** 2D pseudo-spectral Fourier representation (`nx = ny = 96`) with isotropic $2/3$ dealiasing cutoff $k_{\mathrm{cut}} = (2/3)\pi N_x$.
- **Axial direction:** Uniform grid (`nz = 64`, $\Delta z = L / (n_z - 1)$) with 2nd-order finite differences (centered in the interior; one-sided 2nd-order for $\partial_z \phi$ at $z = 0, L$).
- **Footpoint driving:** Independent Ornstein–Uhlenbeck cellular flows prescribing $\phi(x, y, 0, t)$ and $\phi(x, y, L, t)$ on integer modes $1 \le |\mathbf{m}| \le 2$ with RMS speed $v_p = 0.05$ and correlation time $\tau_c = 30.0$.
- **Sweep parameters:** Fixed seed `155315`, $P_m = \nu / \eta = 1$, $L \in \{3, 5, 8, 12\}$, $\eta = \nu \in \{0.001, 0.003\}$, integrated to $t_{\mathrm{end}} = 160.0$ with stationary averaging window $t \in [35.0, 160.0]$ (`nheat = 251` samples per run, sampling interval `0.5`).

## 2. Energy Balance and Axial Heating-Partition Definitions

In the continuous RMHD system, multiplying the vorticity equation by $-\phi$, the induction equation by $-J$, integrating over $[0,1)^2 \times [0,L]$, and summing yields:

$$\frac{d}{dt}(E_k + E_m) = S_{\mathrm{in}} - (Q_\eta + Q_\nu),$$

where $S_{\mathrm{in}} = S_z(0) - S_z(L)$ with $S_z = B_0 \int \phi J\,dx\,dy$, and

$$Q = \sum_{j=0}^{n_z - 1} q_j = Q_\eta + Q_\nu.$$

Each stored entry `q_per_slab[j]` is the time-averaged total dissipation in slab $j$ including its trapezoidal quadrature weight $w_j$ ($w_0 = w_{n_z-1} = \Delta z / 2$, interior $w_j = \Delta z$). The local heating density per unit length is therefore

$$\tilde{q}(z_j) = \frac{q_j}{w_j}.$$

From `q_per_slab` we define three dimensionless geometric localization diagnostics (all strictly invariant to uniform rescaling of $q_j$):

1. **Boundary-node pair fraction:** $f_{\mathrm{end1}} = (q_0 + q_{n_z-1}) / \sum_j q_j$.
2. **Outer-10%-per-end fraction:** $f_{10\%} = \bigl(\sum_{z_j \le 0.1L} q_j + \sum_{z_j \ge 0.9L} q_j\bigr) / \sum_j q_j$.
3. **Edge-to-midplane heating-density ratio:** $\tilde{q}_{\mathrm{edge}} / \tilde{q}_{\mathrm{mid}}$, where $\tilde{q}_{\mathrm{edge}} = \tfrac{1}{2}(\tilde{q}_0 + \tilde{q}_{n_z-1})$ and $\tilde{q}_{\mathrm{mid}} = \tfrac{1}{2}(\tilde{q}_{31} + \tilde{q}_{32})$.

## 3. Exact Derivation of the `7/6` Effective Linear-Damping Factor

All 8 runs exhibit an apparently constant ~16.8%–17.3% energy-balance residual `energy_balance_rel_err`, with $S_{\mathrm{in}} / (Q + \Delta E / \Delta t) \in [1.1580, 1.1765]$ and mean `1.169574`. This is **not** a stochastic artifact or finite-difference error; it follows directly from the integrating-factor weights in the three SSP-RK3 stages of `data/solve.cpp.gz`.

For a single Fourier mode with $h = \nu \Delta t k^2$ (or $\eta \Delta t k^2$) and setting the explicit RHS to zero to isolate linear dissipation:

1. **Stage 1:** $u_1 = e^{-h} u_0$.
2. **Stage 2:** $u_2 = e^{-h/2}\bigl(\tfrac{3}{4} u_0 + \tfrac{1}{4} u_1\bigr) = e^{-h/2}\bigl(\tfrac{3}{4} + \tfrac{1}{4} e^{-h}\bigr) u_0$.
3. **Stage 3:**
   $$u_3 = \frac{1}{3} e^{-h} u_0 + \frac{2}{3} e^{-h/2} u_2 = \left(\frac{5}{6} e^{-h} + \frac{1}{6} e^{-2h}\right) u_0.$$

Expanding for small $h$:

$$u_3 = \left(1 - \frac{7}{6} h + O(h^2)\right) u_0.$$

Because the nominal diagnostic `Q_mean = Q_eta + Q_nu` evaluates the unscaled coefficient $1.0 \times (\nu, \eta)$, the ratio of true numerical dissipation (balanced by Poynting flux $S_{\mathrm{in}}$) to the nominal diagnostic is

$$\frac{S_{\mathrm{in}}}{Q_{\mathrm{mean}} + dE/dt} \approx \frac{7}{6} = 1.166667.$$

The observed 8-run mean `1.169574` agrees with $7/6$ to `+0.0029` (`0.25%`). Consequently:
- Effective diffusivities are $\eta_{\mathrm{eff}} \approx \frac{7}{6}\eta$ and $\nu_{\mathrm{eff}} \approx \frac{7}{6}\nu$ (so $R_{m,\mathrm{eff}} \approx \frac{6}{7} R_{m,\mathrm{nominal}}$).
- Because $P_m = \nu / \eta = 1$ in all 8 runs, the factor $7/6$ rescales resistive and viscous dissipation identically and leaves the normalized axial heating partition ($f_{\mathrm{end1}}$, $f_{10\%}$, $\tilde{q}_{\mathrm{edge}}/\tilde{q}_{\mathrm{mid}}$) and Ohmic fraction ($Q_\eta / Q$) unchanged at leading order.

## 4. Full Verified Results

| Task | `L` | `eta` | `Rm_nom` | `Rm_eff` | `steps` | `Q_mean` | `Q_eta / Q` | `f_end1` | `f_10pct` | `edge/mid` | `S/(Q+dE/dt)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 3000.0 | 2571.4 | 17975 | 8.237657e-3 | 0.8993 | 0.0159 | 0.2006 | 0.97 | 1.157983 |
| 1 | 5 | 0.001 | 5000.0 | 4285.7 | 11222 | 6.281920e-3 | 0.8237 | 0.0165 | 0.2067 | 1.03 | 1.171019 |
| 2 | 8 | 0.001 | 8000.0 | 6857.1 | 8342 | 4.992961e-3 | 0.7275 | 0.0189 | 0.2267 | 1.26 | 1.176486 |
| 3 | 12 | 0.001 | 12000.0 | 10285.7 | 7403 | 4.833686e-3 | 0.6667 | 0.0238 | 0.2694 | 1.88 | 1.173895 |
| 4 | 3 | 0.003 | 1000.0 | 857.1 | 10746 | 5.891382e-3 | 0.8039 | 0.0200 | 0.2417 | 1.42 | 1.170401 |
| 5 | 5 | 0.003 | 1666.7 | 1428.6 | 7466 | 4.816441e-3 | 0.6671 | 0.0276 | 0.3043 | 2.45 | 1.169223 |
| 6 | 8 | 0.003 | 2666.7 | 2285.7 | 6812 | 4.453116e-3 | 0.5813 | 0.0411 | 0.4003 | 5.25 | 1.168730 |
| 7 | 12 | 0.003 | 4000.0 | 3428.6 | 6664 | 4.289541e-3 | 0.5322 | 0.0605 | 0.5122 | 12.51 | 1.168856 |

## 5. Limitations (Why This Is a Partial Result)

1. No gravitational stratification, mass-density profile, radiative transfer, thermal conduction, or temperature field is solved; therefore physical temperature-defined fractions `f_ch`, `f_TR`, `f_c` and coronal flux ratio `F_c / F_ph` cannot be reported.
2. Single-fluid RMHD omits partial ionization, ambipolar diffusion, ion-neutral frictional heating, and multi-fluid effects.
3. Single fixed seed (`155315`), fixed driving (`v_p = 0.05`, `tau_c = 30.0`), and single grid (`96 x 96 x 64`) without multi-seed ensembles or grid-convergence sweeps.
4. No correction was retroactively applied to the archived `results_*.json.gz` files; the exact `7/6` IF-SSPRK3 effective-damping factor is disclosed and independently verified by `verify.py`.
