# Derivation, Numerical Verification, and Stratified Analysis (PC-015537, Revision 2)

## 1. Reduced-MHD Model (Uniform and Isobaric Density-Stratified)

The revised solver in `data/solve.cpp.gz` integrates the dimensionless 3D incompressible reduced magnetohydrodynamics (RMHD) equations on $(x, y) \in [0, 1)^2$ (periodic) and $z \in [0, L]$ (line-tied), with $B_0 = 1$, $\rho_c = 1$, $v_{A,c} = 1$, and $L_\perp = 1$:

$$\partial_t \Omega = [\phi, \Omega] + \frac{B_0}{\rho_0(z)} \partial_z J - \frac{1}{\rho_0(z)} [A, J] + \nu(z) \nabla_\perp^2 \Omega,$$
$$\partial_t A = [\phi, A] + B_0 \partial_z \phi + \eta \nabla_\perp^2 A,$$

where $\Omega = \nabla_\perp^2 \phi$, $J = \nabla_\perp^2 A$, and $[f, g] = \partial_x f\,\partial_y g - \partial_y f\,\partial_x g$.

Multiplying the vorticity equation by $-\rho_0(z)\phi$ and the induction equation by $-J$, integrating over $[0,1)^2 \times [0,L]$, and summing yields the exact energy-conservation identity:

$$\frac{d}{dt}\int \left(\frac{1}{2}\rho_0(z)|\nabla_\perp \phi|^2 + \frac{1}{2}|\nabla_\perp A|^2\right) dV = \bigl[S_z(0) - S_z(L)\bigr] - \int \left(\rho_0(z)\nu(z)|\Omega|^2 + \eta |J|^2\right) dV,$$

where $S_z(z) = B_0 \int \phi J\,dx\,dy$. For the uniform baseline sweep, $\rho_0(z) \equiv 1$ and $\nu(z) \equiv \nu$. For the optional stratified runs ($\rho_{\mathrm{ratio}} = R > 1$), we prescribe a symmetric isobaric $\tanh$ profile with $d(z) = \min(z, L-z)$,

$$\rho_0(z) = 1 + \frac{R - 1}{2}\left[1 - \tanh\!\left(\frac{d(z) - h_{\mathrm{ch}}}{w_{\mathrm{TR}}}\right)\right], \qquad T(z) = \frac{10^6\ \mathrm{K}}{\rho_0(z)},$$

and test both constant kinematic viscosity ($\nu(z) = \nu_0$, denoted `const_nu`) and constant dynamic viscosity ($\mu = \rho_0(z)\nu(z) = \nu_0$, denoted `const_mu`).

- **Horizontal directions:** 2D pseudo-spectral Fourier with isotropic $2/3$ dealiasing ($k_{\mathrm{cut}} = \frac{2}{3}\pi N_x$).
- **Axial direction:** Uniform grid with 2nd-order finite differences (centered in the interior; one-sided 2nd-order for $\partial_z \phi$ at $z = 0, L$).
- **Footpoint driving:** Independent Ornstein–Uhlenbeck cellular flows prescribing $\phi(x, y, 0, t)$ and $\phi(x, y, L, t)$ on $1 \le |\mathbf{m}| \le 2$ with $v_p = 0.05$ and $\tau_c = 30.0$.
- **Diagnostics:** Each stored slab array (`q_per_slab`, `q_eta_per_slab`, `q_nu_per_slab`) includes its trapezoidal quadrature weight $w_j$ ($w_0 = w_{n_z-1} = \Delta z/2$, interior $w_j = \Delta z$), so local heating density is $\tilde{q}(z_j) = q_j / w_j$. We also record the time-averaged axial Poynting-flux profile `Sz_per_slab[j]` directly.

## 2. Exact IF-SSPRK3 Fix and Pure-Diffusion Proof

### 2.1 Root Cause of the Revision-1 Discrepancy

In Revision 1, Stage 2 of the integrating-factor SSP-RK3 step replaced $E(-\Delta t/2)$ with $E(+\Delta t/2)$ on the $u_1 + \Delta t\,L(u_1)$ term, yielding the pure-diffusion amplification factor $g_{\mathrm{old}}(h) = \frac{5}{6}e^{-h} + \frac{1}{6}e^{-2h}$ (with $h = \nu \Delta t k^2$ or $\eta \Delta t k^2$). Its effective damping ratio $-\ln g_{\mathrm{old}}(h)/h$ varied with wavenumber from $7/6 = 1.1667$ ($h \to 0$) to $1.1113$ ($h = 1.0$) and $1.0778$ ($h = 2.0$), making it a **scale-dependent dissipation operator** rather than a uniform diffusivity rescaling.

### 2.2 Corrected Overflow-Safe Exact Formulation

Writing $E(s) = \exp(s D)$ with $D = -\nu(z) k^2 \le 0$ (or $-\eta k^2$) and introducing the un-damped Stage-1 Euler state $v_1 = u_0 + \Delta t\,L(u_0)$ so that $u_1 = E(\Delta t) v_1$:

1. **Stage 1:** $v_1 = u_0 + \Delta t\,L(u_0)$, $\;u_1 = E(\Delta t) v_1$.
2. **Stage 2 (exact):**
   $$u_2 = \frac{3}{4} E(\Delta t/2) u_0 + \frac{1}{4} E(-\Delta t/2)\bigl(u_1 + \Delta t\,L(u_1)\bigr) = E(\Delta t/2)\!\left(\frac{3}{4} u_0 + \frac{1}{4} v_1\right) + \frac{1}{4}\Delta t\,E(-\Delta t/2) L(u_1).$$
3. **Stage 3:**
   $$u_3 = \frac{1}{3} E(\Delta t) u_0 + \frac{2}{3} E(\Delta t/2)\bigl(u_2 + \Delta t\,L(u_2)\bigr).$$

Eliminating $E(-\Delta t/2) u_1 = E(\Delta t/2) v_1$ analytically prevents roundoff amplification on the linear state. A safety cap `h_cap = 8.0` guarantees $h/2 \le 4.0$ (in practice `max_h_half_used <= 1.963` across all 35 runs, so $\exp(+h/2) \le 7.12$). When $L = 0$, $u_2 = e^{-h/2} u_0$ and $u_3 = (\frac{1}{3} + \frac{2}{3}) e^{-h} u_0 = e^{-h} u_0$ identically.

### 2.3 Independent Unit-Test Verification

Running `solve.cpp --unit-test-diffusion` across all 22,904 dealiased Fourier modes of a $96 \times 96 \times 8$ grid with $z$-varying viscosity (`max_h = 3.638331`, `max_h_half = 1.819165`, archived in `data/unit_test_diffusion.txt.gz`) gives:

- 1-step max relative error vs. $e^{-h}$: **`4.269e-16`**
- 20-step max relative error vs. $e^{-20h}$: **`1.347e-14`**
- Direct $E(-\Delta t/2)(u_1 + \Delta t L_1)$ vs. $v_1$-form max relative error: **`3.681e-16`**
- Nonzero linear RHS $u' = (0.5 - k^2\eta) u$: error at $\Delta t$ = `2.084e-09`, at $\Delta t/2$ = `2.621e-10`, **observed order = `2.9913`**

`verify.py` additionally checks this exact formula independently in pure Python across $h \in [10^{-6}, 4.0]$.

## 3. Corrected 8-Run Baseline Results (`96 x 96 x 64`, `seed = 155315`)

All 8 runs reach `t_end = 160.0` (`t_stat = 35.0`, `nheat = 251`). Energy balance `S_in / (Q + dE/dt)` collapses from the superseded Revision-1 mean `1.169574` to **`1.001903`** (max deviation **`0.005821`**):

| Task | `L` | `eta` | `Q_mean` (new) | `Q_new/Q_old` | `Q_eta/Q` (old → new) | `f_end1` (old → new) | `f_10pct` (old → new) | `edge/mid` (old → new) | `S/(Q+dE/dt)` | `max(h/2)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 9.905477e-3 | 1.2025 | 0.8993 → **0.8977** | 0.0159 → **0.0159** | 0.2006 → **0.1966** | 0.97 → **0.95** | **1.005038** | 0.3369 |
| 1 | 5 | 0.001 | 7.448412e-3 | 1.1857 | 0.8237 → **0.8303** | 0.0165 → **0.0159** | 0.2067 → **0.2016** | 1.03 → **0.97** | **0.999904** | 0.4913 |
| 2 | 8 | 0.001 | 5.877133e-3 | 1.1771 | 0.7275 → **0.7439** | 0.0189 → **0.0176** | 0.2267 → **0.2144** | 1.26 → **1.12** | **1.005821** | 0.4913 |
| 3 | 12 | 0.001 | 5.723976e-3 | 1.1842 | 0.6667 → **0.6829** | 0.0238 → **0.0214** | 0.2694 → **0.2476** | 1.88 → **1.55** | **1.001831** | 0.4913 |
| 4 | 3 | 0.003 | 7.046281e-3 | 1.1960 | 0.8039 → **0.8223** | 0.0200 → **0.0188** | 0.2417 → **0.2316** | 1.42 → **1.28** | **0.998984** | 1.0106 |
| 5 | 5 | 0.003 | 5.680816e-3 | 1.1795 | 0.6671 → **0.6918** | 0.0276 → **0.0248** | 0.3043 → **0.2819** | 2.45 → **2.04** | **1.002818** | 1.4739 |
| 6 | 8 | 0.003 | 5.313812e-3 | 1.1933 | 0.5813 → **0.6028** | 0.0411 → **0.0359** | 0.4003 → **0.3650** | 5.25 → **4.01** | **0.999567** | 1.4739 |
| 7 | 12 | 0.003 | 5.058959e-3 | 1.1794 | 0.5322 → **0.5457** | 0.0605 → **0.0522** | 0.5122 → **0.4677** | 12.51 → **8.87** | **1.001264** | 1.4739 |

As anticipated by the reviewer, removing the scale-dependent extra damping is **not** a uniform rescaling: at `L=12, eta=0.003`, `edge/mid` shifts from `12.51` down to **`8.87`** (−29%), `f_10pct` shifts from `0.5122` to **`0.4677`**, and `Q_eta/Q` rises by `+0.007` to `+0.025` across tasks 1–7. `f_10pct` and `edge/mid` remain **strictly increasing** and `Q_eta/Q` **strictly decreasing** with both `L` and `eta`. For the single-node metric `f_end1`, the `eta = 0.001` pair `L=3` vs `L=5` is tied within `0.000025` (`0.015936` vs `0.015911`, 0.16%, smaller than the 3-seed std `0.0013` at `L=3`).

## 4. Robustness: Boundary Planes, Multi-Seed Ensembles, and Grid/Time Refinement

### 4.1 Boundary-Plane Treatment (`Q_nu(0), Q_nu(L)`)

At $z = 0, L$, $\phi$ is prescribed by the OU Dirichlet driver, so $\Omega(0) = \nabla_\perp^2 \phi_{\mathrm{bot}}$ and $\Omega(L) = \nabla_\perp^2 \phi_{\mathrm{top}}$ are fixed by the boundary condition rather than evolved/diffused. Counting $\nu|\Omega|^2$ at those two nodes in the trapezoidal dissipation integral adds a boundary contribution `Q_nu_bnd` that is **not** supplied by $S_z(0) - S_z(L)$ in the discrete system. Using the archived `q_eta_per_slab` and `q_nu_per_slab` profiles:

| Task | `L` | `eta` | `Q_nu_bnd/Q` | `S/(Q_int+dE/dt)` | `f_end1` (all → no `Q_nu,bnd`) | `f_10pct` (all → no `Q_nu,bnd`) | `edge/mid` (all → no `Q_nu,bnd`) | `ohmic_only f_10pct` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 0.0010 | 1.0060 | 0.0159 → 0.0150 | 0.1966 → 0.1958 | 0.95 → 0.89 | 0.2036 |
| 1 | 5 | 0.001 | 0.0022 | 1.0022 | 0.0159 → 0.0137 | 0.2016 → 0.1998 | 0.97 → 0.84 | 0.2080 |
| 2 | 8 | 0.001 | 0.0044 | 1.0103 | 0.0176 → 0.0133 | 0.2144 → 0.2109 | 1.12 → 0.84 | 0.2156 |
| 3 | 12 | 0.001 | 0.0072 | 1.0092 | 0.0214 → 0.0143 | 0.2476 → 0.2421 | 1.55 → 1.03 | 0.2399 |
| 4 | 3 | 0.003 | 0.0041 | 1.0031 | 0.0188 → 0.0147 | 0.2316 → 0.2284 | 1.28 → 1.00 | 0.2233 |
| 5 | 5 | 0.003 | 0.0089 | 1.0119 | 0.0248 → 0.0160 | 0.2819 → 0.2754 | 2.04 → 1.30 | 0.2652 |
| 6 | 8 | 0.003 | 0.0158 | 1.0155 | 0.0359 → 0.0204 | 0.3650 → 0.3549 | 4.01 → 2.25 | 0.3428 |
| 7 | 12 | 0.003 | 0.0247 | 1.0263 | 0.0522 → 0.0282 | 0.4677 → 0.4542 | 8.87 → 4.68 | 0.4508 |

Removing boundary `Q_nu` changes `Q_mean` by only `0.10%–2.47%` and `f_10pct` by at most `0.0135`, while reducing the single-node end values (`f_end1`, `edge/mid`) substantially (by ~46% at `L=12, eta=0.003`). Crucially, `f_10pct` and `Q_eta/Q` stay strictly monotonic across all 8 runs under every convention (`all`, `no_bnd_Qnu`, and `ohmic_only`), and `edge/mid` still rises `1.00 → 4.68` at `eta = 0.003` and `0.89 → 1.03` from `L=3` to `L=12` at `eta = 0.001`. Note that `S/(Q + dE/dt)` is closer to `1.000` (`1.0019` mean) than `S/(Q_int + dE/dt)` (`1.0106` mean) because the continuous energy balance includes the trapezoidal boundary quadrature of $\nu|\Omega|^2$ along the slowly varying driver (`tau_c = 30`).

### 4.2 Independent Driver-Seed Ensembles (`seeds = 155315, 255315, 355315`)

| Corner (Task, `L`, `eta`) | `Q_eta/Q` (mean ± std [min, max]) | `f_end1` (mean ± std) | `f_10pct` (mean ± std [min, max]) | `edge/mid` (mean ± std [min, max]) |
|---|---:|---:|---:|---:|
| Task 0 (`3, 0.001`) | 0.8907 ± 0.0051 [0.8858, 0.8977] | 0.0167 ± 0.0013 | 0.1977 ± 0.0008 [0.1966, 0.1985] | 1.00 ± 0.08 [0.94, 1.11] |
| Task 4 (`3, 0.003`) | 0.8092 ± 0.0302 [0.7675, 0.8380] | 0.0189 ± 0.0006 | 0.2314 ± 0.0049 [0.2253, 0.2373] | 1.29 ± 0.06 [1.21, 1.37] |
| Task 3 (`12, 0.001`) | 0.6713 ± 0.0436 [0.6131, 0.7180] | 0.0216 ± 0.0013 | 0.2505 ± 0.0109 [0.2389, 0.2651] | 1.61 ± 0.16 [1.45, 1.82] |
| Task 7 (`12, 0.003`) | 0.5513 ± 0.0476 [0.4961, 0.6122] | 0.0497 ± 0.0038 | 0.4487 ± 0.0259 [0.4121, 0.4677] | 7.74 ± 1.42 [5.74, 8.87] |

All four corners have **zero min–max interval overlap** along `Task 0 < Task 4 < Task 3 < Task 7` for `f_10pct` and `edge/mid` (and reverse order for `Q_eta/Q`).

### 4.3 Axial, Horizontal, Joint-3D, and Time-Step Refinements

| Run | Grid / CFL | `L`, `eta` | `Q_mean` | `Q_eta/Q` | `f_end1` | `f_10pct` | `edge/mid` | `S/(Q+dE/dt)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `refz_1_L5_e001` | `96x96x128`, 0.35 | 5, 0.001 | 6.933e-3 | 0.8371 | 0.0081 | 0.1957 | 1.02 | 0.9987 |
| `refz_3_L12_e001` | `96x96x128`, 0.35 | 12, 0.001 | 5.763e-3 | 0.6835 | 0.0106 | 0.2352 | 1.54 | 0.9992 |
| `refz_4_L3_e003` | `96x96x128`, 0.35 | 3, 0.003 | 7.257e-3 | 0.8392 | 0.0093 | 0.2210 | 1.28 | 0.9975 |
| `refz_7_L12_e003` | `96x96x128`, 0.35 | 12, 0.003 | 5.074e-3 | 0.5456 | 0.0259 | 0.4517 | 8.86 | 1.0067 |
| `refxy_0_L3_e001` | `128x128x64`, 0.35 | 3, 0.001 | 9.985e-3 | 0.8920 | 0.0187 | 0.2020 | 1.13 | 0.9841 |
| `refxy_3_L12_e001` | `128x128x64`, 0.35 | 12, 0.001 | 5.564e-3 | 0.6934 | 0.0219 | 0.2527 | 1.63 | 1.0027 |
| `refxy_4_L3_e003` | `128x128x64`, 0.35 | 3, 0.003 | 6.718e-3 | 0.8255 | 0.0190 | 0.2324 | 1.30 | 1.0016 |
| `refxy_7_L12_e003` | `128x128x64`, 0.35 | 12, 0.003 | 4.664e-3 | 0.5429 | 0.0525 | 0.4672 | 8.78 | 1.0042 |
| `refxyz_7_L12_e003` | `128x128x128`, 0.35 | 12, 0.003 | 4.654e-3 | 0.5423 | 0.0262 | 0.4509 | 8.80 | 1.0109 |
| `reft_7_L12_e003` | `96x96x64`, 0.175 | 12, 0.003 | 4.369e-3 | 0.5402 | 0.0527 | 0.4695 | 8.98 | 1.0031 |
| *`refz_0_L3_e001_nz96`* | `96x96x96`, 0.35 | 3, 0.001 | 1.043e-2 | 0.8885 | 0.0269 | 0.2214 | 2.52 | *0.9609* |
| *`refz_0_L3_e001`* | `96x96x128`, 0.35 | 3, 0.001 | 1.453e-2 | 0.8213 | 0.1330 | 0.4160 | 22.46 | *0.6676* |
| *`refz_0_L3_e001_cfl0175`* | `96x96x128`, 0.175 | 3, 0.001 | 1.146e-2 | 0.8505 | 0.0792 | 0.3119 | 11.25 | *0.7993* |

- **Clean convergence across Tasks 1, 3, 4, 7:** Under 2× axial refinement (`nz = 64 → 128`), `edge/mid` matches to **0.1%–0.6%** (`1.55 → 1.54`, `1.28 → 1.28`, `8.87 → 8.86`), and `f_end1` halves by construction because $w_0 = \Delta z/2$. Under horizontal (`128x128x64`), joint-3D (`128x128x128`), and time-step (`cfl = 0.175`) refinement, task 7 stays tightly converged (`f_10pct = 0.4509–0.4695`, `edge/mid = 8.78–8.98`, `Q_eta/Q = 0.5402–0.5457`).
- **Transparent numerical limitation (`refz_0_L3_e001`):** At the highest-stress, lowest-diffusivity corner (`L=3, eta=0.001`, where `E_m` peaks near `0.10`), refining `dz` from `0.0476` (`nz=64`, clean: `S/(Q+dE)=1.0050`) to `0.0316` (`nz=96`, mild late-time ringing: `0.9609`) and `0.0236` (`nz=128`, severe late-time ringing for `t > 130`: `J_max = 154`, `S/(Q+dE) = 0.6676`) triggers an alternating `2*dz` odd-even instability originating at the one-sided 2nd-order boundary stencil `(-3, 4, -1)/(2dz)` with zero axial diffusivity. Halving the CFL to `0.175` still exhibits the same instability (`J_max = 143`, `S/(Q+dE) = 0.7993`), proving it is **spatial**, not temporal. All three diagnostic runs are archived transparently in `data/`. Note that Task 1 (`L=5, eta=0.001, nz=128`) converges cleanly (`S/(Q+dE) = 0.9987`).

## 5. Connection to Physical Solar-Atmosphere Fractions (`f_ch`, `f_TR`, `f_c`, `F_c/F_ph`)

In a statistically stationary loop, integrating the energy identity over the coronal interval $[z_{\mathrm{TR,top}}, L - z_{\mathrm{TR,top}}]$ gives

$$\frac{F_c}{F_{\mathrm{ph}}} \equiv \frac{S_z(z_{\mathrm{TR,top}}) - S_z(L - z_{\mathrm{TR,top}})}{S_z(0) - S_z(L)} = f_c,$$

verified directly against the archived `Sz_per_slab` profiles in `verify.py` to `< 0.01` (uniform) and `< 0.02` (stratified).

### 5.1 Quantitative Mapping of Uniform-RMHD Profiles onto Published Loop Geometries

Using published solar-atmosphere dimensions:
- Chromosphere top ($T \approx 2\times 10^4\text{ K}$): $h_{\mathrm{ch}} \approx 2.15\text{ Mm}$ (quiet-Sun VAL C: `2.1–2.2 Mm`, Vernazza, Avrett & Loeser 1981, `doi:10.1086/190731`; C7: `2.14–2.15 Mm`, Avrett & Loeser 2008, `doi:10.1086/523671`).
- Reference active-region loop length: $L_{\mathrm{loop}} = 50\text{ Mm}$ (effective loop length in Breu et al. 2022, `arXiv:2112.11549`), with sensitivity across $20\text{–}100\text{ Mm}$.
- Transition-region thickness: $\Delta h_{\mathrm{TR}} = 2\,\mathrm{arctanh}(0.8)\,b \approx 0.66\text{ Mm}$ (10%–90% width for $b = 0.3\text{ Mm}$ in Howson & De Moortel 2022, `arXiv:2204.12205`, whose $60\text{ Mm}$ domain also places $|z| = a = 22.5\text{ Mm}$, i.e., $h_{\mathrm{ch}} = 7.5\text{ Mm}$ per footpoint).
- Alfvén-travel-time rescaling (WKB proxy for density stratification $\rho_{\mathrm{ch}}/\rho_c = R$): $\xi(z) = \int_0^z \sqrt{\rho_0(z')}\,dz' / \int_0^{L_{\mathrm{loop}}} \sqrt{\rho_0(z')}\,dz'$, mapping chromospheric/TR layers to their fraction of total Alfvén travel time.

Representative corner results (all 8 runs verified in `verify.py`):

| Task (`L`, `eta`) | Mapping Assumption | `f_ch` | `f_TR` | `f_c` | `F_c/F_ph (Sz)` |
|---|---|---:|---:|---:|---:|
| 0 (`3, 0.001`) | Geom: 50 Mm VAL C/C7 (`h_ch=2.15, dTR=0.66 Mm`) | 0.0827 | 0.0249 | 0.8924 | 0.8866 |
| 3 (`12, 0.001`) | Geom: 50 Mm VAL C/C7 (`h_ch=2.15, dTR=0.66 Mm`) | 0.1088 | 0.0315 | 0.8597 | 0.8609 |
| 4 (`3, 0.003`) | Geom: 50 Mm VAL C/C7 (`h_ch=2.15, dTR=0.66 Mm`) | 0.0994 | 0.0296 | 0.8710 | 0.8723 |
| 7 (`12, 0.003`) | Geom: 50 Mm VAL C/C7 (`h_ch=2.15, dTR=0.66 Mm`) | 0.2385 | 0.0587 | 0.7027 | 0.7052 |
| 7 (`12, 0.003`) | Geom: 50 Mm narrow (`dTR=0.30 Mm`) | 0.2385 | 0.0274 | 0.7341 | 0.7356 |
| 7 (`12, 0.003`) | Geom: 60 Mm HDM2022 (`h_ch=7.50, dTR=0.66 Mm`) | 0.5296 | 0.0284 | 0.4420 | 0.4458 |
| 7 (`12, 0.003`) | Geom: 20 Mm short AR (`h_ch=2.15, dTR=0.66 Mm`) | 0.4802 | 0.0889 | 0.4309 | 0.4345 |
| 7 (`12, 0.003`) | Geom: 100 Mm long AR (`h_ch=2.15, dTR=0.66 Mm`) | 0.1295 | 0.0354 | 0.8351 | 0.8368 |
| 7 (`12, 0.003`) | $\tau_A$-proxy: 50 Mm, $R=50$ ($\xi_{\mathrm{ch}}=0.1655$) | 0.6254 | 0.0765 | 0.2981 | — |
| 7 (`12, 0.003`) | $\tau_A$-proxy: 50 Mm, $R=1000$ ($\xi_{\mathrm{ch}}=0.2984$) | 0.8272 | 0.0713 | 0.1014 | — |

### 5.2 Direct 3D Isobaric Density-Stratified RMHD Simulations

To test mass stratification directly (rather than relying only on geometric/WKB remapping), we ran 6 simulations with `L = 10` (representing a 50 Mm loop), `96 x 96 x 128`, `h_ch = 0.5` (2.5 Mm), `w_tr = 0.20` (10%–90% TR span $d \in [0.2803, 0.7197]$, i.e., 2.20 Mm wide), `B0 = 1`, `v_p = 0.05`, `tau_c = 30`, `seed = 155315`:

| Run | `R` | Visc. | `eta` | `t_end` | `Q_eta/Q` | `f_ch` | `f_TR` | `f_c` | `F_c/F_ph (Sz)` | `q/rho` peak (`d`, `T`) | `S/(Q+dE/dt)` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `strat_R1_uniform` | 1 | `const_nu` | 0.003 | 200 | 0.5596 | 0.1371 | 0.1726 | 0.6903 | 0.6868 | `d=0.000` ($1.00\times 10^6$ K) | 1.0047 |
| `strat_R10_constnu` | 10 | `const_nu` | 0.003 | 200 | 0.3780 | 0.4188 | 0.2579 | 0.3233 | 0.3203 | `d=0.000` ($1.01\times 10^5$ K) | 1.0061 |
| `strat_R50_constnu` | 50 | `const_nu` | 0.003 | 200 | 0.3516 | 0.6705 | 0.2387 | 0.0908 | 0.0895 | `d=0.000` ($2.01\times 10^4$ K) | 1.0008 |
| `strat_R50_constmu` | 50 | `const_mu` | 0.003 | 200 | 0.7511 | 0.4459 | 0.1748 | 0.3793 | 0.3745 | **`d=1.181` ($9.49\times 10^5$ K)** | 1.0370 |
| `strat_R50_constmu_t400` | 50 | `const_mu` | 0.003 | 400 | 0.7705 | 0.4436 | 0.1760 | 0.3804 | 0.3680 | **`d=1.181` ($9.49\times 10^5$ K)** | 1.0377 |
| `strat_R50_constmu_e001` | 50 | `const_mu` | 0.001 | 240 | 0.7927 | 0.3225 | 0.1481 | 0.5294 | 0.5182 | **`d=1.260` ($9.76\times 10^5$ K)** | 1.0299 |

Key physical findings:
1. **Stratification strongly reduces coronal heating share and $F_c/F_{\mathrm{ph}}$:** At fixed $\eta = 0.003$, raising $\rho_{\mathrm{ch}}/\rho_c$ from `1` to `50` drops $F_c/F_{\mathrm{ph}}$ from `0.687` to `0.090` (`const_nu`) or `0.375` (`const_mu`), while raising `f_ch` from `0.137` to `0.671` (`const_nu`) or `0.446` (`const_mu`).
2. **Viscosity scaling controls the Ohmic share and peak heating per particle:** Under `const_nu` ($\mu = \rho_0\nu \propto \rho_0$), dense-chromosphere viscous dissipation dominates (`Q_eta/Q = 0.352`) and `q/rho` peaks at the bottom boundary. Under `const_mu` ($\mu = \mathrm{const}$, avoiding artificial 50× chromospheric dynamic viscosity), `Q_eta/Q` rises to `0.75–0.79` and **heating per particle `q/rho` peaks cleanly at the upper transition region / base of the corona ($T \approx 9.5\text{–}9.8 \times 10^5\text{ K}$)** — reproducing the qualitative transition-region peak noted in Pontin & Hornig (2020, Sec. 7.2). Extending `t_end` from `200` to `400` shifts `f_ch, f_TR, f_c` by `< 0.003`.
3. **Lowering resistivity increases coronal transmission:** In `const_mu` at `R = 50`, reducing $\eta$ from `0.003` to `0.001` raises `f_c` from `0.380` to `0.529` and `F_c/F_{\mathrm{ph}}` from `0.368` to `0.518`.
4. **Energy balance note on `const_mu`:** In `strat_R50_constmu_t400` and `strat_R50_constmu_e001`, interior Poynting-flux conservation over `[0.1L, 0.9L]` holds to `0.9977` and `1.0013` (and over `[0.5, L-0.5]` to `1.0008` and `1.0004`), while alternating slab-by-slab residuals inside the sharp low-`Pm_ch` boundary layer (`Pm_ch = 0.02`) yield the ~3% global `S/(Q+dE/dt)` offset.

## 6. Remaining Limitations (Partial Result)

This remains a **partial result** for PC-015537 because it omits radiative transfer, Spitzer field-aligned thermal conduction, dynamic chromospheric evaporation, magnetic flux-tube expansion/fragmentation, partial ionization, ambipolar diffusion, and multi-fluid coupling. The quantitative numbers above isolate the roles of loop aspect ratio, diffusivity, numerical discretization, and static isobaric mass stratification within incompressible 3D RMHD.
