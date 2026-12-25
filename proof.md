# Derivation, Linear Baseline Comparison, and Stratified Analysis (PC-015537, Revision 3)

## 1. Reduced-MHD Model and Linearized Baseline

The solver in `data/solve.cpp.gz` integrates the dimensionless 3D incompressible reduced magnetohydrodynamics (RMHD) equations on $(x, y) \in [0, 1)^2$ (periodic) and $z \in [0, L]$ (line-tied), with $B_0 = 1$, $\rho_c = 1$, $v_{A,c} = 1$, and $L_\perp = 1$:

$$\partial_t \Omega = \underbrace{[\phi, \Omega] - \frac{1}{\rho_0(z)} [A, J]}_{\text{switched off if }\texttt{--linear}} + \frac{B_0}{\rho_0(z)} \partial_z J + \nu(z) \nabla_\perp^2 \Omega,$$
$$\partial_t A = \underbrace{[\phi, A]}_{\text{switched off if }\texttt{--linear}} + B_0 \partial_z \phi + \eta \nabla_\perp^2 A,$$

where $\Omega = \nabla_\perp^2 \phi$, $J = \nabla_\perp^2 A$, and $[f, g] = \partial_x f\,\partial_y g - \partial_y f\,\partial_x g$.

Multiplying the vorticity equation by $-\rho_0(z)\phi$ and the induction equation by $-J$, integrating over $[0,1)^2 \times [0,L]$, and summing yields the exact energy-conservation identity (identical for both nonlinear and linearized systems, because all Poisson brackets cancel upon integration):

$$\frac{d}{dt}\int \left(\frac{1}{2}\rho_0(z)|\nabla_\perp \phi|^2 + \frac{1}{2}|\nabla_\perp A|^2\right) dV = \bigl[S_z(0) - S_z(L)\bigr] - \int \left(\rho_0(z)\nu(z)|\Omega|^2 + \eta |J|^2\right) dV,$$

where $S_z(z) = B_0 \int \phi J\,dx\,dy$. For the uniform baseline sweep, $\rho_0(z) \equiv 1$ and $\nu(z) \equiv \nu$. For the stratified runs ($\rho_{\mathrm{ratio}} = R > 1$), we prescribe a symmetric isobaric $\tanh$ profile with $d(z) = \min(z, L-z)$,

$$\rho_0(z) = 1 + \frac{R - 1}{2}\left[1 - \tanh\!\left(\frac{d(z) - h_{\mathrm{ch}}}{w_{\mathrm{TR}}}\right)\right], \qquad T(z) = \frac{10^6\ \mathrm{K}}{\rho_0(z)},$$

and test both constant kinematic viscosity ($\nu(z) = \nu_0$, denoted `const_nu`) and constant dynamic viscosity ($\mu = \rho_0(z)\nu(z) = \nu_0$, denoted `const_mu`).

- **Horizontal directions:** 2D pseudo-spectral Fourier with isotropic $2/3$ dealiasing ($k_{\mathrm{cut}} = \frac{2}{3}\pi N_x$).
- **Axial direction:** Uniform grid with 2nd-order finite differences (centered in the interior; one-sided 2nd-order for $\partial_z \phi$ at $z = 0, L$).
- **Footpoint driving:** Independent Ornstein–Uhlenbeck cellular flows prescribing $\phi(x, y, 0, t)$ and $\phi(x, y, L, t)$ on $1 \le |\mathbf{m}| \le 2$ with $v_p = 0.05$ and $\tau_c = 30.0$.
- **Linearized baseline (`--linear`):** Revision 3 adds an optional `--linear` flag that disables only the three nonlinear Poisson bracket terms while leaving the driver spectrum, seed, $\eta$, $\nu(z)$, $\rho_0(z)$, dealiasing, and exact IF-SSPRK3 integrator unchanged. With `--linear` off, a replay of baseline Task 7 (`L = 12, eta = nu = 0.003`) reproduces the archived Revision-2 output bit-for-bit (`max |dq_slab| = 0.000e+00`, `steps = 6709`, `Q_mean = 5.0589590090e-03`).
- **Diagnostics:** Each stored slab array (`q_per_slab`, `q_eta_per_slab`, `q_nu_per_slab`) includes its trapezoidal quadrature weight $w_j$ ($w_0 = w_{n_z-1} = \Delta z/2$, interior $w_j = \Delta z$), so local heating density is $\tilde{q}(z_j) = q_j / w_j$. We report both the discrete-node sum `f_10pct` and the continuous piecewise-linear integral `f_10pct_cont` over $[0, 0.1L] \cup [0.9L, L]$.

## 2. Exact IF-SSPRK3 Fix and Pure-Diffusion Proof

Writing $E(s) = \exp(s D)$ with $D = -\nu(z) k^2 \le 0$ (or $-\eta k^2$) and introducing the un-damped Stage-1 Euler state $v_1 = u_0 + \Delta t\,L(u_0)$ so that $u_1 = E(\Delta t) v_1$:

1. **Stage 1:** $v_1 = u_0 + \Delta t\,L(u_0)$, $\;u_1 = E(\Delta t) v_1$.
2. **Stage 2 (exact):**
   $$u_2 = E(\Delta t/2)\!\left(\frac{3}{4} u_0 + \frac{1}{4} v_1\right) + \frac{1}{4}\Delta t\,E(-\Delta t/2) L(u_1).$$
3. **Stage 3:**
   $$u_3 = \frac{1}{3} E(\Delta t) u_0 + \frac{2}{3} E(\Delta t/2)\bigl(u_2 + \Delta t\,L(u_2)\bigr).$$

This eliminates the Revision-1 Stage-2 bug (which produced the scale-dependent damping factor $\frac{5}{6}e^{-h} + \frac{1}{6}e^{-2h}$, collapsing global energy balance `S_in / (Q + dE/dt)` from `1.169574` to `1.001903`). Running `solve.cpp --unit-test-diffusion` across all 22,904 dealiased Fourier modes of a $96 \times 96 \times 8$ grid with $z$-varying viscosity (`max_h = 3.638331`, `max_h_half = 1.819165`, `data/unit_test_diffusion.txt.gz`) gives 1-step max relative error **`4.269e-16`**, 20-step **`1.347e-14`**, Stage-2 direct-vs-`v1` error **`3.681e-16`**, and observed order **`2.9913`** on a nonzero linear RHS. `verify.py` independently checks this formula in pure Python across $h \in [10^{-6}, 4.0]$.

## 3. Uniform 8-Run Baseline: Nonlinear vs Linearized Comparison (`96 x 96 x 64`, `seed = 155315`)

All 8 nonlinear runs and all 8 matched linearized runs (`--linear`, identical driver seed, spectrum, $\eta$, $\nu$, and exact IF-SSPRK3) reach `t_end = 160.0` (`t_stat = 35.0`, `nheat = 251`). Energy closure is `1.001903` mean (`max |dev| = 0.005821`) for nonlinear and `1.001019` mean (`max |dev| = 0.004602`) for linear:

| Task | `L` | `eta = nu` | `f_10pct` (NL / LIN) | `f_10pct,cont` (NL / LIN) | `edge/mid` (NL / LIN) | `Q_eta/Q` (NL / LIN) | `Q_NL / Q_LIN` | `S/(Q+dE/dt)` (NL / LIN) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 0.1966 / **0.2101** | 0.1905 / **0.2036** | 0.95 / **1.04** | 0.8977 / **0.9719** | 0.6541 | 1.0050 / 0.9997 |
| 1 | 5 | 0.001 | 0.2016 / **0.2163** | 0.1954 / **0.2097** | 0.97 / **1.11** | 0.8303 / **0.9295** | 0.7557 | 0.9999 / 0.9982 |
| 2 | 8 | 0.001 | 0.2144 / **0.2316** | 0.2080 / **0.2247** | 1.12 / **1.30** | 0.7439 / **0.8394** | 0.8600 | 1.0058 / 1.0028 |
| 3 | 12 | 0.001 | 0.2476 / **0.2603** | 0.2405 / **0.2528** | 1.55 / **1.70** | 0.6829 / **0.7393** | 1.0116 | 1.0018 / 1.0046 |
| 4 | 3 | 0.003 | 0.2316 / **0.2340** | 0.2248 / **0.2271** | 1.28 / **1.32** | 0.8223 / **0.8623** | 0.8939 | 0.9990 / 1.0010 |
| 5 | 5 | 0.003 | 0.2819 / **0.2784** | 0.2740 / **0.2707** | 2.04 / **1.97** | 0.6918 / **0.7364** | 0.9485 | 1.0028 / 1.0000 |
| 6 | 8 | 0.003 | 0.3650 / **0.3628** | 0.3558 / **0.3537** | 4.01 / **3.92** | 0.6028 / **0.6194** | 0.9968 | 0.9996 / 1.0006 |
| 7 | 12 | 0.003 | 0.4677 / **0.4669** | 0.4572 / **0.4564** | 8.87 / **8.77** | 0.5457 / **0.5474** | 1.0087 | 1.0013 / 1.0013 |

**Critical reinterpretation (resistive/viscous damping, NOT braiding):** The linearized model — which contains **no braiding, no magnetic reconnection, and no turbulent cascade** — reproduces every reported uniform-baseline trend:
- At `eta = nu = 0.003`, nonlinear and linear profiles agree within `|df_10pct| <= 0.0035` (`f_10pct,cont`: `0.2248, 0.2740, 0.3558, 0.4572` NL vs `0.2271, 0.2707, 0.3537, 0.4564` LIN), `<= 0.10` in `edge/mid`, and `<= 0.0017` in `Q_eta/Q` at `L = 12`.
- At `eta = nu = 0.001`, the linear model likewise reproduces the strict monotonic rise in `f_10pct` (`0.2101 -> 0.2603` LIN vs `0.1966 -> 0.2476` NL) and `edge/mid` (`1.04 -> 1.70` vs `0.95 -> 1.55`) and the strict drop in `Q_eta/Q` (`0.9719 -> 0.7393` vs `0.8977 -> 0.6829`).
- Therefore, **the uniform-baseline height-partition trends are resistive and viscous damping of footpoint-driven perturbations at the chosen diffusivities, not a braiding result.** The modest nonlinear−linear residual in the uniform runs (`df_10pct = -0.013` to `-0.017`, `d(Q_eta/Q) = -0.056` to `-0.099`, and `Q_NL/Q_LIN = 0.654–0.860` at `L = 3–8, eta = 0.001`) reflects nonlinear mode coupling shifting energy slightly toward kinetic dissipation and slightly reducing total dissipation at short loops, rather than amplifying footpoint heating.

*(For reference, Revision-1 buggy values were superseded by Revision 2: at Task 7 `edge/mid` dropped from `12.51` to `8.87` and `f_10pct` from `0.5122` to `0.4677`.)*

## 4. Robustness: Boundary Planes, Multi-Seed Ensembles, and Grid/Time Refinement

### 4.1 Boundary-Plane Treatment (`Q_nu(0), Q_nu(L)`)

At $z = 0, L$, $\phi$ is prescribed by the OU Dirichlet driver, so $\Omega(0)$ and $\Omega(L)$ are fixed by the boundary condition. Separating `Q_nu_bnd = Q_nu(0) + Q_nu(L)` from the trapezoidal dissipation integral changes `Q_mean` by only `0.10%–2.47%` and `f_10pct` by at most `0.0135` (from `0.4677` to `0.4542` at Task 7), while lowering single-node `edge/mid` (`8.87 -> 4.68` at Task 7). Strict monotonicity with `L` and `eta` holds across all conventions (`all`, `no_bnd_Qnu`, `ohmic_only`) — again reflecting linear resistive/viscous damping.

### 4.2 Independent Driver-Seed Ensembles (`seeds = 155315, 255315, 355315`)

| Corner (Task, `L`, `eta`) | `Q_eta/Q` (mean ± std [min, max]) | `f_end1` (mean ± std) | `f_10pct` (mean ± std [min, max]) | `edge/mid` (mean ± std [min, max]) |
|---|---:|---:|---:|---:|
| Task 0 (`3, 0.001`) | 0.8907 ± 0.0051 [0.8858, 0.8977] | 0.0167 ± 0.0013 | 0.1977 ± 0.0008 [0.1966, 0.1985] | 1.00 ± 0.08 [0.94, 1.11] |
| Task 4 (`3, 0.003`) | 0.8092 ± 0.0302 [0.7675, 0.8380] | 0.0189 ± 0.0006 | 0.2314 ± 0.0049 [0.2253, 0.2373] | 1.29 ± 0.06 [1.21, 1.37] |
| Task 3 (`12, 0.001`) | 0.6713 ± 0.0436 [0.6131, 0.7180] | 0.0216 ± 0.0013 | 0.2505 ± 0.0109 [0.2389, 0.2651] | 1.61 ± 0.16 [1.45, 1.82] |
| Task 7 (`12, 0.003`) | 0.5513 ± 0.0476 [0.4961, 0.6122] | 0.0497 ± 0.0038 | 0.4487 ± 0.0259 [0.4121, 0.4677] | 7.74 ± 1.42 [5.74, 8.87] |

All four corners show zero min–max interval overlap along `Task 0 < Task 4 < Task 3 < Task 7` for `f_10pct` and `edge/mid` (reverse order for `Q_eta/Q`).

### 4.3 Uniform-Model Axial, Horizontal, Joint-3D, and Time-Step Refinements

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

The 10 clean refinement runs close energy within `1.6%` (`task 7` `edge/mid = 8.78–8.98`). At `L = 3, eta = 0.001` (`refz_0_L3_e001`), refining `dz <= 0.0316` triggers a spatial `2*dz` odd-even boundary instability persisting at `cfl = 0.175` (archived transparently).

## 5. Solar-Atmosphere Layer Fractions (`f_ch`, `f_TR`, `f_c`, `F_c/F_ph`)

In a statistically stationary loop, integrating the energy identity over $[z_{\mathrm{TR,top}}, L - z_{\mathrm{TR,top}}]$ gives $F_c / F_{\mathrm{ph}} \equiv [S_z(z_{\mathrm{TR,top}}) - S_z(L - z_{\mathrm{TR,top}})] / [S_z(0) - S_z(L)] = f_c$.

### 5.1 Geometric Mapping of Uniform-RMHD Profiles (NL vs Linear)

Using published solar dimensions (`h_ch = 2.15 Mm`, VAL C Vernazza, Avrett & Loeser 1981 `doi:10.1086/190731` / C7 Avrett & Loeser 2008 `doi:10.1086/523671`; `L_loop = 50 Mm`, Breu et al. 2022 `arXiv:2112.11549`; `dTR = 0.66 Mm`, Howson & De Moortel 2022 `arXiv:2204.12205`):

| Task (`L`, `eta`) | `f_ch` (NL / LIN) | `f_TR` (NL / LIN) | `f_c` (NL / LIN) | `F_c/F_ph` `Sz` (NL / LIN) |
|---|---:|---:|---:|---:|
| 0 (`3, 0.001`) | 0.0827 / 0.0880 | 0.0249 / 0.0269 | 0.8924 / 0.8852 | 0.8866 / 0.8859 |
| 3 (`12, 0.001`) | 0.1088 / 0.1148 | 0.0315 / 0.0332 | 0.8597 / 0.8520 | 0.8609 / 0.8502 |
| 4 (`3, 0.003`) | 0.0994 / 0.1004 | 0.0296 / 0.0300 | 0.8710 / 0.8697 | 0.8723 / 0.8707 |
| 7 (`12, 0.003`) | 0.2385 / 0.2382 | 0.0587 / 0.0586 | 0.7027 / 0.7032 | 0.7052 / 0.7059 |

Again, the entire 50 Mm uniform-RMHD partition matches the linear damping baseline within `0.008` in `f_c` (and `0.0005` at Task 7).

### 5.2 Direct 3D Isobaric Density-Stratified RMHD: Nonlinear vs Linear, `eta`/`nu` Isolation, and `nz = 256` Check

All runs share `L = 10`, `nx = ny = 96`, `h_ch = 0.5`, `w_tr = 0.20` (10%–90% TR span $d \in [0.2803, 0.7197]$), `B0 = 1`, `v_p = 0.05`, `tau_c = 30`, `seed = 155315`:

| Run | `nz` | `R` | Visc. | `eta` | `nu` | `t_end` | `f_ch` (NL / LIN) | `f_TR` (NL / LIN) | `f_c` (NL / LIN) | `d_fc` (NL−LIN) | `F_c/F_ph` (NL / LIN) | `Q_eta/Q` (NL / LIN) | `T_pk(q/rho)` (NL / LIN) | `S/(Q+dE)` (NL / LIN) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `strat_R1_uniform` | 128 | 1 | `const_nu` | 0.003 | 0.003 | 200 | 0.1371 / 0.1354 | 0.1726 / 0.1708 | 0.6903 / **0.6939** | `-0.0036` | 0.6868 / 0.6921 | 0.5596 / 0.5813 | `1.00e6 / 1.00e6` | 1.0047 / 1.0035 |
| `strat_R10_constnu` | 128 | 10 | `const_nu` | 0.003 | 0.003 | 200 | 0.4188 / 0.4127 | 0.2579 / 0.2547 | 0.3233 / **0.3326** | `-0.0092` | 0.3203 / 0.3293 | 0.3780 / 0.3845 | `1.01e5 / 1.01e5` | 1.0061 / 1.0058 |
| `strat_R50_constnu` | 128 | 50 | `const_nu` | 0.003 | 0.003 | 200 | 0.6705 / 0.6669 | 0.2387 / 0.2384 | 0.0908 / **0.0947** | `-0.0039` | 0.0895 / 0.0932 | 0.3516 / 0.3415 | `2.01e4 / 2.01e4` | 1.0008 / 1.0013 |
| `strat_R50_constmu` | 128 | 50 | `const_mu` | 0.003 | 0.003 | 200 | 0.4459 / 0.3331 | 0.1748 / 0.1676 | 0.3793 / **0.4993** | **`-0.1200`** | 0.3745 / 0.4915 | 0.7511 / 0.7005 | `9.49e5 / 9.49e5` | 1.0370 / 1.0476 |
| `strat_R50_constmu_t400` | 128 | 50 | `const_mu` | 0.003 | 0.003 | 400 | 0.4436 / 0.3345 | 0.1760 / 0.1705 | 0.3804 / **0.4951** | **`-0.1147`** | 0.3680 / 0.4743 | 0.7705 / 0.7201 | `9.49e5 / 9.49e5` | 1.0377 / 1.0455 |
| `strat_R50_constmu_e001` | 128 | 50 | `const_mu` | 0.001 | 0.001 | 240 | 0.3225 / 0.2066 | 0.1481 / 0.1186 | 0.5294 / **0.6748** | **`-0.1454`** | 0.5182 / 0.6571 | 0.7927 / 0.8102 | `9.76e5 / 9.89e5` | 1.0299 / 1.0479 |
| `strat_R50_constmu_e001_nu003` | 128 | 50 | `const_mu` | 0.001 | 0.003 | 240 | 0.2706 / 0.1816 | 0.1603 / 0.1356 | 0.5691 / **0.6828** | **`-0.1137`** | 0.5512 / 0.6690 | 0.6593 / 0.6617 | `9.49e5 / 9.76e5` | 1.0288 / 1.0390 |
| **`strat_R50_constmu_nz256`** | **256** | 50 | `const_mu` | 0.003 | 0.003 | 200 | **0.4241** / 0.3269 | **0.1806** / 0.1759 | **0.3952** / 0.4972 | **`-0.1019`** | **0.3884** / 0.4864 | **0.7577** / 0.7150 | `9.47e5 / 9.47e5` | **1.0210 / 1.0251** |
| **`strat_R50_constmu_e001_nz256`** | **256** | 50 | `const_mu` | 0.001 | 0.001 | 240 | **0.3211** / 0.1994 | **0.1520** / 0.1215 | **0.5269** / 0.6792 | **`-0.1523`** | **0.5211** / 0.6646 | **0.7961** / 0.8078 | `9.75e5 / 9.88e5` | **1.0123 / 1.0160** |

Key findings (strictly separating linear damping from the nonlinear−linear residual):
1. **`const_nu` stratification trend (`R = 1, 10, 50`) is linear damping, NOT braiding:** The linear model reproduces `f_c = 0.6939, 0.3326, 0.0947` against nonlinear `0.6903, 0.3233, 0.0908` (`|d_fc| < 0.01`).
2. **True nonlinear−linear braiding/cascade signal occurs in `const_mu` at `R = 50` and persists under `2×` axial refinement (`nz = 256`):**
   - At `eta = nu = 0.003`, nonlinear coupling raises total dissipation from `7.36e-3` to `8.95e-3` (`+22%` at `nz = 256`), shifts chromospheric heating `f_ch` upward from `0.3269` to `0.4241` (`+0.0972`), and drops `f_c` from `0.4972` to `0.3952` (`d_fc = -0.1019`; `nz = 128` gave `-0.1200`).
   - At `eta = nu = 0.001`, nonlinear coupling raises `Q_mean` from `9.42e-3` to `1.19e-2` (`+26%` at `nz = 256`), shifts `f_ch` upward from `0.1994` to `0.3211` (`+0.1217`), and drops `f_c` from `0.6792` to `0.5269` (`d_fc = -0.1523`; `nz = 128` gave `-0.1454`).
   - **Axial convergence of energy balance:** Doubling axial resolution from `nz = 128` to `nz = 256` cuts the global energy-balance offset roughly in half for **both** nonlinear and linear `const_mu` runs (`eta=nu=0.003`: NL `1.0370 -> 1.0210`, LIN `1.0476 -> 1.0251`; `eta=nu=0.001`: NL `1.0299 -> 1.0123`, LIN `1.0479 -> 1.0160`), showing that the offset originates from linear axial discretization of the sharp `Pm_ch = 0.02` chromospheric boundary layer. Notice that `f_c` shifts by `+0.0159` (`eta=nu=0.003`) and `-0.0025` (`eta=nu=0.001`) between `nz = 128` and `nz = 256`, confirming the sign and ~`0.10–0.15` magnitude of the nonlinear residual while leaving a remaining `1.2%–2.1%` global closure error at `nz = 256`.
   - **Correction on `q/rho` peak:** Heating per particle `q/rho` peaks at the upper TR / coronal base (`d = 1.176–1.255`, `T = 9.47e5–9.75e5 K` at `nz = 256`), but the **linear** model peaks at nearly the same location (`9.47e5–9.88e5 K`), so this peak is primarily a density-weighted damping profile feature rather than a braiding-only signature.
3. **Correction on resistivity vs viscosity (`0.380 -> 0.529`):** Revision 2 erroneously stated that lowering resistivity alone raised `f_c` from `0.380` to `0.529`; in fact, the archived `strat_R50_constmu_e001` run lowered **both** `eta` and `nu` simultaneously from `0.003` to `0.001`. To separate the two effects, we added `strat_R50_constmu_e001_nu003` (`eta = 0.001, nu = 0.003`, `nz = 128`): lowering **`eta` alone** raises `f_c` from `0.3793` to **`0.5691`** (`+0.1898`; LIN `0.4993 -> 0.6828`, `d_fc = -0.1137`), while subsequently lowering `nu` from `0.003` to `0.001` at fixed `eta = 0.001` **reduces** `f_c` from `0.5691` to `0.5294` (`-0.0397`; `d_fc = -0.1454`) because lower chromospheric viscosity strengthens the nonlinear cascade and chromospheric dissipation.

### 5.3 Comparison with van Ballegooijen et al. (2011)

Our `f_c` values at `R = 50` (`0.091` for `const_nu`; `0.395`–`0.527` for `const_mu` at `nz = 256`) can be compared directly with the 3D stratified, expanding RMHD coronal-loop simulations of van Ballegooijen, Asgari-Targhi, Cranmer & DeLuca (2011, ApJ **736**, 3, `doi:10.1088/0004-637X/736/1/3`, `arXiv:1105.0402`), which report the same integrated coronal dissipation fraction $f_{\mathrm{cor}} \equiv P_{\mathrm{cor}} / P_{\mathrm{tot}}$ (Table 3). In their reference loop ($B_{\mathrm{cor}} = 50\text{ G}$, $B_{\mathrm{phot}} = 1400\text{ G}$, $L_{\mathrm{cor}} = 49.6\text{ Mm}$, $z_{\mathrm{TR}} = 1.8\text{ Mm}$, areal expansion factor $\Gamma = 1$), only **7.7%** (`0.077`) of the wave energy is dissipated in the corona; increasing the coronal expansion factor raises $f_{\mathrm{cor}}$ monotonically to `0.111` ($\Gamma = 2$), `0.130` ($\Gamma = 3$), `0.137` ($\Gamma = 4$), and `0.161` (**~16%**) at $\Gamma = 6$. Four major modeling differences explain why our `R = 50` `const_mu` values (`0.395–0.527`) are considerably larger (and why our `const_nu` match `0.091` is coincidental linear damping rather than matched physics): (i) **Density contrast and TR jump** — van Ballegooijen et al. (2011) span from photosphere ($p_0(0) = 3\times 10^4\text{ dyne cm}^{-2}$, $B_{\mathrm{phot}} = 1400\text{ G}$) to corona ($p_{\mathrm{cor}} = 1.833\text{ dyne cm}^{-2}$, $T_{\max} = 2.3\text{ MK}$) with a discontinuous TR where $v_A$ jumps by a factor of $\sim 15$ ($\rho_0$ drops by $\sim 225\times$ across the TR alone and by orders of magnitude overall), causing far stronger wave reflection and chromospheric trapping than our smooth $\tanh$ isobaric contrast $R = 50$ ($w_{\mathrm{TR}} = 0.20$); (ii) **Flux-tube expansion** — their flux tube expands strongly in the lower atmosphere and by $\Gamma = 1\text{–}6$ in the corona (which lengthens coronal Alfvén travel time and shifts $f_{\mathrm{cor}}$ from `7.7%` to `16.1%`), whereas our `B0 = 1` field is strictly uniform; (iii) **Footpoint driver** — they impose two uncorrelated $m = 1$ Bessel modes ($J_0(3.832 r/R_{\mathrm{phot}})\{\cos\varphi,\sin\varphi\}$) with Gaussian temporal filtering ($\tau_0 = 60\text{ s}$, $\omega_0 = 0.04\text{ s}^{-1}$, $\Delta v_{\mathrm{rms}} = 1.48\text{ km s}^{-1}$) producing bursty counter-propagating Alfvén-wave turbulence, whereas we use periodic-box incompressible OU cellular flows on $1 \le |\mathbf{m}| \le 2$ ($v_p = 0.05$, $\tau_c = 30.0$); and (iv) **Diffusivity operator** — they use 92 discrete transverse modes with $z$- and $t$-independent sixth-order hyperdiffusion $\nu_k = \nu_{\max}(a_k/a_{\max})^6$ ($\nu_{\max} = 0.7\text{ s}^{-1}$), which spares the low-$k$ driver modes and dissipates energy only through nonlinear cascade, whereas our second-order Laplacian $\eta \nabla_\perp^2, \nu(z)\nabla_\perp^2$ directly damps the low-$k$ driven perturbations.

## 6. Remaining Limitations (Partial Result)

This remains a **partial result** for PC-015537 because it omits radiative transfer, Spitzer field-aligned thermal conduction, dynamic chromospheric evaporation, magnetic flux-tube expansion/fragmentation, partial ionization, ambipolar diffusion, and multi-fluid coupling. At `nz = 256`, the `const_mu, R = 50` runs retain a `1.2%–2.1%` global energy-balance offset (and the uniform `refz_0_L3_e001` case exhibits the documented odd-even boundary instability at `dz <= 0.0316`). The only genuine nonlinear braiding/cascade signature separated cleanly from linear resistive/viscous damping in this suite is the `d_fc = -0.10` to `-0.15` downward shift in coronal heating fraction in the `const_mu, R = 50` runs.
