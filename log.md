# Preparation & Verification Log (PC-015537)

## Revision 3 (matched linearized baselines, `const_mu` `nz = 256` refinement, `eta`/`nu` isolation, van Ballegooijen 2011 comparison)

- **Minimal solver extension (`data/solve.cpp.gz`):** Added `--linear` flag disabling only the three nonlinear Poisson brackets (`[phi, A]`, `[phi, Omega]`, `[A, J]`) and logging `params.linear`. Replaying baseline Task 7 (`linear = false`) reproduced the Revision-2 archive bit-for-bit (`steps = 6709`, `Q_mean = 5.0589590090e-03`, `max |dq_slab| = 0.000e+00`).
- **20 new simulations executed (55 total simulations, 58 archived files in `data/`, deterministic `gzip -n -9`, `mtime = 0`):**
  - 8 linearized uniform baseline runs (`lin_results_0..7.json.gz`, `96x96x64`, `seed = 155315`, `t_end = 160`, `t_stat = 35`): `mean S/(Q+dE/dt) = 1.001019`. Reproduces the uniform trends (`eta = 0.003` `max |df_10pct| = 0.0034`).
  - 6 linearized stratified runs (`lin_strat_*.json.gz`, `L = 10`, `96x96x128`): reproduces `const_nu` (`|d_fc| < 0.01`), isolating `const_mu, R = 50` as the regime with a large nonlinear−linear residual (`d_fc = -0.1200` at `eta = nu = 0.003`, `-0.1454` at `eta = nu = 0.001`).
  - 2 `eta = 0.001, nu = 0.003` isolation runs (`strat_R50_constmu_e001_nu003.json.gz` NL+LIN): lowering `eta` alone at fixed `nu = 0.003` raises `f_c` to `0.5691` NL (`0.6828` LIN), while also lowering `nu` to `0.001` pulls `f_c` back down to `0.5294` NL (`0.6748` LIN). Corrects the Revision-2 wording that attributed `0.380 -> 0.529` to resistivity alone.
  - 4 finer-axial-grid `nz = 256` runs for `const_mu, R = 50` (`eta = nu = 0.003` and `0.001`, NL+LIN): global `S/(Q+dE/dt)` improves from `1.0370 -> 1.0210` (NL) / `1.0476 -> 1.0251` (LIN) at `0.003` and from `1.0299 -> 1.0123` (NL) / `1.0479 -> 1.0160` (LIN) at `0.001`, preserving `d_fc = -0.1019` and `-0.1523`.
- **Primary-source verification:** Downloaded and inspected the `arXiv:1105.0402` LaTeX source (`van_balle_2011.tex`, Table 3) for van Ballegooijen, Asgari-Targhi, Cranmer & DeLuca (2011, ApJ **736**, 3, `doi:10.1088/0004-637X/736/1/3`), verifying `Gamma = 1: 0.077`, `2: 0.111`, `3: 0.130`, `4: 0.137`, `6: 0.161`, driver parameters, `p_0(0) = 3e4` / `p_cor = 1.833 dyne/cm^2`, `v_A` TR jump `~15x`, and sixth-order hyperdiffusion (`nu_max = 0.7 s^-1`). HTTP 200 verified on both `arxiv.org/abs/1105.0402` and `doi.org/10.1088/0004-637X/736/1/3`.
- **Verification:** `./verify.sh` passes deterministically (58/58 manifest SHA-256 and byte-count checks, byte-identical across 2 consecutive runs, `check_output.txt` SHA-256 `22136b2e30208b23307e0f839de9f1eb956b7f677132625d9ee58aa1e629599e`).

## Revision 2 (exact IF-SSPRK3 fix, convergence/seeds/boundary audit, stratified mapping & 3D runs)

- Fixed Stage-2 IF-SSPRK3 integrating factor (`mean S_in/(Q+dE/dt) = 1.169574 -> 1.001903`), passed pure-diffusion unit test (`4.269e-16` 1-step, `1.347e-14` 20-step, order `2.9913`), ran 3-seed ensembles, uniform grid/CFL refinements (documenting `refz_0_L3_e001` odd-even instability), solar-layer mappings, and 6 direct 3D stratified runs.

## Revision 1 (superseded baseline)

- Initial partial-result submission using the uncorrected Stage-2 `E(dt/2)` integrator (`mean S_in/(Q+dE/dt) = 1.169574`).
