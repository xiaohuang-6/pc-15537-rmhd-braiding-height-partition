# Preparation & Verification Log (PC-015537)

## Revision 2 (exact IF-SSPRK3 fix, convergence/seeds/boundary audit, stratified mapping & 3D runs)

- **Solver fix (`data/solve.cpp.gz`):**
  - Replaced Stage-2 `E(dt/2)` with exact `E(-dt/2)` on `u1 + dt * L(u1)` via the un-damped Stage-1 Euler state `v1 = u0 + dt * L(u0)` (`E(-dt/2) * u1 = E(dt/2) * v1` analytically, avoiding roundoff amplification on the linear state) plus safety cap `h_cap = 8.0`.
  - Fixed null-pointer risk on `std::getenv("FLUID_PC")` (defaults to `"15537"`).
  - Added per-slab `q_eta_per_slab`, `q_nu_per_slab`, `Sz_per_slab`, `rho0_per_slab`, `T_K_per_slab`, and `Q_nu_bnd` diagnostics, plus optional isobaric `tanh` density stratification (`--rho-ratio`, `--h-ch`, `--w-tr`, `--visc-mode const_nu|const_mu`).
  - Passed standalone pure-diffusion unit test (`--unit-test-diffusion`, archived in `data/unit_test_diffusion.txt.gz`): 22,904 Fourier modes, `max_h = 3.638331`, 1-step max rel error `4.269e-16`, 20-step `1.347e-14`, Stage-2 direct-vs-`v1` equivalence `3.681e-16`, nonzero linear RHS observed order `2.9913`.
- **Simulations executed (35 total runs archived losslessly via deterministic `gzip -n -9`, `mtime=0`):**
  - 8 corrected baseline runs (`results_0..7.json.gz`, `96x96x64`, `seed=155315`, `t_end=160`, `t_stat=35`, `nheat=251`): `mean S_in/(Q+dE/dt) = 1.001903` (max deviation `0.005821`), replacing the superseded buggy `1.169574`.
  - 8 extra-seed runs (`seed=255315, 355315` at all 4 corners): zero min–max overlap across all 4 corners for `f_10pct`, `edge/mid`, and `Q_eta/Q`.
  - 7 axial refinements (`96x96x128` at Tasks 0, 1, 3, 4, 7; `96x96x96` and `cfl=0.175` diagnostics at Task 0). Tasks 1, 3, 4, 7 converge cleanly (`edge/mid` within `0.1%–0.6%`). At Task 0 (`L=3, eta=0.001`), the three `dz <= 0.0316` runs transparently document a spatial `2*dz` odd-even boundary instability driven by the one-sided 2nd-order boundary stencil with zero axial diffusivity (persisting when CFL is halved to `0.175`).
  - 4 horizontal refinements (`128x128x64` at Tasks 0, 3, 4, 7), 1 joint 3D refinement (`128x128x128` at Task 7), and 1 time-step refinement (`cfl=0.175` at Task 7): all 6 close energy balance within `1.6%` (`0.9841–1.0109`).
  - 6 direct 3D isobaric density-stratified RMHD runs (`L=10`, `96x96x128`, `h_ch=0.5`, `w_tr=0.20`, `rho_ratio in {1, 10, 50}`, `const_nu` and `const_mu`, plus `t_end=400` and `eta=0.001` checks).
- **Published citations verified online:**
  - Retained all 5 citations from `problem.json` (`Pontin & Hornig 2020`, `Howson & De Moortel 2022`, `Bose et al. 2024`, `Breu et al. 2022`, `Breu et al. 2026`).
  - Added and verified online: `Vernazza, Avrett & Loeser (1981)` (`doi:10.1086/190731`) and `Avrett & Loeser (2008)` (`doi:10.1086/523671`).
- **Verification & packaging:**
  - All 38 files in `data/` recorded with compressed and uncompressed byte counts and SHA-256 digests in `data/manifest.json` (`schema_version: 2`, ~863.1 KiB compressed).
  - `./verify.sh` verified pure-Python exact `e^{-h}` damping, all SHA-256 digests, slab-sum & time-series identities, Poynting-flux conservation, boundary-plane sensitivity, seed non-overlap, convergence, published-geometry mappings, and direct 3D stratified-RMHD layer fractions.

## Revision 1 (superseded baseline)

- Initial partial-result submission using the uncorrected Stage-2 `E(dt/2)` integrator (`mean S_in/(Q+dE/dt) = 1.169574`). Superseded by Revision 2 above; original baseline comparison values are preserved in `proof.md`.
