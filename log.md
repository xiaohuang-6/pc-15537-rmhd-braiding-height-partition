# Preparation & Verification Log (PC-015537)

- **Problem ID:** `PC-015537` (*Vertical partition of heating produced by magnetic braiding*)
- **Scope:** Partial result — uniform, unstratified 3D RMHD axial heating-partition sensitivity study (8 production runs: `L in {3, 5, 8, 12}`, `eta = nu in {0.001, 0.003}`, `Pm = 1`, `96 x 96 x 64`, `t_end = 160.0`, `t_stat = 35.0`, `nheat = 251`).
- **Data packaging:**
  - Losslessly compressed `problem.json`, `results_0.json`–`results_7.json`, and `solve.cpp` using deterministic `gzip -n -9` (`mtime=0`).
  - Recorded compressed and uncompressed byte counts and SHA-256 digests in `data/manifest.json`.
  - Excluded batch scripts, compiled binaries, and stdout/stderr logs.
- **Comment-only sanitization:**
  - In `data/solve.cpp.gz` line 65, removed a single cluster-hostname word from a comment (`// 16-task CPU production sweep:`). No executable code or numerical parameters were altered.
- **Independent mathematical audit:**
  - Verified exact slab-sum identity `|sum(q_per_slab) - Q_mean| <= 1e-10` across all 8 shards.
  - Verified exact time-series recomputation of `Q_mean`, `Q_eta_mean`, `Q_nu_mean`, `S_in_mean`, `dEdt_window`, and `energy_balance_rel_err` over the 251 stationary-window samples (`t in [35, 160]`).
  - Diagnosed the consistent ~17% energy-balance residual (`mean S_in/(Q+dE/dt) = 1.169574`) as the exact `7/6 = 1.166667` linear-damping factor of the IF-SSPRK3 stage weights in `solve.cpp.gz`.
  - Verified strict monotonicity of `f_end1`, `f_10pct`, and `q_edge / q_mid` (increasing with `L` and `eta`) and `ohmic_fraction` (decreasing with `L` and `eta`).
- **Citation verification:**
  - All 5 references from `problem.json` were verified online (titles, authors, venues, years, DOIs/arXiv IDs).
- **Reproducibility & fail-closed checks:**
  - `./verify.sh` verified byte-identical across 2 consecutive runs (`check_output.txt`).
  - Fail-closed tamper tests executed temporarily against `data/manifest.json` / `data/results_0.json.gz` and reverted cleanly.
