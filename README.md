# PC-015537: Axial heating-partition sensitivity in a line-tied 3D reduced-MHD braided loop (partial result)

This repository provides a reproducible, zero-dependency verification package for a **partial computational sensitivity study** addressing **PC-015537** (*Vertical partition of heating produced by magnetic braiding*).

> **Scope note (partial result):** The full PC-015537 problem asks for the physical chromosphere / transition-region / corona heating fractions (`f_ch`, `f_TR`, `f_c`) and coronal Poynting-flux fraction (`F_c/F_ph`) in a stratified, partially ionized solar atmosphere including multi-fluid effects and radiative temperature structure. The 3D reduced-MHD (RMHD) simulations archived here are **uniform, unstratified, single-fluid, and non-radiative** with no temperature field. Accordingly, the axial heating profile `q_per_slab` is strictly a **geometric proxy** quantifying how dissipation shifts between the driven footpoint boundary layers and the loop interior as loop aspect ratio `L` and diffusivity `eta = nu` vary.

## Contents

- [`candidate.json`](candidate.json) — machine-readable summary, key quantitative metrics, explicit limitations, and verified references.
- [`proof.md`](proof.md) — RMHD formulation, exact derivation of the `7/6` effective linear-damping factor in the IF-SSPRK3 integrator, axial-partition definitions, and full 8-run results table.
- [`log.md`](log.md) — provenance, comment-only sanitization note, verification checks, and tamper-test summary.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — pure Python 3 stdlib verifier (zero external dependencies).
- [`check_output.txt`](check_output.txt) — captured output of `./verify.sh` (checked byte-identical across consecutive runs).
- `data/` — lossless `gzip -n -9` (`mtime=0`) archives:
  - `problem.json.gz` (original PC-015537 problem definition)
  - `results_0.json.gz` – `results_7.json.gz` (all 8 production runs, full time series and 64-slab `q_per_slab` profiles)
  - `solve.cpp.gz` (3D pseudo-spectral/FD RMHD solver source; single comment-only hostname sanitization)
  - `manifest.json` (compressed and uncompressed byte counts and SHA-256 digests)

## Key Verified Findings

All 8 runs (`96 x 96 x 64`, `B0 = 1`, `v_p = 0.05`, `tau_c = 30`, `Pm = 1`, `seed = 155315`) completed cleanly to `t_end = 160.0` with `nheat = 251` stationary-window samples over `t in [35, 160]`:

| Task | `L` | `eta = nu` | `Q_mean` | `Q_eta / Q` | `f_end1` | `f_10pct` | `q_edge / q_mid` | `S_in / (Q + dE/dt)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 8.237657e-3 | 0.8993 | 0.0159 | 0.2006 | 0.97 | 1.157983 |
| 1 | 5 | 0.001 | 6.281920e-3 | 0.8237 | 0.0165 | 0.2067 | 1.03 | 1.171019 |
| 2 | 8 | 0.001 | 4.992961e-3 | 0.7275 | 0.0189 | 0.2267 | 1.26 | 1.176486 |
| 3 | 12 | 0.001 | 4.833686e-3 | 0.6667 | 0.0238 | 0.2694 | 1.88 | 1.173895 |
| 4 | 3 | 0.003 | 5.891382e-3 | 0.8039 | 0.0200 | 0.2417 | 1.42 | 1.170401 |
| 5 | 5 | 0.003 | 4.816441e-3 | 0.6671 | 0.0276 | 0.3043 | 2.45 | 1.169223 |
| 6 | 8 | 0.003 | 4.453116e-3 | 0.5813 | 0.0411 | 0.4003 | 5.25 | 1.168730 |
| 7 | 12 | 0.003 | 4.289541e-3 | 0.5322 | 0.0605 | 0.5122 | 12.51 | 1.168856 |

1. **Monotonic footpoint localization:** At both `eta = 0.001` and `eta = 0.003`, the end-boundary node fraction `f_end1`, the outer-10%-per-end fraction `f_10pct`, and the edge-to-midplane heating-density ratio `q_edge / q_mid` all strictly increase with loop length `L` and with diffusivity `eta`.
2. **Shift from Ohmic to viscous heating:** The Ohmic share `Q_eta / Q` strictly decreases with `L` and with `eta` (from `0.8993` at `L=3, eta=0.001` down to `0.5322` at `L=12, eta=0.003`).
3. **Exact `7/6` numerical damping diagnostic:** Across all 8 runs, the mean ratio `S_in / (Q + dE/dt)` is `1.169574` (matching the exact `7/6 = 1.166667` effective linear-damping factor derived in [`proof.md`](proof.md) from the IF-SSPRK3 stages in `data/solve.cpp.gz`). Because `Pm = 1` (`nu = eta`), normalized axial heating fractions are invariant to leading order under the uniform `7/6` rescaling of effective diffusivity.

## Quick Verification

```bash
./verify.sh
```

Requires only Python 3 standard library (`gzip`, `hashlib`, `json`, `math`, `os`, `sys`).

## References

- Pontin, D. I., & Hornig, G. (2020). *The Parker problem: existence of smooth force-free fields and coronal heating*. Living Reviews in Solar Physics, 17, 5. https://doi.org/10.1007/s41116-020-00026-5
- Howson, T. A., & De Moortel, I. (2022). *The effects of driving time scales on coronal heating in a stratified atmosphere*. A&A, 661, A144. https://arxiv.org/abs/2204.12205
- Bose, S., De Pontieu, B., Hansteen, V., Sainz Dalda, A., Savage, S., & Winebarger, A. (2024). *Chromospheric and coronal heating in an active region plage by dissipation of currents from braiding*. Nature Astronomy. https://doi.org/10.1038/s41550-024-02241-8
- Breu, C., Peter, H., Cameron, R., Solanki, S. K., Przybylski, D., Rempel, M., & Chitta, L. P. (2022). *A solar coronal loop in a box: Energy generation and heating*. A&A. https://arxiv.org/abs/2112.11549
- Breu, C. A., Pontin, D. I., Priest, E., & De Moortel, I. (2026). *On the complex nature of coronal heating*. MNRAS, 545(3), staf2180. https://doi.org/10.1093/mnras/staf2180
