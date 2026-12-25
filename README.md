# PC-015537: Linearized baseline comparison and axial heating partition in 3D RMHD loops (partial result)

This repository provides a reproducible, zero-dependency verification package (Revision 3) for a **partial computational sensitivity study** addressing **PC-015537** (*Vertical partition of heating produced by magnetic braiding*).

> **What changed in Revision 3:**
> 1. **Matched linearized baseline (`--linear`):** Added a `--linear` flag to `data/solve.cpp.gz` disabling only the three nonlinear Poisson brackets (bit-exact replay verified on Task 7 with `max |dq_slab| = 0.000e+00`) and ran matched linear baselines for **all 8 uniform runs** and **all 6 stratified runs**. The linear model reproduces the entire uniform-baseline height-partition trend (`eta=0.003` `f_10pct`: `0.2340 -> 0.4669` LIN vs `0.2316 -> 0.4677` NL) and the `const_nu` stratification trend (`R=1,10,50` `f_c`: `0.6939, 0.3326, 0.0947` LIN vs `0.6903, 0.3233, 0.0908` NL), demonstrating that those trends are **resistive/viscous damping of footpoint-driven perturbations, NOT braiding**.
> 2. **Braiding residual, `nz = 256` refinement, and `eta`/`nu` correction:** Restricted braiding statements strictly to the nonlinear−linear residual, which is substantial mainly in `const_mu` at `R = 50` (`d_fc = -0.1019` to `-0.1523` at `nz = 256`). Added finer axial grid (`nz = 256`) checks cutting global energy-balance offset roughly in half (`1.0370 -> 1.0210` and `1.0299 -> 1.0123`). Corrected the earlier wording that attributed `f_c: 0.380 -> 0.529` to resistivity alone (both `eta` and `nu` were lowered `0.003 -> 0.001`) and added an isolated `eta = 0.001, nu = 0.003` pair (`f_c = 0.5691` NL vs `0.6828` LIN).
> 3. **Literature comparison:** Cited and compared directly against van Ballegooijen et al. (2011, ApJ **736**, 3, `arXiv:1105.0402`, Table 3: `7.7%` reference model, `16.1%` at expansion factor `Gamma = 6`).

## Key Verified Results

### Uniform 8-run baseline: Nonlinear vs Linearized (`96 x 96 x 64`, `seed = 155315`, `t_end = 160`)

| Task | `L` | `eta = nu` | `f_10pct` (NL / LIN) | `f_10pct,cont` (NL / LIN) | `edge/mid` (NL / LIN) | `Q_eta/Q` (NL / LIN) | `Q_NL/Q_LIN` | `S/(Q+dE)` (NL / LIN) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 0.1966 / 0.2101 | 0.1905 / 0.2036 | 0.95 / 1.04 | 0.8977 / 0.9719 | 0.6541 | 1.0050 / 0.9997 |
| 1 | 5 | 0.001 | 0.2016 / 0.2163 | 0.1954 / 0.2097 | 0.97 / 1.11 | 0.8303 / 0.9295 | 0.7557 | 0.9999 / 0.9982 |
| 2 | 8 | 0.001 | 0.2144 / 0.2316 | 0.2080 / 0.2247 | 1.12 / 1.30 | 0.7439 / 0.8394 | 0.8600 | 1.0058 / 1.0028 |
| 3 | 12 | 0.001 | 0.2476 / 0.2603 | 0.2405 / 0.2528 | 1.55 / 1.70 | 0.6829 / 0.7393 | 1.0116 | 1.0018 / 1.0046 |
| 4 | 3 | 0.003 | 0.2316 / 0.2340 | 0.2248 / 0.2271 | 1.28 / 1.32 | 0.8223 / 0.8623 | 0.8939 | 0.9990 / 1.0010 |
| 5 | 5 | 0.003 | 0.2819 / 0.2784 | 0.2740 / 0.2707 | 2.04 / 1.97 | 0.6918 / 0.7364 | 0.9485 | 1.0028 / 1.0000 |
| 6 | 8 | 0.003 | 0.3650 / 0.3628 | 0.3558 / 0.3537 | 4.01 / 3.92 | 0.6028 / 0.6194 | 0.9968 | 0.9996 / 1.0006 |
| 7 | 12 | 0.003 | 0.4677 / 0.4669 | 0.4572 / 0.4564 | 8.87 / 8.77 | 0.5457 / 0.5474 | 1.0087 | 1.0013 / 1.0013 |

### Direct 3D stratified RMHD: Nonlinear vs Linearized (`L = 10`, `96 x 96 x nz`, `h_ch = 0.5`, `w_tr = 0.20`)

| Run | `nz` | `R` | Visc. | `eta` | `nu` | `f_c` (NL / LIN) | `d_fc` | `F_c/F_ph` (NL / LIN) | `S/(Q+dE)` (NL / LIN) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `strat_R1_uniform` | 128 | 1 | `const_nu` | 0.003 | 0.003 | 0.6903 / 0.6939 | -0.0036 | 0.6868 / 0.6921 | 1.0047 / 1.0035 |
| `strat_R10_constnu` | 128 | 10 | `const_nu` | 0.003 | 0.003 | 0.3233 / 0.3326 | -0.0092 | 0.3203 / 0.3293 | 1.0061 / 1.0058 |
| `strat_R50_constnu` | 128 | 50 | `const_nu` | 0.003 | 0.003 | 0.0908 / 0.0947 | -0.0039 | 0.0895 / 0.0932 | 1.0008 / 1.0013 |
| `strat_R50_constmu` | 128 | 50 | `const_mu` | 0.003 | 0.003 | 0.3793 / 0.4993 | -0.1200 | 0.3745 / 0.4915 | 1.0370 / 1.0476 |
| `strat_R50_constmu_t400` | 128 | 50 | `const_mu` | 0.003 | 0.003 | 0.3804 / 0.4951 | -0.1147 | 0.3680 / 0.4743 | 1.0377 / 1.0455 |
| `strat_R50_constmu_e001` | 128 | 50 | `const_mu` | 0.001 | 0.001 | 0.5294 / 0.6748 | -0.1454 | 0.5182 / 0.6571 | 1.0299 / 1.0479 |
| `strat_R50_constmu_e001_nu003` | 128 | 50 | `const_mu` | 0.001 | 0.003 | 0.5691 / 0.6828 | -0.1137 | 0.5512 / 0.6690 | 1.0288 / 1.0390 |
| `strat_R50_constmu_nz256` | 256 | 50 | `const_mu` | 0.003 | 0.003 | 0.3952 / 0.4972 | -0.1019 | 0.3884 / 0.4864 | 1.0210 / 1.0251 |
| `strat_R50_constmu_e001_nz256` | 256 | 50 | `const_mu` | 0.001 | 0.001 | 0.5269 / 0.6792 | -0.1523 | 0.5211 / 0.6646 | 1.0123 / 1.0160 |

## Contents

- [`candidate.json`](candidate.json), [`proof.md`](proof.md), [`log.md`](log.md), [`verify.py`](verify.py), [`verify.sh`](verify.sh), [`check_output.txt`](check_output.txt)
- `data/` — 58 deterministic lossless `gzip -n -9` (`mtime=0`) files indexed in `data/manifest.json` (`problem.json.gz`, `solve.cpp.gz`, `unit_test_diffusion.txt.gz`, 8 NL + 8 linear baseline runs, 8 extra-seed runs, 13 uniform convergence/diagnostic runs, and 9 NL + 9 linear stratified-RMHD runs including `nz = 256` and `eta=0.001, nu=0.003`).

## Quick Verification

```bash
./verify.sh
```

Pure Python 3 standard library only (`check_output.txt` SHA-256: `22136b2e30208b23307e0f839de9f1eb956b7f677132625d9ee58aa1e629599e`).

## References

- van Ballegooijen, A. A., Asgari-Targhi, M., Cranmer, S. R., & DeLuca, E. E. (2011). *Heating of the Solar Chromosphere and Corona by Alfvén Wave Turbulence*. ApJ, 736, 3. https://doi.org/10.1088/0004-637X/736/1/3 — https://arxiv.org/abs/1105.0402
- Pontin, D. I., & Hornig, G. (2020). *The Parker problem: existence of smooth force-free fields and coronal heating*. Living Reviews in Solar Physics, 17, 5. https://doi.org/10.1007/s41116-020-00026-5
- Howson, T. A., & De Moortel, I. (2022). *The effects of driving time scales on coronal heating in a stratified atmosphere*. A&A, 661, A144. https://arxiv.org/abs/2204.12205
- Bose, S., De Pontieu, B., Hansteen, V., Sainz Dalda, A., Savage, S., & Winebarger, A. (2024). *Chromospheric and coronal heating in an active region plage by dissipation of currents from braiding*. Nature Astronomy, 8, 697–705. https://doi.org/10.1038/s41550-024-02241-8
- Breu, C., Peter, H., Cameron, R., Solanki, S. K., Przybylski, D., Rempel, M., & Chitta, L. P. (2022). *A solar coronal loop in a box: Energy generation and heating*. A&A. https://arxiv.org/abs/2112.11549
- Breu, C. A., Pontin, D. I., Priest, E., & De Moortel, I. (2026). *On the complex nature of coronal heating*. MNRAS, 545(3), staf2180. https://doi.org/10.1093/mnras/staf2180
- Vernazza, J. E., Avrett, E. H., & Loeser, R. (1981). *Structure of the solar chromosphere. III. Models of the EUV brightness components of the quiet sun*. ApJS, 45, 635–725. https://doi.org/10.1086/190731
- Avrett, E. H., & Loeser, R. (2008). *Models of the solar chromosphere and transition region from SUMER and HRTS observations*. ApJS, 175(1), 229–276. https://doi.org/10.1086/523671
