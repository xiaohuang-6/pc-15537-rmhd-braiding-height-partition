# PC-015537: Axial heating-partition sensitivity in uniform and density-stratified 3D RMHD braided loops (partial result)

This repository provides a reproducible, zero-dependency verification package (Revision 2) for a **partial computational sensitivity study** addressing **PC-015537** (*Vertical partition of heating produced by magnetic braiding*).

> **What changed in Revision 2:**
> 1. **Fixed IF-SSPRK3 integrating factor:** Stage 2 of `data/solve.cpp.gz` now applies exact $E(-\Delta t/2)$ to $u_1 + \Delta t\,L(u_1)$ (implemented overflow-safely via the un-damped Stage-1 Euler state $v_1$), eliminating the scale-dependent $\frac{5}{6}e^{-h} + \frac{1}{6}e^{-2h}$ damping operator. Pure-diffusion unit test passes to **`4.269e-16`** (1-step) and **`1.347e-14`** (20-step) across 22,904 Fourier modes (observed order **`2.9913`** on a nonzero linear RHS).
> 2. **Robustness & numerical audit:** Re-ran all 8 baseline cases (`mean S_in/(Q+dE/dt) = 1.001903`, down from `1.169574`), plus 3-seed ensembles at all 4 corners, axial/horizontal/joint-3D/time-step refinements (transparently archiving and diagnosing a spatial `2*dz` odd-even boundary instability at `L=3, eta=0.001, nz=128`), and explicit separation of boundary-plane viscous dissipation `Q_nu(0), Q_nu(L)`.
> 3. **Connection to `f_ch`, `f_TR`, `f_c`, `F_c/F_ph`:** Added quantitative mappings onto published solar loop geometries (`VAL C`, `Avrett & Loeser 2008 C7`, `Breu et al. 2022` 50 Mm, `Howson & De Moortel 2022` 60 Mm, plus Alfvén-travel-time rescaling) **and** 6 direct 3D isobaric density-stratified RMHD runs (`rho_ch/rho_c in {1, 10, 50}`, `const_nu` and `const_mu`) measuring `f_ch`, `f_TR`, `f_c`, and `F_c/F_ph` directly from `Sz_per_slab`.

## Contents

- [`candidate.json`](candidate.json) — machine-readable summary, key metrics, limitations, and verified citations.
- [`proof.md`](proof.md) — RMHD formulation, exact IF-SSPRK3 derivation & unit test, old-vs-new comparison, boundary-plane audit, multi-seed/grid convergence tables, solar-atmosphere mappings, and direct 3D stratified-RMHD results.
- [`log.md`](log.md) — Revision 2 changelog, audit details, citation verification, and reproducibility checks.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — pure Python 3 stdlib verifier (zero external dependencies; includes independent pure-diffusion `e^{-h}` verification).
- [`check_output.txt`](check_output.txt) — captured output of `./verify.sh` (byte-identical across consecutive runs).
- `data/` — 38 deterministic lossless `gzip -n -9` (`mtime=0`) files (~863 KiB compressed) indexed in `data/manifest.json`: `problem.json.gz`, `solve.cpp.gz`, `unit_test_diffusion.txt.gz`, 8 baseline runs (`results_0..7.json.gz`), 7 axial refinements (`refz_*`), 4 horizontal refinements (`refxy_*`), 1 joint 3D refinement (`refxyz_7_*`), 1 time-step refinement (`reft_7_*`), 8 extra-seed runs (`s2_*`, `s3_*`), and 6 direct 3D stratified-RMHD runs (`strat_*`).

## Key Verified Results

### Corrected 8-run uniform baseline (`96 x 96 x 64`, `seed = 155315`, `t_end = 160`, `nheat = 251`)

| Task | `L` | `eta = nu` | `Q_mean` | `Q_eta/Q` | `f_end1` | `f_10pct` | `edge/mid` | `Q_nu,bnd/Q` | `S/(Q+dE/dt)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 0.001 | 9.905477e-3 | 0.8977 | 0.0159 | 0.1966 | 0.95 | 0.0010 | 1.005038 |
| 1 | 5 | 0.001 | 7.448412e-3 | 0.8303 | 0.0159 | 0.2016 | 0.97 | 0.0022 | 0.999904 |
| 2 | 8 | 0.001 | 5.877133e-3 | 0.7439 | 0.0176 | 0.2144 | 1.12 | 0.0044 | 1.005821 |
| 3 | 12 | 0.001 | 5.723976e-3 | 0.6829 | 0.0214 | 0.2476 | 1.55 | 0.0072 | 1.001831 |
| 4 | 3 | 0.003 | 7.046281e-3 | 0.8223 | 0.0188 | 0.2316 | 1.28 | 0.0041 | 0.998984 |
| 5 | 5 | 0.003 | 5.680816e-3 | 0.6918 | 0.0248 | 0.2819 | 2.04 | 0.0089 | 1.002818 |
| 6 | 8 | 0.003 | 5.313812e-3 | 0.6028 | 0.0359 | 0.3650 | 4.01 | 0.0158 | 0.999567 |
| 7 | 12 | 0.003 | 5.058959e-3 | 0.5457 | 0.0522 | 0.4677 | 8.87 | 0.0247 | 1.001264 |

### Direct 3D isobaric density-stratified RMHD (`L = 10`, `96 x 96 x 128`, `h_ch = 0.5`, `w_tr = 0.20`)

| Run | `R` | Visc. | `eta` | `f_ch` | `f_TR` | `f_c` | `F_c/F_ph (Sz)` | `q/rho` peak `T` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `strat_R1_uniform` | 1 | `const_nu` | 0.003 | 0.1371 | 0.1726 | 0.6903 | 0.6868 | `1.00e6 K` (`d=0`) |
| `strat_R10_constnu` | 10 | `const_nu` | 0.003 | 0.4188 | 0.2579 | 0.3233 | 0.3203 | `1.01e5 K` (`d=0`) |
| `strat_R50_constnu` | 50 | `const_nu` | 0.003 | 0.6705 | 0.2387 | 0.0908 | 0.0895 | `2.01e4 K` (`d=0`) |
| `strat_R50_constmu` | 50 | `const_mu` | 0.003 | 0.4459 | 0.1748 | 0.3793 | 0.3745 | **`9.49e5 K` (`d=1.181`)** |
| `strat_R50_constmu_t400` | 50 | `const_mu` | 0.003 | 0.4436 | 0.1760 | 0.3804 | 0.3680 | **`9.49e5 K` (`d=1.181`)** |
| `strat_R50_constmu_e001` | 50 | `const_mu` | 0.001 | 0.3225 | 0.1481 | 0.5294 | 0.5182 | **`9.76e5 K` (`d=1.260`)** |

## Quick Verification

```bash
./verify.sh
```

Requires only Python 3 standard library (`gzip`, `hashlib`, `json`, `math`, `os`, `sys`).

## References

- Pontin, D. I., & Hornig, G. (2020). *The Parker problem: existence of smooth force-free fields and coronal heating*. Living Reviews in Solar Physics, 17, 5. https://doi.org/10.1007/s41116-020-00026-5
- Howson, T. A., & De Moortel, I. (2022). *The effects of driving time scales on coronal heating in a stratified atmosphere*. A&A, 661, A144. https://arxiv.org/abs/2204.12205
- Bose, S., De Pontieu, B., Hansteen, V., Sainz Dalda, A., Savage, S., & Winebarger, A. (2024). *Chromospheric and coronal heating in an active region plage by dissipation of currents from braiding*. Nature Astronomy, 8, 697–705. https://doi.org/10.1038/s41550-024-02241-8
- Breu, C., Peter, H., Cameron, R., Solanki, S. K., Przybylski, D., Rempel, M., & Chitta, L. P. (2022). *A solar coronal loop in a box: Energy generation and heating*. A&A. https://arxiv.org/abs/2112.11549
- Breu, C. A., Pontin, D. I., Priest, E., & De Moortel, I. (2026). *On the complex nature of coronal heating*. MNRAS, 545(3), staf2180. https://doi.org/10.1093/mnras/staf2180
- Vernazza, J. E., Avrett, E. H., & Loeser, R. (1981). *Structure of the solar chromosphere. III. Models of the EUV brightness components of the quiet sun*. ApJS, 45, 635–725. https://doi.org/10.1086/190731
- Avrett, E. H., & Loeser, R. (2008). *Models of the solar chromosphere and transition region from SUMER and HRTS observations*. ApJS, 175(1), 229–276. https://doi.org/10.1086/523671
