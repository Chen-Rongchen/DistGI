# Changelog

## v1.0.0 — 2026-12-14

Initial public release accompanying *"Shared perturbation structure shapes dispersion-interaction inference in single-cell combinatorial screens"*.

- Added core variance-constrained bootstrap inference (`scripts/calib_core.py`) and fixed-budget resampling utilities (`scripts/replay_core.py`).
- Added full analysis pipelines covering discovery calibration, Norman depth/cell-selection sensitivity, arm-level shared-estimation conditional null, paired sample splitting, paired 2×2 downsampling, first-order reuse-weighted efficiency analysis, heterogeneous-kurtosis simulations, 20% two-stage pilot allocation, and empirical resampling under regimes R0–R2.
- Added frozen summary tables (`results/tables/`), per-panel Source Data workbooks (`paper/source_data/`), Supplementary Table S1, and the `ggplot2` + `plotgardener` figure pipeline reproducing Figures 1–4 and Figures S1–S2.
- Added automated reproducibility and PDF typography verification scripts (`scripts/verify_reproducibility.py`, `paper/figures/scripts/verify_render.py`).
