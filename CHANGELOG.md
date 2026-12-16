# Changelog

## v2.3.0 — 2026-12-17

- Compare within-half and cross-half pairings on identical observations. Preserve the v2.2.0 one-way results for comparison.
- Update Figures 2 and S4, Table S4, the seven captions and source mappings. Report paired changes across 100 splits and network-level Monte Carlo errors for 1,000 simulated networks.
- Add the two-way analysis tasks and checks for both classification directions and the supplementary workbook.

## v2.0.0 — 2026-12-16

Major methodological and reproducibility revision accompanying *"Shared perturbation structure shapes dispersion-interaction inference in single-cell combinatorial screens"*.

### Added
- Complete-family null and 5% mixed-signal calibration across all three screens at production resolution (*B* = 199,999 shared resamples, 100 outer families per screen; `scripts/analysis/revision_family.py`) alongside 2,000-draw marginal calibration (`scripts/analysis/revision_diagnostics.py`).
- Technical-partition sensitivity across all three screens (`scripts/analysis/revision.py`, `scripts/analysis/revision_checks.py`, `scripts/analysis/revision_split.py`): recovered all six Replogle GEM groups (`37,238/37,238` barcodes via `scripts/build_replogle_arms.py`), partition-stratified resampling, leave-one-partition checks, partition-balanced sample splits, non-*FDPS* Replogle refits, alternative normalisations (median-library scaling, square-root CP10K) and control-standardised gene scoring.
- Repeated dual-mechanism UMI downsampling in Norman (20 multinomial with-replacement and 20 multivariate-hypergeometric without-replacement draws; `scripts/analysis/revision_depth.py`) and within-screen split directional checks for the 22 concordant BY candidates (`scripts/analysis/revision_candidate_splits.py`).
- Known-ground-truth shared-arm split validation across 1,000 independent 56-arm networks (`scripts/analysis/revision_truth.py`, Supplementary Fig. S5 and Table S4) covering zero interaction, true buffering, true reinforcement, and all-zero shifts, plus full-screen control-versus-multiplicative reference sign comparisons across all 15,450 records.
- Unified pure-R figure pipeline (`paper/figures/scripts/v2_render_main.R`, `paper/figures/scripts/v2_render_supp.R`) reproducing Figures 1–4 and Supplementary Figures S1–S5 at 180 mm width with embedded Arial typography, plus `paper/source_data/Tables_S1-S4.xlsx` and `results/tables_v2/`.

### Fixed
- Corrected variance-ratio inversion in `scripts/analysis/run_norman_depth_sensitivity_v2.py` (`k_thin_over_sub = var_thin / var_sub`, `k_sub_over_full = var_sub / var_full`), verified across 20 multinomial and 20 hypergeometric repeats.
- Corrected integer remainder rounding for uniform and observed-abundance baselines and aligned nested draw prefixes across R1/R2 in `scripts/analysis/revision_replay.py` (adding a 15,000-cell Wessels internal check).
- Expanded 20% two-stage pilot simulations to 100 replicates with network-level Monte Carlo standard errors (`scripts/analysis/revision_pilot.py`).

## v1.0.0 — 2026-12-14

Initial public release accompanying *"Shared perturbation structure shapes dispersion-interaction inference in single-cell combinatorial screens"*.
