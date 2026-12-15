# DistGI

[Changelog](CHANGELOG.md) · [License](LICENSE) · [Methods overview](docs/methods_overview.md) · [Data sources](docs/data_sources.md) · [FDPS integrity summary](docs/fdps_integrity_summary.md)

DistGI is an analysis and experimental-design framework for four-arm variance (dispersion) interaction inference in combinatorial single-cell perturbation screens. In a four-arm design comprising a non-targeting control ($\mathrm{NT}$), two single perturbations ($A$, $B$) and their double perturbation ($AB$), DistGI evaluates the log-variance interaction contrast

$$I_V = \log s_{AB}^2 - \log s_A^2 - \log s_B^2 + \log s_{\mathrm{NT}}^2$$

measuring departure from the multiplicative variance reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$, quantifies how shared experimental arms induce negative estimation covariance and apparent buffering between single-perturbation and interaction contrasts, and derives reuse-based optimal cell allocation ($n_a^* \propto \sqrt{r_a w_a}$) across combinatorial perturbation networks.

This repository accompanies the manuscript *"Shared perturbation structure shapes dispersion-interaction inference in single-cell combinatorial screens"* and provides the analysis scripts, frozen summary tables, per-panel Source Data workbooks, and R figure-generation pipeline needed to reproduce all main and supplementary figures (Figures 1–4, Figures S1–S2, and Table S1).

## Quick start

Install [Pixi](https://pixi.sh/) on Linux x86-64, then reproduce the verification checks and publication figures from the checked-in frozen summary tables:

```bash
git clone https://github.com/Chen-Rongchen/DistGI.git
cd DistGI
pixi install
pixi run verify
pixi run plot-paper
```

- `pixi run verify` checks frozen summary tables, Source Data workbooks (`SourceData_Fig1–4.xlsx`, `SourceData_FigS1–S2.xlsx`), Supplementary Table S1, and key manuscript numerical summaries.
- `pixi run plot-paper` redraws Figures 1–4, Figures S1–S2, Table S1, and all six Source Data workbooks directly from `results/tables/` and `paper/figures/data_cache/`. See [paper/figures/README.md](paper/figures/README.md) for font and PDF verification details.

## Repository layout

| Path | Contents |
| --- | --- |
| `scripts/` | Core variance-constrained resampling (`calib_core.py`), fixed-budget replay (`replay_core.py`), screen preparation (`build_*.py`), and reproducibility verification (`verify_reproducibility.py`) |
| `scripts/analysis/` | Scripts for Studies 1–5: calibration, Norman depth sensitivity, shared-error conditional null, paired sample splitting, $2 \times 2$ downsampling, effective weights, heterogeneous-kurtosis simulation, two-stage pilots, and empirical library resampling |
| `scripts/simulation/` | Synthetic four-arm generators with controlled arm-level kurtosis heterogeneity |
| `results/tables/` | Frozen summary tables required to reproduce all manuscript figures and checks |
| `paper/figures/` | R (`ggplot2` + `plotgardener`) figure scripts, plotting caches, figure legends, and PDF typography verifier |
| `paper/source_data/` | Per-panel Source Data workbooks (`SourceData_Fig1–4.xlsx`, `SourceData_FigS1–S2.xlsx`) and `TableS1_inventory.{xlsx,tsv}` |
| `docs/` | [Methods overview](docs/methods_overview.md), [public screen data sources](docs/data_sources.md), and [Replogle *FDPS* integrity summary](docs/fdps_integrity_summary.md) |

## Reproducing full analyses from raw screens

All analyses derive from three publicly available combinatorial single-cell screens (see [docs/data_sources.md](docs/data_sources.md)):

| Screen | System | GEO Accession | Eligible pairs | Tests (50 Hallmark programs) |
| --- | --- | --- | ---: | ---: |
| Norman et al. (2019) | CRISPRa, K562 | `GSE133344` | 131 | 6,550 |
| Wessels et al. (2023) | Cas13d, THP-1 | `GSE213957` | 142 | 7,100 |
| Replogle et al. (2020) | CRISPRi, K562 | `GSE146194` | 36 | 1,800 |

Raw single-cell count matrices and processed `.h5ad` files (~12 GB) are excluded from Git tracking; see [docs/data_sources.md](docs/data_sources.md) for download instructions and preprocessing commands (`scripts/build_*.py` and `scripts/build_programs.py`).

## Reproduce results

- `pixi run test` runs core numerical equivalence and unit checks.
- `pixi run verify` validates all frozen tables, Source Data workbooks, and manuscript metrics.
- `pixi run plot-paper` regenerates Figures 1–4, Figures S1–S2, and Table S1 from frozen tables.
- `pixi run verify-figures` checks rendered PDF dimensions (180 mm width), Arial font embedding, and Cairo `Tm × Tf` text sizes.

## Citation

Cite DistGI and the primary public screens using [CITATION.cff](CITATION.cff).
