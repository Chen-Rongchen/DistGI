# DistGI

[Changelog](CHANGELOG.md) · [License](LICENSE) · [Methods overview](docs/methods_overview.md) · [Data sources](docs/data_sources.md) · [FDPS integrity summary](docs/fdps_integrity_summary.md)

DistGI is an analysis and experimental-design framework for four-arm variance (dispersion) interactions in combinatorial single-cell perturbation screens. In a four-arm design comprising a non-targeting control (NT), two single perturbations (*A*, *B*), and their double perturbation (*AB*), DistGI evaluates the log-variance interaction contrast:

> <i>I</i><sub>V</sub> = log <i>s</i><sup>2</sup><sub><i>AB</i></sub> − log <i>s</i><sup>2</sup><sub><i>A</i></sub> − log <i>s</i><sup>2</sup><sub><i>B</i></sub> + log <i>s</i><sup>2</sup><sub>NT</sub>

measuring departure from the multiplicative variance reference <i>V</i><sub><i>AB</i></sub><sup>(0)</sup> = <i>V</i><sub><i>A</i></sub><i>V</i><sub><i>B</i></sub> / <i>V</i><sub>NT</sub>. The framework:

1. **Defines the four-arm variance reference** across three public screens (15,450 pair–program records) and audits the finite-sample calibration limits of single-record testing, including sequencing-depth sensitivity, guide concentration and alternative scoring.
2. **Diagnoses shared-arm estimation dependence** arising from the local cross-covariance <i>H</i>Σ<i>C</i><sup>⊤</sup> using both directions of each split. Pairing within halves and across halves uses the same cells and estimates. We benchmark both pairings in 1,000 independent 56-arm networks with known interactions.
3. **Derives reuse-based cell allocation** from the network contrast covariance trace <i>L</i>(<i>n</i>) = <i>P</i><sup>−1</sup> Σ<sub><i>p</i></sub> tr(<i>C</i><sub>net</sub> Σ<sub><i>p</i></sub> <i>C</i><sub>net</sub><sup>⊤</sup>) ≈ Σ<sub><i>a</i></sub> <i>r</i><sub><i>a</i></sub><i>w</i><sub><i>a</i></sub> / <i>n</i><sub><i>a</i></sub>, yielding <i>n</i><sub><i>a</i></sub><sup>*</sup> ∝ √(<i>r</i><sub><i>a</i></sub><i>w</i><sub><i>a</i></sub>) and the practical reuse baseline <i>n</i><sub><i>a</i></sub><sup>reuse</sup> ∝ √<i>r</i><sub><i>a</i></sub>, evaluated across empirical resampling regimes (R0–R2) and 100-replicate 20% pilot simulations.

This repository (`v2.3.0`) accompanies *"Shared perturbation structure shapes the interpretation and precision of variance interactions in single-cell combinatorial screens"* and provides all analysis scripts, frozen summary tables (`results/tables_v23/`, `results/tables_v2/` and `results/tables/`), supplementary workbooks (`paper/source_data/Tables_S1-S4.xlsx`), and the pure-R figure pipeline reproducing **Figures 1–3** and **Supplementary Figures S1–S4** (seven figures in total).

## Quick start

Install [Pixi](https://pixi.sh/) on Linux x86-64, then run reproducibility checks and regenerate all seven figures from the checked-in frozen tables:

```bash
git clone https://github.com/Chen-Rongchen/DistGI.git
cd DistGI
git checkout v2.3.0
pixi install
pixi run verify
pixi run -e figures plot-paper
pixi run verify-figures
```

- `pixi run verify` compares key frozen `v2.3.0` summary statistics with the manuscript, checks `Tables_S1-S4.xlsx` and tests the constrained bootstrap.
- `pixi run -e figures plot-paper` redraws Main Figures 1–3 and Supplementary Figures S1–S4 directly from `results/tables_v23/`, `results/tables_v2/`, `results/tables/`, and `paper/figures/data_cache/`. See [paper/figures/README.md](paper/figures/README.md) for font and PDF verification details.
- `pixi run verify-figures` (or `python paper/figures/scripts/verify_render.py`) checks all seven rendered PDFs for 180 mm width, Arial font embedding, Cairo `Tm × Tf` text sizes and matching PNG files.

### Rebuild the two-way analyses

Run `pixi run twoway-truth` to regenerate the simulation counts and Table S4 without screen data. For the empirical analysis, prepare the three processed four-arm screens, Hallmark and HGNC files and Replogle cell identities as described in [Data sources](docs/data_sources.md), then run `pixi run twoway`. Both tasks write to `results/tables_v23/` and compare the first direction with the frozen one-way baseline. The [figure captions](paper/figures/CAPTIONS.md) and [source index](paper/source_data/INDEX.tsv) link the results to each panel.

## Repository layout

| Path | Contents |
| --- | --- |
| `scripts/` | Core variance-constrained resampling (`calib_core.py`), fixed-budget replay (`replay_core.py`), screen preparation (`build_*.py`), and reproducibility verification (`verify_reproducibility.py`) |
| `scripts/analysis/` | Complete analysis suite (`revision*.py`) covering partition stratification, depth resampling, marginal/complete-family calibration, paired splitting, candidate split stability, ground-truth simulations, paired R0–R2 replay, and 20% pilot benchmarks |
| `scripts/simulation/` | Synthetic four-arm generators with controlled arm-level kurtosis heterogeneity |
| `results/tables_v23/` | Two-way pairing, candidate checks, cell capping, simulated networks and Table S4 |
| `results/tables_v2/` | Unchanged screen and allocation tables plus the one-way baseline |
| `results/tables/` | Shared frozen inputs read across pipelines (e.g., conditional-null draws, parametric calibration stress tests, effective-weight diagnostics) |
| `paper/figures/` | Pure-R (`ggplot2` + `plotgardener`) figure scripts (`v23_fig1_main.R`, `v23_render_main.R`, `v23_render_supp.R`), plotting caches, [CAPTIONS.md](paper/figures/CAPTIONS.md), and the seven-figure PDF verifier `verify_render.py` |
| `paper/source_data/` | Machine-readable supplementary tables (`Tables_S1-S4.xlsx`, `TableS1–S4*.tsv`), `SourceData_Fig1.xlsx`, and the updated `INDEX.tsv` |
| `docs/` | [Methods overview](docs/methods_overview.md), [public screen data sources](docs/data_sources.md), and [Replogle *FDPS* integrity summary](docs/fdps_integrity_summary.md) |

## Primary public screens

All empirical analyses derive from three publicly available combinatorial single-cell screens (see [docs/data_sources.md](docs/data_sources.md)):

| Screen | System | GEO Accession | Technical partitions | Eligible pairs | Tests (50 Hallmark programs) |
| --- | --- | --- | ---: | ---: | ---: |
| Norman et al. (2019) | CRISPRa, K562 | `GSE133344` | 8 GEM groups | 131 | 6,550 |
| Replogle et al. (2020) | CRISPRi, K562 | `GSE146194` | 6 GEM groups | 36 | 1,800 |
| Wessels et al. (2023) | Cas13d, THP-1 | `GSE213957` | 4 lanes | 142 | 7,100 |

Raw single-cell count matrices and processed `.h5ad` files (~12 GB) are excluded from Git tracking; see [docs/data_sources.md](docs/data_sources.md) for download instructions and preprocessing commands.

## Citation

Cite [DistGI v2.3.0](https://github.com/Chen-Rongchen/DistGI/tree/v2.3.0) and the primary screens using [CITATION.cff](CITATION.cff).
