# Paper figures

The scripts in `scripts/` reproduce Main Figures 1–4 and Supplementary Figures S1–S5 directly from the frozen summary tables in `../../results/tables_v2/`, `../../results/tables/`, and the read-only plotting caches in `data_cache/`.

Each figure is 180 mm wide and exported simultaneously as a Cairo vector PDF (embedding Arial Regular, Bold, and Italic) and a matched 300 dpi PNG rendered via `ragg::agg_png()`. Panel letters are set at 14 pt bold Arial, body labels at ≥ 8 pt, and mathematical subscripts at ≥ 6 pt.

## Reproduce all figures

From the repository root, install the figure environment and render:

```bash
pixi install -e figures
pixi run -e figures plot-paper
pixi run verify-figures
```

Linux requires Fontconfig, Arial fonts (Regular, Bold, Italic), and Poppler (`pdffonts`, `pdfinfo`) for PDF typography verification:

```bash
fc-match -f %{family}
 Arial
fc-match -f %{family}
 Arial:style=Bold
fc-match -f %{family}
 Arial:style=Italic
```

## Outputs

- **Main figures** (`final/fig1.{pdf,png}` through `final/fig4.{pdf,png}`):
  - **Fig. 1** (`scripts/fig1_main.R`): Four-arm reference, shared-arm error covariance, reuse-based allocation schematic, and Norman `SNAI1 + ZBTB10` E2F-targets example.
  - **Fig. 2** (`scripts/v2_render_main.R`): Within-screen BY/BH counts, marginal null rejection (2,000 draws), Norman depth comparison across 130 common pairs, and mean-versus-variance interactions.
  - **Fig. 3** (`scripts/v2_render_main.R`): Shared contrast coefficients, variance-constrained conditional null vs observed fractions, paired sample-splitting changes (split minus shared), and known-truth validation across 1,000 independent 56-arm simulated networks (shared, split, and oracle).
  - **Fig. 4** (`scripts/v2_render_main.R`): Uncapped reuse allocation vs contrast multiplicity, R2 RMSE across strategies, paired gains across R2/R1/R0, and 20% pilot adaptive allocation (100 trials).
- **Supplementary figures** (`supplementary/figS1.{pdf,png}` through `supplementary/figS5.{pdf,png}`, via `scripts/v2_render_supp.R`):
  - **Fig. S1**: Technical partition sensitivity (within-partition resampling, leave-one-partition effects, Replogle *FDPS* guide concentration and refitted non-*FDPS* exclusion, partition-balanced splits).
  - **Fig. S2**: UMI sampling depth and variance (multinomial and hypergeometric scatters with 22 concordant BY candidates, 20-draw arm variance ratios, sign agreement across 20 draws).
  - **Fig. S3**: Calibration and power (marginal power, deep-tail null rejection, complete-family global-null rejection and mixed-family FDP at $B = 199,999$, parametric stress tests, mixed-family sensitivity).
  - **Fig. S4**: Alternative normalisation/scoring, retained Hallmark gene counts, pointwise intervals for the 144 small-mean records, and single-arm mean effects.
  - **Fig. S5**: Paired $2 \times 2$ downsampling sensitivity in Norman across four arm-capping regimes (shared vs split in narrower and wider strata, plus paired capping interaction $\gamma_{\mathrm{shared}} - \gamma_{\mathrm{split}}$).
- **Supplementary tables and Source Data** (`../source_data/`): `Tables_S1-S4.xlsx`, `TableS1–S4*.tsv`, `SourceData_Fig1.xlsx`, and `INDEX.tsv`.
- **Figure legends**: [CAPTIONS.md](CAPTIONS.md).
