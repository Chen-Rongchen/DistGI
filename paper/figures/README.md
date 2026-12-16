# Paper figures

The scripts in `scripts/` reproduce Main Figures 1–3 and Supplementary Figures S1–S4 (seven figures in total) directly from the frozen summary tables in `../../results/tables_v23/`, `../../results/tables_v2/`, `../../results/tables/`, and the read-only plotting caches in `data_cache/`.

Each figure is 180 mm wide and exported simultaneously as a Cairo vector PDF (embedding Arial Regular, Bold, and Italic) and a matched 300 dpi PNG rendered via `ragg::agg_png()`. Panel letters are set at 14.5 pt bold Arial, body labels at >= 8 pt, and mathematical subscripts at >= 6 pt.

## Reproduce all figures

Use Arial and the Poppler command-line tools. From the repository root run

```bash
pixi install -e figures
pixi run -e figures plot-paper
pixi run verify-figures
```

## Outputs

- **Main figures** (`final/fig1.{pdf,png}` through `final/fig3.{pdf,png}`):
  - **Fig. 1** (`scripts/v23_fig1_main.R`): Four-arm variance reference, shared-arm error covariance, reuse-based allocation preview, and Norman `SNAI1 + ZBTB10` E2F-targets example.
  - **Fig. 2** (`scripts/v23_render_main.R`): Signed contrast coefficients with H1/H2 two-way pairing schematic, variance-constrained conditional null vs observed buffering, real-screen paired splitting changes, and 1,000-network known-truth validation.
  - **Fig. 3** (`scripts/v23_render_main.R`): Uncapped reuse allocation vs contrast multiplicity (Norman 60k, Replogle 20k budgets), R2 RMSE across strategies, paired gains across R2/R1/R0, and 20% pilot simulations across heterogeneity $D$.
- **Supplementary figures** (`supplementary/figS1.{pdf,png}` through `supplementary/figS4.{pdf,png}`, via `scripts/v23_render_supp.R`):
  - **Fig. S1**: Finite-sample calibration and power (marginal power, deep-tail null rejection, complete-family global-null and mixed-family FDP/sensitivity at $B = 199,999$, and parametric imbalance stress tests).
  - **Fig. S2**: Sequencing depth and guide composition sensitivity (Norman 130-pair depth comparison, 20-draw arm variance ratios, sign agreement, and Replogle *FDPS* guide concentration).
  - **Fig. S3**: Variance interactions and mean responses in Norman (mean-vs-variance scatter with Other/BH only/BY categories, pointwise 95% intervals for small-$|M|$ records, and single-arm mean effects).
  - **Fig. S4**: Sensitivity of the shared-estimation diagnostic (partition-balanced splits across Norman, Replogle and Wessels; paired $2 \times 2$ cell-capping sensitivity in Norman).
- **Supplementary tables and Source Data** (`../source_data/`): `Tables_S1-S4.xlsx` (five sheets), `TableS1–S4*.tsv`, `SourceData_Fig1.xlsx`, `INDEX.tsv`, and `RENUMBERING.tsv`.
- **Figure legends**: [CAPTIONS.md](CAPTIONS.md).
