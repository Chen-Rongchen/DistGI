# Paper figures

The scripts in `scripts/` reproduce Main Figures 1–4, Supplementary Figures S1–S2, Supplementary Table S1, and all six per-panel Source Data workbooks directly from the frozen summary tables in `../../results/tables/` and the read-only plotting caches in `data_cache/`.

Each figure is 180 mm wide and exported simultaneously as a Cairo vector PDF (with Arial Regular, Bold, and Italic embedded) and a matched 300 dpi PNG rendered via `ragg::agg_png()`. Panel letters are set at 14 pt bold Arial, body labels at ≥ 8 pt, and mathematical subscripts at ≥ 6 pt.

## Reproduce all figures

From the repository root, install the locked figure environment and render:

```bash
pixi install -e figures
pixi run -e figures plot-paper
pixi run verify-figures
```

Linux requires Fontconfig, licensed Arial fonts (Regular, Bold, Italic), and Poppler's `pdffonts` / `pdfinfo` for PDF verification:

```bash
fc-match -f '%{family}\n' Arial
fc-match -f '%{family}\n' 'Arial:style=Bold'
fc-match -f '%{family}\n' 'Arial:style=Italic'
```

## Outputs

- Main figures (`final/fig1.{pdf,png}` through `final/fig4.{pdf,png}`):
  - **Fig. 1**: Shared perturbation structure, error covariance, optimal allocation, and representative four-arm example (`SNAI1 + ZBTB10`, E2F targets in Norman).
  - **Fig. 2**: Calibrated variance-interaction discovery landscape, mean-versus-variance scatter, empirical null calibration, and Norman cell-selection/depth sensitivity.
  - **Fig. 3**: Contrast coefficient products, variance-constrained conditional null, paired arm-level sample splitting, and paired 2×2 downsampling experiment.
  - **Fig. 4**: Arm reuse multiplicity, first-order efficiency and weight-estimation cost, 20% two-stage pilot allocation, and empirical library resampling (R0–R2).
- Supplementary figures (`supplementary/figS1.{pdf,png}`, `supplementary/figS2.{pdf,png}`):
  - **Fig. S1**: Calibration across empirical and parametric nulls, full Wessels $q_{\mathrm{BH}}$ distribution, and Replogle *FDPS*-associated discoveries.
  - **Fig. S2**: Record-level depth effects, $\Delta I_V$ stratified by Subset sign, and arm-level variance ratios under multinomial thinning.
- Source Data and inventory (`../source_data/`): `SourceData_Fig1–4.xlsx`, `SourceData_FigS1–S2.xlsx`, and `TableS1_inventory.{xlsx,tsv}`.
- Figure legends: [CAPTIONS.md](CAPTIONS.md).
