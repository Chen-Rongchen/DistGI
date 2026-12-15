# Figure and Supplementary Material Legends

## Main figure legends

**Fig. 1. Shared perturbation structure, error covariance and cell allocation.** (a) Conceptual
framework on a minimal two-contrast network ($A + B$ and $A + C$). Left: shared control
($\mathrm{NT}$) and single perturbation $A$ (blue; illustrative reuse $r_a = 2$ versus $r_a = 1$
for unshared arms); schematic single-cell distributions compare double-perturbation variance
$V_{AB}$ (teal) with its multiplicative reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$
(dashed coral), defining $I_V = \log(V_{AB}/V_{AB}^{(0)}) = \ell_{AB} - \ell_A - \ell_B + \ell_{\mathrm{NT}}$
with $\ell_a = \log V_a$. Top right: an error $e_A = +\delta$ enters $\widehat{S}_A$ and
$\widehat{I}_V$ with opposite signs; under independent arm errors,
$\operatorname{Cov}(\widehat{S}_A, \widehat{I}_V) = -\operatorname{Var}(e_A) - \operatorname{Var}(e_{\mathrm{NT}})$
(schematic negative-covariance ellipse in repeated-sampling error coordinates $(e_{S_A}, e_{I_V})$).
Bottom right: fixed-budget allocation $n_a^* \propto \sqrt{r_a w_a}$ and reuse-only baseline
$n_a^* \propto \sqrt{r_a}$, compared with equal allocation on a common percentage scale for this
illustrative six-arm network. (b) Norman four-arm example (`SNAI1 + ZBTB10`, E2F targets): left,
cell-level program scores (violins with overlaid cells, mean $\pm$ 1 SD, cell counts $n$ in ticks);
right, arm SDs ($AB$ observed in teal) versus the multiplicative reference
$\mathrm{SD}(A)\cdot\mathrm{SD}(B)/\mathrm{SD}(\mathrm{NT}) = 0.241$ (coral diamond). Both single
perturbations widen variance relative to $\mathrm{NT}$, while $AB$ (SD 0.159) falls below the
multiplicative reference ($\mathrm{SD\ ratio} = 0.66$, $I_V = -0.83$) yet remains wider than
$\mathrm{NT}$. Underlying panel data: `paper/source_data/SourceData_Fig1.xlsx`.

**Fig. 2. Calibrated variance-interaction landscape and measurement sensitivity.** (a) BH- and
BY-significant discoveries per screen (light slate, BH; dark slate, BY; total tests in parentheses).
(b) Standardised mean interaction $M$ versus variance interaction $I_V$ across all 15,450
pair–program records, coloured by dataset where BH-significant (grey, non-significant); shaded band
marks $|M| \le 0.20$ (144 of 591 Norman BH discoveries, 39 also BY-significant). (c) Dataset-matched
empirical type I error calibration for Norman and Replogle at $\alpha = 0.01$ (open: 4/400 Norman,
5/400 Replogle) and $\alpha = 0.05$ (filled: 24/400 Norman, 19/400 Replogle; $M = 400$ null
replicates, $B = 1,999$ resamples; 95% Wilson CIs; dashed lines, nominal $\alpha$). (d) Norman
cell-selection and sequencing-depth sensitivity across the 130-pair common family: left, BH
discoveries in Original cells, high-depth Subset ($\ge 7,335$ UMIs) and multinomial-thinned
Resampled cells (7,335 UMIs), split into Retained from Original and New; right, retention rates
stratified by Original sign ($I_V < 0$, indigo; $I_V > 0$, coral). Underlying panel data:
`paper/source_data/SourceData_Fig2.xlsx`.

**Fig. 3. Shared estimation error and sampling precision shape apparent buffering.** Records are
first stratified by the signs of both single-perturbation contrasts into narrower
($\widehat{S}_A < 0, \widehat{S}_B < 0$) and wider ($\widehat{S}_A > 0, \widehat{S}_B > 0$) strata
(excluding mixed pairs); the buffering fraction within each stratum is then the proportion of
records with opposing interaction sign ($\widehat{I}_V > 0$ in narrower, $\widehat{I}_V < 0$ in
wider). (a) Four-arm contrast coefficients in $S_A$, $S_B$ and $I_V$ (top) and elementwise products
of coefficient vectors (bottom); shared arms carry $-1$ products whereas $AB$ enters only $I_V$.
(b) Buffering fraction under the arm-level variance-constrained conditional null (half-eye density
and 95% empirical quantile bar across 2,000 resamples, re-stratified per replicate; black diamond,
observed; dashed line, 87.5% theoretical reference under zero true single-arm and interaction
effects with independent, zero-mean, equal-variance Gaussian log-variance estimation errors).
(c) Paired sample splitting across 100 arm-level half-splits: single-arm contrasts and strata stay
fixed in $h_A$, while all four arms of $I_V$ use either $h_A$ (shared, ink) or $h_B$ (separate,
teal); $\Delta$ gives per-split paired median differences. (d) Paired $2 \times 2$ downsampling in
Norman under the coupled estimator (100 replicates; 138-cell cap, at most 69 cells per half): left,
buffering fractions across full versus capped non-control arms with $\mathrm{NT}$ full (solid) or
capped (dashed); right, per-replicate paired changes relative to Full and the second-order
$2 \times 2$ capping interaction
$\gamma = F_{\mathrm{all}} - F_{\mathrm{NT}} - F_{\mathrm{non\text{-}control}} + F_{\mathrm{full}}$
(medians and 2.5–97.5% empirical quantile intervals). Underlying panel data:
`paper/source_data/SourceData_Fig3.xlsx`.

**Fig. 4. Reuse-based cell allocation and empirical resampling.** Datasets are encoded consistently
across panels by colour and shape (circles, Norman CRISPRa; triangles, Replogle CRISPRi). (a) Arm
reuse multiplicity $r_a$ versus rank on a log scale, highlighting $\mathrm{NT}$ ($r_{\mathrm{NT}} = 131$
in Norman, 36 in Replogle); under equal weights, continuous allocation scales as $\sqrt{r_a}$.
(b) RMSE ratio ($\mathrm{RMSE}(\text{strategy})/\mathrm{RMSE}(\text{reuse})$; $y = 1.0$, dashed;
lower is more precise) versus realised weight heterogeneity $D = \mathrm{CV}_p^2(\sqrt{w})$: naive
fixed plug-in weights (coral; solid Norman, dashed Replogle), simulated oracle points, analytic
first-order curve $1/\sqrt{1 + D}$ (black) and real-network first-order positions (filled diamonds).
(c) Two-stage 20% pilot simulation under very-high heterogeneity (20 replicates; means and
2.5–97.5% intervals): RMSE ratio relative to reuse-based allocation for pooled plug-in, pooled
shrinkage, reuse and separate plug-in strategies. (d) Empirical library resampling at fixed total
budgets (60,000 cells in Norman, 20,000 in Replogle; 100 paired replicates; medians and 2.5–97.5%
intervals): paired RMSE reduction (%) of reuse-based relative to observed allocation under
finite-inventory R0, capacity-capped R1 and uncapped R2 sampling, with per-replicate win rates at
right. Underlying panel data: `paper/source_data/SourceData_Fig4.xlsx`.

## Supplementary material legends

**Table S1. Analysis inventory.** Summary of the three public combinatorial single-cell screens
analysed in this study (`paper/source_data/TableS1_inventory.xlsx` and `.tsv`): biological system,
GEO accession, eligible perturbation pairs, total pair–program tests across the 50 MSigDB Hallmark
gene sets, BH- and BY-significant discoveries, minimum BH-adjusted $q$-value, empirical
false-positive rate at $\alpha = 0.05$ under the dataset-matched null, reuse-weighted arm-weight
heterogeneity $\mathrm{CV}_p^2(\sqrt{w}) = \mathbb{E}_p(w) / \mathbb{E}_p^2(\sqrt{w}) - 1$
with $p_a = \sqrt{r_a} / \sum_b \sqrt{r_b}$, and median per-replicate paired RMSE reductions under
empirical resampling regimes R0 (without replacement, capacity-capped), R1 (with replacement,
capacity-capped) and R2 (with replacement, uncapped) at fixed total budgets of 60,000 cells (Norman)
and 20,000 cells (Replogle). Em-dashes (—) indicate analyses not applicable to Wessels.

**Fig. S1. Calibration across nulls, Wessels $q$-value distribution and Replogle *FDPS*-associated
discoveries.** (a) Empirical false-positive rates with 95% Wilson score confidence intervals
($M = 400$ null replicates, $B = 1,999$ resamples) for dataset-matched nulls (Norman, Replogle;
blue) and parametric stress tests (Gaussian, Lognormal and $t$ with $\mathrm{df} = 6$; coral;
balanced 200 cells/arm plotted upper, unbalanced Wessels-median 424/93/83/182 cells plotted lower)
at $\alpha = 0.01$ (open) and $\alpha = 0.05$ (filled); dashed lines mark nominal $\alpha$.
(b) Distribution of BH-adjusted $q$-values across all 7,100 Wessels pair–program records (dashed
line, $q = 0.05$; minimum $q = 0.124$). (c) All 72 Replogle BH discoveries plotted by $I_V$ and
partner guide/construct: 66 involve `sgFDPSb` (coral), 3 involve `sgFDPSa` (purple) and 3 are other
pairs (grey); circles denote BH only and diamonds denote records also passing BY ($q_{\mathrm{BY}} \le 0.05$).
Underlying panel data (including the 1:10 scaled Norman-like ratio stress test `norman_ratio_stress`):
`paper/source_data/SourceData_FigS1.xlsx`; arm-level *FDPS* integrity summary:
`docs/fdps_integrity_summary.md`.

**Fig. S2. Record-level effects of sequencing depth and cell selection in Norman.** (a) $I_V$ at
matched depth (7,335 UMIs) versus full depth (high-depth Subset) across all 6,500 pair–program
records (dashed identity line $y = x$; overall median paired change $+0.02$). (b) Within-record
shifts $\Delta I_V = I_{V,\mathrm{matched}} - I_{V,\mathrm{subset}}$ stratified by the Subset
$I_V$ sign ($I_{V,\mathrm{subset}} < 0$ and $I_{V,\mathrm{subset}} > 0$, distinct from the
full-library Original condition), showing opposite-sign median shifts ($+0.076$ and $-0.045$;
because $\Delta I_V$ shares $I_{V,\mathrm{subset}}$ with the stratifying sign, these shifts can
include regression to the mean alongside depth-dependent variance compression). (c) Arm-level
variance ratios between matched-depth and full-depth Subset cells by arm class ($\mathrm{NT}$;
single arms $A, B$; double arms $AB$; dashed line marks equal variance $1.0$). Underlying panel
data: `paper/source_data/SourceData_FigS2.xlsx`.
