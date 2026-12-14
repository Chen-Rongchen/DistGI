# Figure and Supplementary Material Legends

## Figure legends

**Fig. 1. Shared perturbation structure, error covariance and cell allocation.** (a) Conceptual
framework illustrated on a minimal two-contrast network. Left: six experimental arms form two
overlapping four-arm contrasts ($A + B$ and $A + C$) sharing the non-targeting control
($\mathrm{NT}$) and single perturbation $A$ (blue; illustrative reuse counts $r_a = 2$ versus
$r_a = 1$ for unshared arms $B$, $C$, $AB$ and $AC$, contrasted with empirical screen reuse up to
$r_{\mathrm{NT}} = 131$ in Fig. 4a); schematic
single-cell distributions compare observed double-perturbation variance $V_{AB}$ (teal) with its
multiplicative reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$ (dashed coral), and arm
log-variances $\ell_a = \log V_a$ define the variance interaction
$I_V = \log(V_{AB}/V_{AB}^{(0)}) = \ell_{AB} - \ell_A - \ell_B + \ell_{\mathrm{NT}}$. Top right:
within the $A + B$ contrast, an estimation error $e_A = +\delta$ enters the single-arm effect
($\Delta \widehat{S}_A = +\delta$, teal) and the variance interaction
($\Delta \widehat{I}_V = -\delta$, coral) with opposite signs, inducing negative estimation
covariance
$\operatorname{Cov}(\widehat{S}_A, \widehat{I}_V) = -\operatorname{Var}(e_A) - \operatorname{Var}(e_{\mathrm{NT}})$
under independent arm errors (schematic negative-covariance ellipse in error coordinates
$(e_{S_A}, e_{I_V})$ illustrating opposite signs and apparent buffering, not empirical data;
Fig. 3). Bottom right: across the network at fixed cell budget $\sum_a n_a = N$, minimising
first-order total interaction variance yields optimal allocation $n_a^* \propto \sqrt{r_a w_a}$
(normalised as $n_a^* = N\sqrt{r_a w_a}/\sum_b\sqrt{r_b w_b}$), reducing under uniform arm weights
to the reuse-only baseline $n_a^* \propto \sqrt{r_a}$; illustrative bar charts on a common percentage
scale compare equal allocation (16.7% per arm) with reuse-based allocation in this six-arm example
(20.7% for shared arms $\mathrm{NT}$ and $A$ versus 14.6% for unshared arms; Fig. 4). (b) Illustrative four-arm
example from Norman (`SNAI1 + ZBTB10`, E2F-target program): left, cell-level program scores per arm
(violins with overlaid cells, mean $\pm$ 1 SD, cell counts $n$ in axis ticks); right, arm standard
deviations as horizontal lollipops ($AB$ observed in teal) compared with the multiplicative
reference $\mathrm{SD}(A)\cdot\mathrm{SD}(B)/\mathrm{SD}(\mathrm{NT}) = 0.241$ (coral diamond).
Both single perturbations increase program-score variance relative to $\mathrm{NT}$ (SD 0.120 and
0.151 versus 0.076); the observed $AB$ standard deviation (0.159) falls below its multiplicative
reference ($\mathrm{SD\ ratio} = 0.66$, $I_V = -0.83$) while remaining above $\mathrm{NT}$.

**Fig. 2. Calibrated variance-interaction landscape and measurement sensitivity.** (a) Number of
tests and nominal BH- and BY-significant discoveries per screen (paired bars: light slate, BH;
dark slate, BY; total tests per screen in parentheses on the y-axis). (b) Standardised mean interaction $M$ against variance
interaction $I_V$ across all 15,450 pair–program records, coloured by dataset where BH-significant
(grey, non-significant); the shaded band marks $|M| \le 0.20$ (containing 144 of 591 Norman BH
discoveries, 39 passing BY). (c) Dataset-matched empirical null calibration at nominal
$\alpha = 0.01$ (open circles) and $\alpha = 0.05$ (filled circles) for Norman and Replogle
($M = 400$ randomly sampled null pair–program replicates, $B = 1,999$ resamples per replicate; error
bars, 95% Wilson score confidence intervals; vertical dashed lines, nominal $\alpha = 0.01$ and
$0.05$). (d)
Cell-selection and sequencing-depth sensitivity in Norman over the 130-pair common family: left, BH
discoveries in Original cells (584), high-depth Subset ($\ge 7,335$ UMIs; 240 total: 214 Retained
from Original [36.6%] and 26 New) and multinomial-thinned Resampled cells (7,335 UMIs; 109 total:
96 Retained [16.4%] and 13 New); right, stratum-specific retention rates by Original sign
($I_V < 0$, indigo; $I_V > 0$, coral).

**Fig. 3. Shared estimation error and sampling precision shape apparent buffering.** (a) Contrast
coefficients of the four arms in $S_A$, $S_B$ and $I_V$ (top) and their elementwise coefficient
products $S_A I_V$ and $S_B I_V$ (bottom); shared arms ($\mathrm{NT}$, $A$, $B$) carry opposite
signs ($-1$ product), whereas $AB$ enters only $I_V$. (b) Buffering fraction under the arm-level
variance-constrained conditional null (half-eye density and 95% empirical quantile bar across 2,000
resamples; black diamond, observed data; vertical dashed line, 87.5% ideal i.i.d. Gaussian
reference) across the four dataset $\times$ stratum rows. (c) Sample splitting across 100 paired arm-level half-splits: single-perturbation contrasts and
directional strata remain fixed in $h_A$, while all four arms ($AB$, $A$, $B$, $\mathrm{NT}$)
entering $I_V$ are evaluated either in the same half $h_A$ (shared sample, ink) or in the disjoint
half $h_B$ (separate sample, teal); $\Delta$ gives the per-split paired median difference ($-0.39$,
$-0.39$, $-0.20$ and $-0.07$). (d) Paired $2 \times 2$ downsampling experiment in Norman (100
replicates; uniform 138-cell cap, at most 69 cells per half): left, buffering fractions for full versus
capped non-control arms with $\mathrm{NT}$ full (solid) or capped (dashed), showing medians and
2.5–97.5% empirical quantile intervals; right, per-replicate paired changes from capping
$\mathrm{NT}$ only, non-control arms, all arms, and their sub-additive $2 \times 2$ capping
interaction ($-0.058$ narrower, $-0.048$ wider).

**Fig. 4. Reuse-based cell allocation and empirical resampling.** Across all four panels, datasets
are encoded consistently by colour and shape (including the coral naive plug-in series in panel b:
circles, Norman CRISPRa; triangles, Replogle CRISPRi). (a) Arm reuse multiplicity $r_a$ against
rank on a log scale, highlighting the non-targeting control arm ($\mathrm{NT}$ 131 in Norman,
$\mathrm{NT}$ 36 in Replogle). (b) Weight-estimation cost and first-order efficiency against
realised weight heterogeneity $\bar{D}$, expressed as RMSE relative to reuse-based allocation
($y = 1.0$, dashed): naive fixed plug-in weight estimation (coral lines and symbols; Norman solid,
Replogle dashed) incurs a 7–12% penalty across scenarios, whereas the analytic first-order
prediction $1/\sqrt{1 + \bar{D}}$ (solid black line) closely matches simulated oracle points below
$1.0$; filled diamonds mark real-network empirical heterogeneities ($\mathrm{CV}^2 = 0.0091$ in
Norman and $0.0219$ in Replogle). (c) Two-stage pilot design (20% pilot budget, very-high heterogeneity scenario, 20 replicates,
means and 2.5–97.5% empirical quantile intervals): RMSE relative to reuse-based allocation (dashed
line, shaded band) for pooled plug-in, pooled shrinkage, reuse allocation and separate plug-in
strategies. (d) Empirical
resampling on real libraries (100 paired replicates, medians and 2.5–97.5% empirical quantile
intervals): paired RMSE reduction (%) of reuse-based allocation relative to observed allocations
under without-replacement finite-inventory sampling (R0), with-replacement sampling with observed
capacity ceilings (R1) and with-replacement sampling without ceilings (R2); right columns report
per-replicate win rates for Norman and Replogle.

## Supplementary material legends

**Table S1. Analysis inventory.** Screens and biological systems, GEO accessions, eligible
perturbation pairs, total pair–program tests, BH- and BY-significant discoveries, minimum
BH-adjusted $q$-value, empirical false-positive rate at $\alpha = 0.05$ under the dataset-matched
null, reuse-weighted arm-weight heterogeneity ($\mathrm{CV}_p^2(\sqrt{w})$ with $p_a = \sqrt{r_a} / \sum_b \sqrt{r_b}$) and median R0, R1 and R2 empirical
resampling RMSE reductions.

**Fig. S1. Calibration across nulls, Wessels $q$-value distribution and Replogle *FDPS*-associated
discoveries.** (a) Empirical false-positive rates with 95% Wilson score confidence intervals
($M = 400$ null pair–program replicates per empirical screen or synthetic replicates per parametric
configuration, $B = 1,999$ resamples) for dataset-matched nulls (Norman, Replogle; blue) and
parametric stress tests (Gaussian, Lognormal and $t$ ($\mathrm{df} = 6$); coral; balanced arm sizes
of 200 cells per arm plotted upper and unbalanced Wessels-median arm sizes of 424, 93, 83 and 182
cells plotted lower) at nominal $\alpha = 0.01$ (open circles) and $\alpha = 0.05$ (filled circles);
vertical dashed lines mark $0.01$ and $0.05$. (b) Full distribution of BH-adjusted $q$-values across
all 7,100 Wessels pair–program records (dashed vertical line, $q = 0.05$; minimum $q = 0.124$).
(c) All 72 Replogle BH discoveries plotted by $I_V$ and partner guide/construct: 66 involve
`sgFDPSb` (coral), 3 involve `sgFDPSa` (purple) and 3 are other pairs (grey); circles denote BH only
and diamonds denote records also passing BY ($q_{\mathrm{BY}} \le 0.05$). Complete underlying tables — including the 1:10 scaled Norman-like ratio stress test (970, 50, 50
and 25 cells; `norman_ratio_stress`) — are provided in `SourceData_FigS1.xlsx`.

**Fig. S2. Record-level effects of sequencing depth and cell selection in Norman.** (a) $I_V$ at
matched depth (7,335 UMIs) against $I_V$ at full depth (high-depth Subset) across all 6,500
pair–program records; the dashed line is identity ($y = x$) and the overall median paired change is
$+0.02$. (b) Distribution of within-record changes $\Delta I_V = I_{V,\mathrm{matched}} - I_{V,\mathrm{subset}}$
stratified by the Subset $I_V$ sign ($I_{V,\mathrm{subset}} < 0$ and $I_{V,\mathrm{subset}} > 0$,
distinct from the full-library Original condition), showing attenuation toward zero in both
directions. (c) Arm-level variance ratios between matched-depth and full-depth Subset cells by arm
class ($\mathrm{NT}$; single perturbations, $A, B$; double perturbations, $AB$); the horizontal
dashed line marks equal variance ($1.0$). Complete underlying tables are provided in
`SourceData_FigS2.xlsx`.
