# Methods overview

This document summarises the statistical definitions, diagnostics, simulations, and verification scripts implemented in DistGI `v2.3.0`.

## 1. Four-arm log-variance contrast and constrained resampling

For each eligible combinatorial four-arm design comprising a non-targeting control ($\mathrm{NT}$), two single perturbations ($A$, $B$), and their double perturbation ($AB$), each cell is scored across the 50 MSigDB Hallmark gene sets as the mean $\log(1 + \mathrm{CP10K})$ over retained member genes (detected in at least 5% of control cells, requiring at least 10 genes per set).

Let $s_c^2$ denote the unbiased sample variance ($n_c - 1$ divisor) and $\tilde{s}_c^2$ the empirical population variance ($n_c$ divisor) of a program score in arm $c$. The log-variance interaction is

$$I_V = \log s_{AB}^2 - \log s_A^2 - \log s_B^2 + \log s_{\mathrm{NT}}^2$$

measuring departure from the multiplicative variance reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$. Across the 15,450 eligible records, `scripts/analysis/revision_truth.py --reference` compares the sign of $I_V$ against the direct control log-variance ratio $\log(s_{AB}^2/s_{\mathrm{NT}}^2)$.

Null distributions are generated in `scripts/calib_core.py` using a variance-constrained non-parametric bootstrap ($B = 199,999$, add-one $P$-value) that rescales $AB$ residuals to match the multiplicative reference under the $n_c$ divisor while evaluating test statistics on the $n_c - 1$ scale, reusing one arm-level resample per unique arm per replicate across the combinatorial network.

## 2. Candidate sensitivity and calibration diagnostics

- `scripts/analysis/revision.py` & `scripts/analysis/revision_checks.py`: technical-partition stratified resampling (8 Norman GEM groups, 6 Replogle GEM groups recovered by barcode, 4 Wessels lanes), leave-one-partition sensitivity, non-*FDPS* Replogle refitting, alternative normalisation (median library size, square-root CP10K) and control-standardised gene scoring, and pointwise 2,000-bootstrap intervals for $M$ and $I_V$.
- `scripts/analysis/run_norman_depth_sensitivity_v2.py` & `scripts/analysis/revision_depth.py`: Original, high-depth Subset ($\ge 7,335$ UMIs), 20 multinomial (with-replacement) and 20 multivariate-hypergeometric (without-replacement) UMI thinning replicates over the 130-pair common Norman family.
- `scripts/analysis/revision_diagnostics.py` & `scripts/analysis/revision_family.py`: 2,000-draw marginal null/power calibration ($B = 9,999$), 100-family complete-null and 5% mixed-signal calibrations at full production resolution ($B = 199,999$), and small-sample bias–variance checks.
- `scripts/analysis/calibration_study.py`: parametric stress tests (Gaussian, Lognormal, Student $t_6$) across balanced, Wessels-median unbalanced, and 1:10 scaled Norman-like arm sizes.

## 3. Shared estimation error, paired splitting, and ground-truth validation

- Analytic within-contrast covariance: with single-shift coefficient matrix $H$ and interaction row $C = (1, -1, -1, 1)$, the local cross-covariance is $H\Sigma C^\top$, giving $\operatorname{Cov}(\widehat{S}_A, \widehat{I}_V) = -\operatorname{Var}(e_A) - \operatorname{Var}(e_{\mathrm{NT}})$ under independent arm errors.
- `scripts/analysis/q6_null_shared.py` supplies the full-sample observations and 2,000 conditional-null draws in Figure 2b.
- `scripts/analysis/revision_twoway.py` splits each eligible arm once per replicate and reuses the two disjoint halves across the network. Let $F_{ij}$ denote the buffering fraction with directions defined in half $i$ and interactions estimated in half $j$. Shared averages $F_{11}$ and $F_{22}$. Split averages $F_{12}$ and $F_{21}$. Figure 2c reports one difference (Split minus Shared) per split over 100 splits. The analysis includes all directionally eligible records with at least 40 cells per arm, independently of nominal BH or BY selection.
- The same script repeats both pairings within technical partitions and evaluates the 22 fixed Norman candidates in both directions. In Figure S4d it compares the two capping interactions as $\gamma_{\mathrm{shared}}-\gamma_{\mathrm{split}}$, with at most 69 cells per half for capped arms.
- `scripts/analysis/revision_truth_twoway.py` uses 1,000 independent 56-arm Gaussian networks (seed 20261216). Counts are pooled across networks within each direction before averaging the two fractions. The oracle uses true single-arm directions with the same estimated interactions. Monte Carlo standard errors account for both directions within each network.

## 4. Network contrast trace, reuse-based allocation, and benchmarks

- Let $C_{\mathrm{net}}$ stack the four-arm contrast rows $C$ across all eligible pairs with squared column norms $r_a = \sum_i c_{ia}^2$. Averaging total contrast variance across the $P = 50$ Hallmark programs under independent arm errors and first-order arm variances $(\kappa_{ap} - 1)/n_a$ gives:

$$L(n) = \frac{1}{P}\sum_{p=1}^P \operatorname{tr}(C_{\mathrm{net}}\Sigma_p C_{\mathrm{net}}^\top) \approx \sum_a \frac{r_a w_a}{n_a}, \qquad w_a = \frac{1}{P}\sum_{p=1}^P \kappa_{ap} - 1$$

- Cauchy–Schwarz optimality yields $n_a^* \propto \sqrt{r_a w_a}$ and reuse baseline $n_a^{\mathrm{reuse}} \propto \sqrt{r_a}$ with variance ratio $1 + D$ and first-order RMSE efficiency $1/\sqrt{1 + D}$, where $D = \mathrm{CV}_p^2(\sqrt{w})$ and $p_a = \sqrt{r_a}/\sum_b \sqrt{r_b}$.
- `scripts/analysis/revision_replay.py`: nested-prefix fixed-budget empirical library resampling across R2 (uncapped, with replacement), R1 (capacity-capped, with replacement), and R0 (capacity-capped, without replacement) at 60,000 cells (Norman), 20,000 cells (Replogle), and 15,000 cells (Wessels).
- `scripts/analysis/revision_pilot.py`: 100-replicate paired 20% two-stage pilot simulations comparing direct reuse, pooled adaptive, shrinkage, separate-pilot, and oracle allocations across five kurtosis-heterogeneity levels.
