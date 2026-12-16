# Methods overview

This document summarises the statistical definitions, diagnostics, simulations, and verification scripts implemented in DistGI `v2.3.0`.

## 1. Four-arm log-variance contrast and constrained resampling

For each eligible combinatorial four-arm design comprising a non-targeting control (NT), two single perturbations (*A*, *B*), and their double perturbation (*AB*), each cell is scored across the 50 MSigDB Hallmark gene sets as the mean log(1 + CP10K) over retained member genes (detected in at least 5% of control cells, requiring at least 10 genes per set).

Let <i>s</i><sup>2</sup><sub><i>c</i></sub> denote the unbiased sample variance (<i>n</i><sub><i>c</i></sub> − 1 divisor) and <i>s̃</i><sup>2</sup><sub><i>c</i></sub> the empirical population variance (<i>n</i><sub><i>c</i></sub> divisor) of a program score in arm <i>c</i>. The log-variance interaction is:

> <i>I</i><sub>V</sub> = log <i>s</i><sup>2</sup><sub><i>AB</i></sub> − log <i>s</i><sup>2</sup><sub><i>A</i></sub> − log <i>s</i><sup>2</sup><sub><i>B</i></sub> + log <i>s</i><sup>2</sup><sub>NT</sub>

measuring departure from the multiplicative variance reference <i>V</i><sub><i>AB</i></sub><sup>(0)</sup> = <i>V</i><sub><i>A</i></sub><i>V</i><sub><i>B</i></sub> / <i>V</i><sub>NT</sub>. Across the 15,450 eligible records, `scripts/analysis/revision_truth.py --reference` compares the sign of <i>I</i><sub>V</sub> against the direct control log-variance ratio log(<i>s</i><sup>2</sup><sub><i>AB</i></sub> / <i>s</i><sup>2</sup><sub>NT</sub>).

Null distributions are generated in `scripts/calib_core.py` using a variance-constrained non-parametric bootstrap (<i>B</i> = 199,999, add-one <i>P</i>-value) that rescales <i>AB</i> residuals to match the multiplicative reference under the <i>n</i><sub><i>c</i></sub> divisor while evaluating test statistics on the <i>n</i><sub><i>c</i></sub> − 1 scale, reusing one arm-level resample per unique arm per replicate across the combinatorial network.

## 2. Candidate sensitivity and calibration diagnostics

- `scripts/analysis/revision.py` & `scripts/analysis/revision_checks.py`: technical-partition stratified resampling (8 Norman GEM groups, 6 Replogle GEM groups recovered by barcode, 4 Wessels lanes), leave-one-partition sensitivity, non-*FDPS* Replogle refitting, alternative normalisation (median library size, square-root CP10K) and control-standardised gene scoring, and pointwise 2,000-bootstrap intervals for <i>M</i> and <i>I</i><sub>V</sub>.
- `scripts/analysis/run_norman_depth_sensitivity_v2.py` & `scripts/analysis/revision_depth.py`: Original, high-depth Subset (≥ 7,335 UMIs), 20 multinomial (with-replacement) and 20 multivariate-hypergeometric (without-replacement) UMI thinning replicates over the 130-pair common Norman family.
- `scripts/analysis/revision_diagnostics.py` & `scripts/analysis/revision_family.py`: 2,000-draw marginal null/power calibration (<i>B</i> = 9,999), 100-family complete-null and 5% mixed-signal calibrations at full production resolution (<i>B</i> = 199,999), and small-sample bias–variance checks.
- `scripts/analysis/calibration_study.py`: parametric stress tests (Gaussian, Lognormal, Student <i>t</i><sub>6</sub>) across balanced, Wessels-median unbalanced, and 1:10 scaled Norman-like arm sizes.

## 3. Shared estimation error, paired splitting, and ground-truth validation

- Analytic within-contrast covariance: with single-shift coefficient matrix <i>H</i> and interaction row <i>C</i> = (1, −1, −1, 1), the local cross-covariance is <i>H</i>Σ<i>C</i><sup>⊤</sup>, giving Cov(<i>Ŝ</i><sub><i>A</i></sub>, <i>Î</i><sub>V</sub>) = −Var(<i>e</i><sub><i>A</i></sub>) − Var(<i>e</i><sub>NT</sub>) under independent arm errors.
- `scripts/analysis/q6_null_shared.py` supplies the full-sample observations and 2,000 conditional-null draws in Figure 2b.
- `scripts/analysis/revision_twoway.py` splits each eligible arm once per replicate and reuses the two disjoint halves across the network. Let <i>F</i><sub><i>ij</i></sub> denote the buffering fraction with directions defined in half <i>i</i> and interactions estimated in half <i>j</i>. Shared averages <i>F</i><sub>11</sub> and <i>F</i><sub>22</sub>. Split averages <i>F</i><sub>12</sub> and <i>F</i><sub>21</sub>. Figure 2c reports one difference (Split minus Shared) per split over 100 splits. The analysis includes all directionally eligible records with at least 40 cells per arm, independently of nominal BH or BY selection.
- The same script repeats both pairings within technical partitions and evaluates the 22 fixed Norman candidates in both directions. In Figure S4d it compares the two capping interactions as <i>γ</i><sub>shared</sub> − <i>γ</i><sub>split</sub>, with at most 69 cells per half for capped arms.
- `scripts/analysis/revision_truth_twoway.py` uses 1,000 independent 56-arm Gaussian networks (seed 20261216). Counts are pooled across networks within each direction before averaging the two fractions. The oracle uses true single-arm directions with the same estimated interactions. Monte Carlo standard errors account for both directions within each network.

## 4. Network contrast trace, reuse-based allocation, and benchmarks

- Let <i>C</i><sub>net</sub> stack the four-arm contrast rows <i>C</i> across all eligible pairs with squared column norms <i>r</i><sub><i>a</i></sub> = Σ<sub><i>i</i></sub> <i>c</i><sup>2</sup><sub><i>ia</i></sub>. Averaging total contrast variance across the <i>P</i> = 50 Hallmark programs under independent arm errors and first-order arm variances (<i>κ</i><sub><i>ap</i></sub> − 1)/<i>n</i><sub><i>a</i></sub> gives:

> <i>L</i>(<i>n</i>) = (1/<i>P</i>) Σ<sub><i>p</i>=1..<i>P</i></sub> tr(<i>C</i><sub>net</sub> Σ<sub><i>p</i></sub> <i>C</i><sub>net</sub><sup>⊤</sup>) ≈ Σ<sub><i>a</i></sub> (<i>r</i><sub><i>a</i></sub><i>w</i><sub><i>a</i></sub> / <i>n</i><sub><i>a</i></sub>), &emsp; <i>w</i><sub><i>a</i></sub> = (1/<i>P</i>) Σ<sub><i>p</i>=1..<i>P</i></sub> <i>κ</i><sub><i>ap</i></sub> − 1

- Cauchy–Schwarz optimality yields <i>n</i><sub><i>a</i></sub><sup>*</sup> ∝ √(<i>r</i><sub><i>a</i></sub><i>w</i><sub><i>a</i></sub>) and reuse baseline <i>n</i><sub><i>a</i></sub><sup>reuse</sup> ∝ √<i>r</i><sub><i>a</i></sub> with variance ratio 1 + <i>D</i> and first-order RMSE efficiency 1/√(1 + <i>D</i>), where <i>D</i> = CV<sub><i>p</i></sub><sup>2</sup>(√<i>w</i>) and <i>p</i><sub><i>a</i></sub> = √<i>r</i><sub><i>a</i></sub> / Σ<sub><i>b</i></sub> √<i>r</i><sub><i>b</i></sub>.
- `scripts/analysis/revision_replay.py`: nested-prefix fixed-budget empirical library resampling across R2 (uncapped, with replacement), R1 (capacity-capped, with replacement), and R0 (capacity-capped, without replacement) at 60,000 cells (Norman), 20,000 cells (Replogle), and 15,000 cells (Wessels).
- `scripts/analysis/revision_pilot.py`: 100-replicate paired 20% two-stage pilot simulations comparing direct reuse, pooled adaptive, shrinkage, separate-pilot, and oracle allocations across five kurtosis-heterogeneity levels.
