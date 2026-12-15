# Methods overview

This note summarises the statistical workflow implemented across `scripts/` and `scripts/analysis/`.

## 1. Four-arm variance interaction and constrained resampling

For a non-targeting control arm ($\mathrm{NT}$), two single perturbations ($A$, $B$), and their double perturbation ($AB$), each cell is scored across the 50 MSigDB Hallmark gene sets as the mean $\log(1 + \mathrm{CP10K})$ over retained member genes (detected in at least 5% of control cells, requiring at least 10 genes per set).

Let $s_c^2$ denote the unbiased sample variance ($n_c - 1$ divisor) and $\tilde{s}_c^2$ the empirical population variance ($n_c$ divisor) of a program score in arm $c$. The log-variance interaction is:

$$I_V = \log s_{AB}^2 - \log s_A^2 - \log s_B^2 + \log s_{\mathrm{NT}}^2$$

measuring departure from the multiplicative variance reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$. Null distributions are generated in `scripts/calib_core.py` using a variance-constrained non-parametric bootstrap ($B = 199,999$, add-one $P$-value) that rescales $AB$ residuals to match the multiplicative reference under the $n_c$ divisor while evaluating test statistics on the $n_c - 1$ scale, reusing one arm-level resample per unique arm per replicate across the combinatorial network.

## 2. Calibration and measurement sensitivity (Study 1)

- `scripts/analysis/calibration_matched.py`: dataset-matched empirical null calibration ($M = 400$ randomly sampled eligible pair–program records, $B = 1,999$ resamples) in Norman and Replogle.
- `scripts/analysis/calibration_study.py`: parametric stress tests (Gaussian, Lognormal, and $t$ with $\mathrm{df} = 6$) across balanced (200 cells/arm), Wessels-median unbalanced (424/93/83/182), and 1:10 scaled Norman-like (970/50/50/25) arm sizes.
- `scripts/analysis/run_norman_depth_sensitivity_v2.py`: paired Original, high-depth Subset ($\ge 7,335$ UMIs), and multinomial-thinned Resampled ($7,335$ UMIs) evaluation over the 130-pair common family in Norman.
- `scripts/analysis/check_replogle_fdps_integrity.py`: arm-level cell-count and UMI integrity summary for Replogle *FDPS*-associated constructs (see [FDPS integrity summary](fdps_integrity_summary.md)).

## 3. Shared estimation error and precision interventions (Studies 2–4)

- Analytic within-contrast covariance: because $S_A = \ell_A - \ell_{\mathrm{NT}}$ and $I_V = \ell_{AB} - \ell_A - \ell_B + \ell_{\mathrm{NT}}$ share $\mathrm{NT}$ and $A$ with opposite signs, independent arm errors yield $\operatorname{Cov}(\widehat{S}_A, \widehat{I}_V) = -\operatorname{Var}(e_A) - \operatorname{Var}(e_{\mathrm{NT}})$.
- `scripts/analysis/q6_null_shared.py`: arm-level variance-constrained conditional null ($B = 2,000$ shared resamples, re-stratifying records per replicate by single-perturbation signs into narrower, wider, and mixed strata) and 100 paired arm-level sample splits comparing coupled ($h_A$ for all arms) versus decoupled ($h_A$ for single-arm shifts and strata, $h_B$ for all four arms of $I_V$) estimators.
- `scripts/analysis/run_nt_counterfactual.py`: paired $2 \times 2$ downsampling experiment in Norman (100 replicates; uniform 138-cell cap, at most 69 cells per half), evaluating per-replicate paired changes and the $2 \times 2$ capping interaction $\gamma = F_{\mathrm{all}} - F_{\mathrm{NT}} - F_{\mathrm{non\text{-}control}} + F_{\mathrm{full}}$ within each stratum under both coupled and decoupled estimators.

## 4. Reuse-based cell allocation and empirical resampling (Study 5)

- Under fixed total cell budget $N$, arm reuse multiplicity $r_a$ (number of four-arm pair contrasts containing arm $a$), positive within-arm variances, finite fourth moments, and cross-program mean kurtosis weight $w_a = P^{-1}\sum_{p=1}^P (\kappa_{ap} - 1)$ across the $P = 50$ Hallmark programs, minimising first-order total interaction variance yields $n_a^* \propto \sqrt{r_a w_a}$.
- Reuse-based allocation ($n_a \propto \sqrt{r_a}$) attains variance ratio $1 + \mathrm{CV}_p^2(\sqrt{w})$ with $p_a = \sqrt{r_a}/\sum_b \sqrt{r_b}$ and first-order RMSE efficiency $1/\sqrt{1 + \mathrm{CV}_p^2(\sqrt{w})}$.
- Controlled kurtosis-heterogeneity simulations (`scripts/simulation/hetero.py`, `scripts/analysis/run_allocation_hetero.py`) draw arm scores calibrated to target Pearson kurtoses $\kappa$ using symmetric distributions standardised by their theoretical mean and variance: generalized normal (Subbotin) for $\kappa > 3$, Gaussian for $\kappa = 3$, and symmetric Beta for $1.85 \le \kappa < 3$.
- Two-stage 20% pilot simulations (`scripts/analysis/run_allocation_two_stage.py`) compare pooled (pilot cells retained) versus separate (pilot cells discarded) adaptive allocation and evaluate pilot weight agreement against the simulated true-kurtosis weights across the four non-homogeneous heterogeneity scenarios.
- Empirical library resampling (`scripts/analysis/export_r0_allocations.py`, `scripts/analysis/replay_r012.py`) benchmarks fixed-budget precision gains at 60,000 cells (Norman) and 20,000 cells (Replogle) under regimes R0 (without replacement, capacity-capped), R1 (with replacement, capacity-capped), and R2 (with replacement, uncapped).
