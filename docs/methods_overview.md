# Methods overview

This note summarises the statistical workflow implemented across `scripts/` and `scripts/analysis/`.

## 1. Four-arm variance interaction and constrained resampling

For a non-targeting control arm ($\mathrm{NT}$), two single perturbations ($A$, $B$), and their double perturbation ($AB$), each cell is scored across the 50 MSigDB Hallmark gene sets as the mean $\log(1 + \mathrm{CP10K})$ over retained member genes (detected in at least 5% of control cells, requiring at least 10 genes per set).

Let $s_c^2$ denote the unbiased sample variance ($n_c - 1$ divisor) and $\tilde{s}_c^2$ the empirical population variance ($n_c$ divisor) of a program score in arm $c$. The log-variance interaction is:

$$I_V = \log s_{AB}^2 - \log s_A^2 - \log s_B^2 + \log s_{\mathrm{NT}}^2$$

measuring departure from the multiplicative variance reference $V_{AB}^{(0)} = V_A V_B / V_{\mathrm{NT}}$. Null distributions are generated in `scripts/calib_core.py` using a variance-constrained non-parametric bootstrap ($B = 199,999$, add-one $P$-value) that rescales $AB$ residuals to match the multiplicative reference under the $n_c$ divisor while evaluating test statistics on the $n_c - 1$ scale, reusing one arm-level resample per unique arm per replicate across the combinatorial network.

## 2. Calibration and measurement sensitivity (Study 1)

- `scripts/analysis/calibration_matched.py`: dataset-matched empirical null calibration ($M = 400$ randomly sampled eligible pair–program records, $B = 1,999$ resamples) in Norman and Replogle.
- `scripts/analysis/calibration_study.py`: parametric stress tests (Gaussian, Lognormal, and $t$ with $\mathrm{df} = 6$) across balanced, Wessels-median unbalanced, and 1:10 scaled Norman-like arm sizes.
- `scripts/analysis/run_norman_depth_sensitivity_v2.py`: paired Original, high-depth Subset ($\ge 7,335$ UMIs), and multinomial-thinned Resampled ($7,335$ UMIs) evaluation over the 130-pair common family in Norman.

## 3. Shared estimation error and precision interventions (Studies 2–4)

- Analytic within-contrast covariance: because $S_A = \ell_A - \ell_{\mathrm{NT}}$ and $I_V = \ell_{AB} - \ell_A - \ell_B + \ell_{\mathrm{NT}}$ share $\mathrm{NT}$ and $A$ with opposite signs, independent arm errors yield $\operatorname{Cov}(\widehat{S}_A, \widehat{I}_V) = -\operatorname{Var}(e_A) - \operatorname{Var}(e_{\mathrm{NT}})$.
- `scripts/analysis/q6_null_shared.py`: arm-level variance-constrained conditional null ($B = 2,000$ shared resamples, re-stratifying records per replicate into narrower, wider, and mixed strata) and 100 paired arm-level sample splits comparing coupled ($h_A$ for all arms) versus decoupled ($h_A$ for single-arm shifts and strata, $h_B$ for all four arms of $I_V$) estimators.
- `scripts/analysis/run_nt_counterfactual.py`: paired $2 \times 2$ downsampling experiment in Norman (100 replicates; uniform 138-cell cap, at most 69 cells per half).

## 4. Reuse-based cell allocation and empirical resampling (Study 5)

- Under fixed total cell budget $N$, arm reuse multiplicity $r_a$, and kurtosis-based variance weight $w_a = |J_a|^{-1}\sum_{j \in J_a}(\kappa_{aj} - 1)$, minimising first-order total interaction variance yields $n_a^* \propto \sqrt{r_a w_a}$.
- Reuse-based allocation ($n_a \propto \sqrt{r_a}$) attains variance ratio $1 + \mathrm{CV}_p^2(\sqrt{w})$ with $p_a = \sqrt{r_a}/\sum_b \sqrt{r_b}$ and first-order RMSE efficiency $1/\sqrt{1 + \mathrm{CV}_p^2(\sqrt{w})}$.
- Implemented in `scripts/analysis/effective_weights.py`, `scripts/analysis/run_allocation_hetero.py`, `scripts/analysis/run_allocation_two_stage.py` (20% pilot), `scripts/analysis/export_r0_allocations.py`, and `scripts/analysis/replay_r012.py` (regimes R0, R1, R2).
