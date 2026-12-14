"""Study 5 / 2C.2: Effective error-weight diagnostics on real datasets.

For the arm networks used in production replay (Norman gene-level and Replogle
construct-level), compute each arm's reuse count r_a and empirical Pearson
kurtosis kappa_a (averaged across programs), yielding:

    w_a = mean_p (kappa_ap - 1)
    p_a = sqrt(r_a) / sum_b sqrt(r_b)
    CV^2 = E_p[w] / E_p[sqrt(w)]^2 - 1
    L_Reuse / L_Oracle = 1 + CV^2

Reads empirical datasets only without rerunning allocation; writes outputs to
results/tables/_stage2/.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kurtosis

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import replay_core as rp  # noqa: E402

OUT = ROOT / "results/tables/_stage2"


def diagnose(tag):
    R, arm, names, combos, reuse, obs, cap = rp.load(tag)
    rows = []
    for a in reuse:
        X = R[arm == a]
        k = kurtosis(X, fisher=False, axis=0)          # one kurtosis value per program
        rows.append(dict(dataset=tag, arm=a, r=int(reuse[a]), n=int(len(X)),
                         kappa_mean=float(np.mean(k)),
                         kappa_iqr=float(np.subtract(*np.percentile(k, [75, 25]))),
                         w_bar=float(np.mean(k) - 1.0)))
    D = pd.DataFrame(rows)
    sq = np.sqrt(D.r.values.astype(float))
    p = sq / sq.sum()
    w = D.w_bar.values
    e_sqrt = float((p * np.sqrt(w)).sum())
    cv2 = float((p * w).sum() / e_sqrt ** 2 - 1.0)
    loss = cv2
    eff_var = 1.0 / (1.0 + cv2)
    eff_rmse = float(np.sqrt(eff_var))
    S = dict(dataset=tag, n_arms=len(D), n_pairs=len(combos),
             sum_r=int(D.r.sum()), r_min=int(D.r.min()), r_max=int(D.r.max()),
             kappa_median=float(D.kappa_mean.median()),
             kappa_min=float(D.kappa_mean.min()), kappa_max=float(D.kappa_mean.max()),
             w_median=float(np.median(w)), w_iqr=float(np.subtract(*np.percentile(w, [75, 25]))),
             cv2=cv2, theory_loss_pct=100 * loss,
             theory_efficiency_var=eff_var, theory_efficiency_rmse=eff_rmse)
    return D, S


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    arms, sums = [], []
    for tag in ("norman", "replogle"):
        D, S = diagnose(tag)
        arms.append(D)
        sums.append(S)
    pd.concat(arms).to_csv(OUT / "allocation_effective_weights.tsv", sep="\t", index=False)
    S = pd.DataFrame(sums)
    S.to_csv(OUT / "allocation_efficiency_theory.tsv", sep="\t", index=False)
    print(S.round(4).to_string(index=False))
    print("\nNote: CV^2 = 0 indicates identical effective error weights across all arms, where n ~ sqrt(r) is already Oracle;")
    print("      theory_efficiency_rmse is the theoretical RMSE efficiency relative to Oracle when ignoring weights (neglecting bias).")


if __name__ == "__main__":
    main()