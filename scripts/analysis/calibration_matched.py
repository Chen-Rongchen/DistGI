"""Stage 2B-matched: empirical-distribution null calibration experiment.

In each outer replicate, a random eligible pair-program is sampled uniformly
(without selecting by significance): the empirical shapes and actual sample
sizes of all four arms are preserved, while the AB arm is centered and rescaled
to match the multiplicative variance reference (under ddof=0). Independent
bootstrap draws matching the actual arm sizes are then generated from these
empirical populations and evaluated with the production constrained bootstrap
(calib_core, ddof=0).

Outputs: results/tables/_stage2/calibration_matched_{tag}.tsv
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402
import replay_core as rp  # noqa: E402

OUT = Path(os.environ.get("MATCH_OUT", "results/tables/_stage2"))
M = int(os.environ.get("MATCH_M", 400))
B = int(os.environ.get("MATCH_B", 1999))
SEED = int(os.environ.get("MATCH_SEED", 20261211))


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def logvar(x):
    return np.log(max(np.var(x, ddof=1), 1e-300))


def run(tag, m=M, b=B, seed=SEED):
    R, arm_lab, names, combos, reuse, obs, cap = rp.load(tag)
    P = R.shape[1]
    ok = [c for c in combos
          if min((arm_lab == c[k]).sum() for k in ("nt", "a", "b", "ab")) >= 20]
    rng = np.random.default_rng(seed)
    ps, used = [], []
    for _ in range(m):
        c = ok[int(rng.integers(len(ok)))]
        j = int(rng.integers(P))
        X = {k: R[arm_lab == c[k], j] for k in ("nt", "a", "b", "ab")}
        s = {k: X[k].std(ddof=0) for k in X}
        ref = s["a"] * s["b"] / max(s["nt"], 1e-12)
        X["ab"] = (X["ab"] - X["ab"].mean()) / max(s["ab"], 1e-12) * ref + X["ab"].mean()
        Y = {k: rng.choice(X[k], len(X[k]), replace=True) for k in X}
        # Keys of arms must be actual arm labels (combos index by arm name)
        name = {"nt": c["nt"], "a": c["a"], "b": c["b"], "ab": c["ab"]}
        arms = {name[k]: (len(Y[k]), Y[k].reshape(-1, 1), (Y[k] ** 2).reshape(-1, 1))
                for k in Y}
        Vobs = np.array([[logvar(Y["ab"]) - logvar(Y["a"]) - logvar(Y["b"])
                          + logvar(Y["nt"])]])
        scale = cc.null_scale(arms, [(c["ab"], c["a"], c["b"], "NT")], ddof=0)
        K = cc.exceed_counts(arms, [(c["ab"], c["a"], c["b"], "NT")],
                             Vobs, scale, rng, b, b, seed)
        ps.append((K[0, 0] + 1.0) / (b + 1.0))
        used.append((c["pair"] if "pair" in c else c["ab"], j,
                     int(len(X["nt"])), int(len(X["a"])), int(len(X["b"])), int(len(X["ab"]))))
    p = np.array(ps)
    rows = []
    for alpha in (0.05, 0.01):
        k = int((p <= alpha).sum())
        lo, hi = wilson(k, m)
        rows.append(dict(dataset=tag, M=m, B=b, alpha=alpha, n_false=k,
                         fpr=k / m, ci_lo=lo, ci_hi=hi, p_min=p.min(),
                         p_median=float(np.median(p))))
    return pd.DataFrame(rows), p, pd.DataFrame(
        used, columns=["pair_id", "program", "n_nt", "n_a", "n_b", "n_ab"])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    allp = []
    for tag in ("norman", "replogle"):
        S, p, used = run(tag)
        S.to_csv(OUT / f"calibration_matched_{tag}.tsv", sep="\t", index=False)
        pd.DataFrame(dict(dataset=tag, p=p)).to_csv(
            OUT / f"calibration_matched_p_{tag}.tsv", sep="\t", index=False)
        print(S.round(4).to_string(index=False))
        print(f"  Sampled configurations: {used.pair_id.nunique()} unique pairs, "
              f"n_nt range {used.n_nt.min()}-{used.n_nt.max()}", flush=True)
        allp.append(S)
    pd.concat(allp).to_csv(OUT / "calibration_matched_summary.tsv",
                           sep="\t", index=False)


if __name__ == "__main__":
    main()