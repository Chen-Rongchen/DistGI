"""Stage 2B: low-budget calibration study for the production constrained bootstrap.

Calls the production core directly (calib_core, ddof=0 null constraint) rather
than a separate surrogate implementation. Each outer replicate simulates an
independent dataset (zero true variance interaction, nonzero single-perturbation
effects), computes p-values with B=999/1999 inner resamples, and summarizes
empirical FPR and Wilson confidence intervals.

Design: balanced and unbalanced arm sizes x Gaussian / t6 / lognormal.
Outputs: results/tables/_stage2/calibration_study.tsv and per-replicate p-values.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402

OUT = Path(os.environ.get("CAL_OUT", "results/tables/_stage2"))
M = int(os.environ.get("CAL_M", 400))
B = int(os.environ.get("CAL_B", 1999))
SEED = int(os.environ.get("CAL_SEED", 20261211))

CONFIGS = [
    ("balanced", dict(NT=200, A=200, B=200, AB=200)),
    ("unbalanced", dict(NT=424, A=93, B=83, AB=182)),   # Wessels four-arm medians
]
DISTS = ["gaussian", "t6", "lognorm"]
SIGMA = dict(NT=1.0, A=1.3, B=0.8)
MEAN = dict(NT=0.0, A=0.3, B=-0.2)
SIGMA["AB"] = np.sqrt(SIGMA["A"] ** 2 * SIGMA["B"] ** 2 / SIGMA["NT"] ** 2)
MEAN["AB"] = MEAN["A"] + MEAN["B"] + 0.1


def draw(dist, n, rng):
    if dist == "gaussian":
        return rng.standard_normal(n)
    if dist == "t6":
        return rng.standard_t(6.0, n) / np.sqrt(6.0 / 4.0)
    if dist == "lognorm":
        s = 0.8
        z = rng.lognormal(0.0, s, n)
        m = np.exp(s * s / 2)
        v = (np.exp(s * s) - 1) * np.exp(s * s)
        return (z - m) / np.sqrt(v)
    raise ValueError(dist)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def run_config(name, sizes, dist, m=M, b=B, seed=SEED):
    rng = np.random.default_rng(seed)
    arms, combos = {}, [("AB", "A", "B", "NT")]
    ps = []
    for _ in range(m):
        for a in ("NT", "A", "B", "AB"):
            x = MEAN[a] + SIGMA[a] * draw(dist, sizes[a], rng)
            arms[a] = (len(x), x.reshape(-1, 1), (x ** 2).reshape(-1, 1))
        # Compute observed V directly (1 program)
        lv = {a: np.log(max(np.var(arms[a][1], ddof=1), 1e-300)) for a in arms}
        Vobs = np.array([[lv["AB"] - lv["A"] - lv["B"] + lv["NT"]]])
        scale = cc.null_scale(arms, combos, ddof=0)
        K = cc.exceed_counts(arms, combos, Vobs, scale, rng, b, b, seed)
        ps.append((K[0, 0] + 1.0) / (b + 1.0))
    p = np.array(ps)
    out = []
    for alpha in (0.05, 0.01):
        k = int((p <= alpha).sum())
        lo, hi = wilson(k, m)
        out.append(dict(config=name, dist=dist, M=m, B=b, alpha=alpha,
                        n_false=k, fpr=k / m, ci_lo=lo, ci_hi=hi,
                        p_min=p.min(), p_median=float(np.median(p))))
    return out, p


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows, allp = [], []
    for name, sizes in CONFIGS:
        for dist in DISTS:
            r, p = run_config(name, sizes, dist)
            rows.extend(r)
            allp.append(pd.DataFrame(dict(config=name, dist=dist, p=p)))
            print(f"  {name:10s} {dist:8s} done", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "calibration_study.tsv", sep="\t", index=False)
    pd.concat(allp).to_csv(OUT / "calibration_study_pvalues.tsv",
                           sep="\t", index=False)
    print("\n" + S.round(4).to_string(index=False))


if __name__ == "__main__":
    main()