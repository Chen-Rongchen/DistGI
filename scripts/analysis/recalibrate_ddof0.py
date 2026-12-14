"""Formal three-dataset recalibration: exact empirical-population null constraint (ddof=0), B=199,999.

All outputs are written to results/tables/_stage2/ without overwriting frozen tables.

Usage:
    B=199999 python scripts/analysis/recalibrate_ddof0.py           # all datasets
    B=199999 DATASETS=wessels python scripts/analysis/recalibrate_ddof0.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402

B = int(os.environ.get("B", 199999))
CHUNK = int(os.environ.get("CHUNK", 2000))
SEED = int(os.environ.get("SEED", 20261211))
OUT = Path(os.environ.get("RECAL_OUT", "results/tables/_stage2"))
TAGS = os.environ.get("DATASETS", "wessels,norman,replogle").split(",")

OLD = {
    "wessels": ROOT / "results/tables/dispersion_calibrated_wessels.tsv",
    "norman": ROOT / "results/tables/dispersion_calibrated_norman.tsv",
    "replogle": ROOT / "results/tables/replogle_calibrated_B199999.tsv",
}


def load(tag):
    if tag == "replogle":
        import run_replogle_formal as rf
        R, arm, arms, combos = rf.build_arms()
        V, M, _ = rf.observed_stats(R, arm, combos)
        pair = [c[0] for c in combos]
    else:
        A, arms, combos = cc.load_dataset(tag, min_arm=20)
        V, M = cc.stat_matrix(A, combos)
        pair = [c[0] for c, *_ in combos]
    return arms, combos, V, M, pair


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag in TAGS:
        arms, combos, V, M, pair = load(tag)
        scale = cc.null_scale(arms, combos, ddof=0)
        rng = np.random.default_rng(SEED)
        print(f"[{tag}] {len(combos)} combinations x {V.shape[1]} programs, B={B}", flush=True)
        K = cc.exceed_counts(arms, combos, V, scale, rng, B, CHUNK, SEED)
        p = (K + 1.0) / (B + 1.0)
        flat = p.ravel()
        bh = multipletests(flat, alpha=0.05, method="fdr_bh")[1].reshape(p.shape)
        by = multipletests(flat, alpha=0.05, method="fdr_by")[1].reshape(p.shape)
        n_prog = V.shape[1]
        D = pd.DataFrame(dict(
            dataset=tag,
            pair_id=[x for x in pair for _ in range(n_prog)],
            program=np.tile(np.arange(n_prog), len(combos)),
            V_raw=V.ravel(), M=M.ravel(), B=B, K=K.ravel(),
            p=p.ravel(), q_BH=bh.ravel(), q_BY=by.ravel()))
        D.to_csv(OUT / f"recal_{tag}_B{B}_ddof0.tsv", sep="\t", index=False)
        old = pd.read_csv(OLD[tag], sep="\t")
        print(f"  New BH={int((D.q_BH<=.05).sum())} BY={int((D.q_BY<=.05).sum())} | "
              f"Old BH={int((old.q_BH<=.05).sum())} BY={int((old.q_BY<=.05).sum())}",
              flush=True)
        # Per-test comparison against legacy table (row-aligned: same combos x programs order)
        if len(old) == len(D):
            dp = D.p.values - old.p.values
            rows.append(dict(dataset=tag,
                             n_tests=len(D),
                             median_abs_dp=float(np.median(np.abs(dp))),
                             max_abs_dp=float(np.abs(dp).max()),
                             n_cross_05=int(((old.p > .05) != (D.p > .05)).sum()),
                             bh_old=int((old.q_BH <= .05).sum()),
                             bh_new=int((D.q_BH <= .05).sum()),
                             by_old=int((old.q_BY <= .05).sum()),
                             by_new=int((D.q_BY <= .05).sum()),
                             bh_set_change=int((((old.q_BH <= .05)
                                                 .astype(int) - (D.q_BH <= .05)
                                                 .astype(int)).abs()).sum()),
                             by_set_change=int((((old.q_BY <= .05)
                                                 .astype(int) - (D.q_BY <= .05)
                                                 .astype(int)).abs()).sum())))
        else:
            print("  Row count mismatch; skipping per-test comparison", flush=True)
    if rows:
        S = pd.DataFrame(rows)
        S.to_csv(OUT / "recal_comparison_summary.tsv", sep="\t", index=False)
        print("\n", S.round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()