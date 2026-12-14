"""P2 empirical replay (fixed): exact integer budget matching.

Sole modification: use alloc_fix.fill_remainder to allocate rounding residuals
so that sum(n_a) == N holds exactly. Data loading and V computation come from
replay_core (no dependency on the archived run_replay.py).

All other design elements remain unchanged:
* Subsampling real cells without replacement across 100 paired replicates
* Reference V_full computed on the full empirical parent pool
* Shared cell indices across 50 programs within each arm; shared arms reused across combinations
* Strategies: Original / Uniform / Frequency-aware
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import replay_core as rp
import alloc_fix


def continuous_alloc(strategy, arms, reuse, obs, budget, cap, n_min=10):
    """Return continuous (unrounded) allocation vector and per-arm weights c_a."""
    r = np.maximum(np.array([reuse[a] for a in arms], float), 1.0)
    capv = np.array([int(cap[a]) for a in arms], float)

    if strategy == "frequency":
        lo, hi = 0.0, 1e6
        for _ in range(200):
            lam = (lo + hi) / 2
            if np.clip(lam * np.sqrt(r), n_min, capv).sum() < budget:
                lo = lam
            else:
                hi = lam
        base = np.clip(((lo + hi) / 2) * np.sqrt(r), n_min, capv)
        weights = r * 2.0          # Under uniform kappa, c_a = r_a * (kappa - 1)
    elif strategy == "uniform":
        lo, hi = 0.0, 1e6
        for _ in range(200):
            lam = (lo + hi) / 2
            if np.clip(lam * np.ones_like(r), n_min, capv).sum() < budget:
                lo = lam
            else:
                hi = lam
        base = np.clip(((lo + hi) / 2) * np.ones_like(r), n_min, capv)
        weights = r * 2.0
    elif strategy == "original":
        w = np.array([max(obs.get(a, 1), 1) for a in arms], float)
        base = np.clip(budget * w / w.sum(), n_min, capv)
        weights = r * 2.0
    else:
        raise ValueError(strategy)
    return base, weights


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["replogle", "norman"])
    ap.add_argument("--replogle-budget", type=int, default=20000)
    ap.add_argument("--norman-budget", type=int, default=60000)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261206)
    a = ap.parse_args()

    RES = Path("results/tables")
    CKPT = Path("results/checkpoints")
    STRATS = ["original", "uniform", "frequency"]
    rows, alloc_rows = [], []

    for tag in a.datasets:
        R, arm_lab, names, combos, reuse, obs, cap = rp.load(tag)
        arms = list(reuse.keys())
        budget = a.replogle_budget if tag == "replogle" else a.norman_budget
        total_cap = sum(cap.values())
        if budget > total_cap:
            budget = int(total_cap * 0.95)
        print(f"\n=== {tag}: {len(combos)} combinations, {len(arms)} arms, "
              f"{R.shape[1]} programs, budget {budget}/{total_cap} ===", flush=True)

        idx_full = {x: np.where(arm_lab == x)[0] for x in arms}
        V_full = rp.compute_V(R, idx_full, combos)

        allocs = {}
        for s in STRATS:
            capv = np.array([int(cap[x]) for x in arms])
            base, w = continuous_alloc(s, arms, reuse, obs, budget, cap, 10)
            n = alloc_fix.allocate_with_remainder(base, budget, capv, 10, w)
            allocs[s] = {arms[i]: int(n[i]) for i in range(len(arms))}
            nv = np.array([allocs[s][x] for x in arms])
            touched = int((nv >= capv).sum())
            exact = "exact" if nv.sum() == budget else f"off by {nv.sum()-budget:+d}"
            print(f"  {s:10s} total={nv.sum():6d} ({exact}) "
                  f"capped={touched:3d}/{len(arms)} range=[{nv.min()},{nv.max()}]",
                  flush=True)
            alloc_rows.append(dict(dataset=tag, budget=budget, strategy=s,
                                   total=int(nv.sum()), exact=bool(nv.sum() == budget),
                                   n_touched=touched, n_min=int(nv.min()),
                                   n_max=int(nv.max()),
                                   n_median=float(np.median(nv))))

        for rep in range(a.reps):
            rng = np.random.default_rng(a.seed + rep * 65537)
            perm = {x: rng.permutation(np.where(arm_lab == x)[0]) for x in arms}
            for s in STRATS:
                idx = {x: perm[x][:allocs[s][x]] for x in arms}
                Vh = rp.compute_V(R, idx, combos)
                err = Vh - V_full
                ae = np.abs(err).ravel()
                k = max(1, ae.size // 10)
                rows.append(dict(dataset=tag, budget=budget, strategy=s, rep=rep,
                                 rmse=float(np.sqrt((err ** 2).mean())),
                                 worst10=float(np.sort(ae)[-k:].mean()),
                                 bias=float(err.mean())))
            if rep % 25 == 0:
                print(f"    rep {rep}/{a.reps}", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(RES / "replay_fixed_raw.tsv.gz", sep="\t", index=False)
    pd.DataFrame(alloc_rows).to_csv(RES / "replay_fixed_allocations.tsv",
                                    sep="\t", index=False)

    S = D.groupby(["dataset", "budget", "strategy"]).agg(
        rmse_med=("rmse", "median"), rmse_mean=("rmse", "mean"),
        worst10=("worst10", "median")).reset_index()
    S.to_csv(RES / "replay_fixed_summary.tsv", sep="\t", index=False)

    for (tag, b), sub in S.groupby(["dataset", "budget"]):
        base = sub[sub.strategy == "original"].rmse_mean.iloc[0]
        sub = sub.copy()
        sub["vs_orig_pct"] = (sub.rmse_mean / base - 1) * 100
        print(f"\n=== {tag} budget {b} (original RMSE={base:.4f}) ===")
        print(sub[["strategy", "rmse_mean", "worst10", "vs_orig_pct"]]
              .round(4).to_string(index=False))
        piv = D[(D.dataset == tag) & (D.budget == b)].pivot_table(
            index="rep", columns="strategy", values="rmse")
        for s in ("frequency", "uniform"):
            d = piv[s] - piv["original"]
            print(f"  Paired {s}-original: median {d.median():+.4f} "
                  f"[{d.quantile(.025):+.4f},{d.quantile(.975):+.4f}] "
                  f"win rate {(d < 0).mean():.2f}")

    (CKPT / "replay_fixed.json").write_text(json.dumps(vars(a), indent=2))


if __name__ == "__main__":
    main()