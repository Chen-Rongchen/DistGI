"""2D: Empirical replay across three conditions (R0 / R1 / R2).

Common ground truth: I_emp0 = C log(var_pop, ddof=0) (empirical population of the full cell pool).
R0: Sampling without replacement, subject to arm capacity caps (= original replay design).
R1: Sampling with replacement, reusing the R0 per-arm allocation sizes.
R2: Sampling with replacement, reallocated after removing arm capacity caps.

Outputs: results/tables/_stage2/replay_r012_*.tsv
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import replay_core as rp        # noqa: E402
import run_replay_fixed as rf   # noqa: E402
import alloc_fix                # noqa: E402

OUT = Path(os.environ.get("R012_OUT", "results/tables/_stage2"))
REPS = int(os.environ.get("R012_REPS", 100))
SEED = 20261206
STRATS = ["original", "uniform", "frequency"]


def V_from(R, idx, combos, ddof):
    lv = {a: np.log(np.maximum(R[i].var(0, ddof=ddof), 1e-300))
          for a, i in idx.items()}
    V = np.empty((len(combos), R.shape[1]))
    for k, c in enumerate(combos):
        V[k] = (lv[c["ab"]] - lv[c["a"]] - lv[c["b"]] + lv[c["nt"]])
    return V


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag in ("norman", "replogle"):
        R, arm_lab, names, combos, reuse, obs, cap = rp.load(tag)
        arms = list(reuse.keys())
        budget = 60000 if tag == "norman" else 20000
        total = sum(cap.values())
        if budget > total:
            budget = int(total * 0.95)
        idx_full = {x: np.where(arm_lab == x)[0] for x in arms}
        Truth0 = V_from(R, idx_full, combos, ddof=0)     # common reference
        Vfull1 = V_from(R, idx_full, combos, ddof=1)     # historical reference
        # R0 allocation (capacity-capped)
        capv = np.array([int(cap[x]) for x in arms])
        alloc0 = {}
        for s in STRATS:
            base, w = rf.continuous_alloc(s, arms, reuse, obs, budget, cap, 10)
            n = alloc_fix.allocate_with_remainder(base, budget, capv, 10, w)
            alloc0[s] = {arms[i]: int(n[i]) for i in range(len(arms))}
        # R2 allocation (uncapped)
        big = {a: 10 ** 9 for a in arms}
        alloc2 = {}
        for s in STRATS:
            base, w = rf.continuous_alloc(s, arms, reuse, obs, budget, big, 10)
            n = alloc_fix.allocate_with_remainder(base, budget,
                                                  np.full(len(arms), 10 ** 9), 10, w)
            alloc2[s] = {arms[i]: int(n[i]) for i in range(len(arms))}
        print(f"[{tag}] arms={len(arms)}, combos={len(combos)}, budget={budget}", flush=True)

        for rep in range(REPS):
            rng = np.random.default_rng(SEED + rep * 65537)
            perm = {x: rng.permutation(idx_full[x]) for x in arms}
            # R1/R2 share per-arm with-replacement parent sequences (nested prefixes across strategies)
            M = {x: max([alloc0[s][x] for s in STRATS]
                        + [alloc2[s][x] for s in STRATS]) for x in arms}
            boot = {x: rng.choice(idx_full[x], M[x], replace=True) for x in arms}
            for s in STRATS:
                n = alloc0[s]
                i0 = {x: perm[x][:n[x]] for x in arms}
                V0 = V_from(R, i0, combos, ddof=1)
                i1 = {x: boot[x][:n[x]] for x in arms}
                V1 = V_from(R, i1, combos, ddof=1)
                n2 = alloc2[s]
                i2 = {x: boot[x][:n2[x]] for x in arms}
                V2 = V_from(R, i2, combos, ddof=1)
                for cond, Vh in (("R0", V0), ("R1", V1), ("R2", V2)):
                    e0 = Vh - Truth0
                    rows.append(dict(dataset=tag, condition=cond, strategy=s,
                                     rep=rep, budget=budget,
                                     rmse=float(np.sqrt((e0 ** 2).mean())),
                                     bias=float(e0.mean()),
                                     worst10=float(np.sort(np.abs(e0).ravel())
                                                   [-max(1, e0.size // 10):].mean())))
                e_h = V0 - Vfull1
                rows.append(dict(dataset=tag, condition="R0_vs_Vfull",
                                 strategy=s, rep=rep, budget=budget,
                                 rmse=float(np.sqrt((e_h ** 2).mean())),
                                 bias=float(e_h.mean()),
                                 worst10=float(np.sort(np.abs(e_h).ravel())
                                               [-max(1, e_h.size // 10):].mean())))
            if (rep + 1) % 20 == 0:
                print(f"  {tag} rep {rep + 1}/{REPS}", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(OUT / "replay_r012_raw.tsv", sep="\t", index=False)
    S = D.groupby(["dataset", "condition", "strategy"]).agg(
        rmse_mean=("rmse", "mean"), rmse_med=("rmse", "median"),
        rmse_sd=("rmse", "std"), bias=("bias", "mean"), n=("rmse", "size")
    ).reset_index()
    S.to_csv(OUT / "replay_r012_summary.tsv", sep="\t", index=False)
    piv = S.pivot_table(index=["dataset", "condition"], columns="strategy",
                        values="rmse_mean")
    rel = piv.div(piv["original"], axis=0).add_prefix("rel_")
    print(piv.join(rel).round(4).to_string())


if __name__ == "__main__":
    main()