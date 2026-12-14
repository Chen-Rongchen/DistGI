"""2D prerequisite: Export per-arm allocations for R0 (deterministic reconstruction, no replay rerun).

Allocations are deterministically determined by continuous_alloc and
alloc_fix.allocate_with_remainder (no randomness); permutations are generated
via seed + rep*65537 in run_replay_fixed.py. This script reconstructs and exports
only the per-arm allocation table so R1/R2 can reuse the exact R0 sample sizes.

Output: results/tables/_stage2/replay_r0_allocations_per_arm.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import replay_core as rp            # noqa: E402
import run_replay_fixed as rf       # noqa: E402
import alloc_fix                     # noqa: E402

OUT = ROOT / "results/tables/_stage2"
STRATS = ["original", "uniform", "frequency"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag in ("replogle", "norman"):
        R, arm_lab, names, combos, reuse, obs, cap = rp.load(tag)
        arms = list(reuse.keys())
        budget = 20000 if tag == "replogle" else 60000
        total_cap = sum(cap.values())
        if budget > total_cap:
            budget = int(total_cap * 0.95)
        for s in STRATS:
            capv = np.array([int(cap[x]) for x in arms])
            base, w = rf.continuous_alloc(s, arms, reuse, obs, budget, cap, 10)
            n = alloc_fix.allocate_with_remainder(base, budget, capv, 10, w)
            for i, a in enumerate(arms):
                rows.append(dict(dataset=tag, strategy=s, arm_id=a,
                                 allocated_n=int(n[i]), capacity=int(cap[a]),
                                 reuse=int(reuse[a])))
        print(f"  {tag}: {len(arms)} arms x {len(STRATS)} strategies", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "replay_r0_allocations_per_arm.tsv", sep="\t", index=False)
    chk = D.groupby(["dataset", "strategy"]).allocated_n.sum().reset_index()
    print(chk.to_string(index=False))
    print(f"\nWrote {OUT/'replay_r0_allocations_per_arm.tsv'} ({len(D)} rows)")


if __name__ == "__main__":
    main()