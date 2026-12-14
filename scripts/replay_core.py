"""Shared core for P2 replay experiments: data loading and V computation.

Extracted from run_replay.py for shared use by run_replay_fixed.py and code_review.py.
The archived run_replay.py retains the legacy implementation and is not a production dependency.

Design notes
------------
* load(tag) returns (R, arm_label, program_names, combos, reuse, obs, cap).
* In compute_V(R, idx_map, combos), all programs within an arm share the same sampled
  cell indices, preserving empirical inter-program correlations; shared-arm estimates
  are reused across combinations.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

RES = Path("results/tables")


def load(tag):
    """Load empirical dataset and construct the four-arm combination list."""
    A = ad.read_h5ad(Path("data/processed") / f"{tag}_four_arm.h5ad")
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    names = [str(x) for x in A.uns["program_names"]]

    if tag == "replogle":
        arm = A.obs.arm_id.astype(str).values
        gm = pd.read_csv(RES / "replogle_gene_pair_mapping.tsv", sep="\t")
        ok = gm[gm.exact_match_ok].sort_values(
            ["gene_pair", "min_arm", "construct"], ascending=[True, False, True])
        rep = ok.drop_duplicates("gene_pair", keep="first")
        combos, obs = [], {}
        for r in rep.itertuples():
            la, lb = "A:" + r.sgrna_A, "B:" + r.sgrna_B
            lab = "D:" + r.sgrna_A + "|" + r.sgrna_B
            combos.append(dict(pair=r.gene_pair, a=la, b=lb, ab=lab, nt="NT"))
            obs.setdefault(la, int(r.n10))
            obs.setdefault(lb, int(r.n01))
            obs.setdefault(lab, int(r.n11))
        obs["NT"] = int((arm == "NT").sum())
    else:
        t = A.obs.targets.astype(str).values
        arm = t
        pairs = sorted({tuple(s.split("+")) for s in np.unique(t) if "+" in s})
        combos, obs = [], {}
        for a, b in pairs:
            ab = f"{min(a, b)}+{max(a, b)}"
            counts = {"NT": int((t == "NT").sum()), a: int((t == a).sum()),
                      b: int((t == b).sum()), ab: int((t == ab).sum())}
            if min(counts.values()) < 20:
                continue
            combos.append(dict(pair=ab, a=a, b=b, ab=ab, nt="NT"))
            for k, v in counts.items():
                obs.setdefault(k, v)

    reuse = {}
    for c in combos:
        for role in ("nt", "a", "b", "ab"):
            reuse[c[role]] = reuse.get(c[role], 0) + 1
    cap = {a: int((arm == a).sum()) for a in reuse}
    return R, arm, names, combos, reuse, obs, cap


def compute_V(R, idx_map, combos):
    """Compute four-arm dispersion interaction V across all programs given per-arm cell indices."""
    lv = {a: np.log(np.maximum(R[idx].var(0, ddof=1), 1e-300))
          for a, idx in idx_map.items()}
    V = np.empty((len(combos), R.shape[1]))
    for j, c in enumerate(combos):
        V[j] = lv[c["ab"]] - lv[c["a"]] - lv[c["b"]] + lv[c["nt"]]
    return V