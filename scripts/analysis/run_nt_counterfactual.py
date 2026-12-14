"""2x2 factorial counterfactual of NT vs. non-NT arm precision (Norman, cap=138).

All four conditions share the same arm-level random permutations within each
replicate, yielding paired per-replicate contrasts:

    full          NT original   other arms original
    nt_capped     NT 138        other arms original
    other_capped  NT original   other arms 138
    all_capped    NT 138        other arms 138  (= matched in matched_downsampling_v2)

Primary metric: buffering-like directional fraction F (coupled / decoupled x narrow / wide).
2x2 interaction: F_all - F_nt - F_other + F_full (computed per replicate and summarized).

Outputs are written to results/tables/_stage2/ without overwriting frozen tables.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_matched_downsampling_v2 as M  # noqa: E402

CAP = 138
REPS = int(os.environ.get("NT_REPS", 100))
OUTDIR = Path(os.environ.get("NT_OUTDIR", "results/tables/_stage2"))

CONDITIONS = {
    "full": (None, None),
    "nt_capped": (CAP, None),
    "other_capped": (None, CAP),
    "all_capped": (CAP, CAP),
}


def evaluate(R, perms, pairs, cap_nt, cap_arm):
    lA, lB, halves = {}, {}, {}
    for key, perm in perms.items():
        cap = cap_nt if key == "NT" else cap_arm
        n = len(perm)
        hf = n // 2                      # half-arm length under full
        m = n if cap is None else min(cap, n)
        h = m // 2
        # Half-arm definitions identical to run_matched_downsampling_v2:
        # hA = perm[:h], hB = perm[hf:hf+h] (prefix of the second full half)
        lA[key] = M.logvar(R[perm[:h]])
        lB[key] = M.logvar(R[perm[hf:hf + h]])
        halves[key] = m
    la, lb, vc, vd = [], [], [], []
    for a, b in pairs:
        kt, ka, kb = "NT", f"S:{a}", f"S:{b}"
        kab = f"AB:{M.ab_name(a, b)}"
        la.append(lA[ka] - lA[kt])
        lb.append(lA[kb] - lA[kt])
        vc.append(lA[kab] - lA[ka] - lA[kb] + lA[kt])
        vd.append(lB[kab] - lB[ka] - lB[kb] + lB[kt])
    LA, LB = np.stack(la), np.stack(lb)
    out = {}
    for kind, V in (("coupled", np.stack(vc)), ("decoupled", np.stack(vd))):
        g = M.group_stats(LA, LB, V)
        g.update(kind=kind)
        out[kind] = g
    sizes = np.array([halves[k] for k in perms])
    out["n"] = dict(cells_med=float(np.median(sizes)), n_pairs=len(pairs))
    return out


def q(v, p):
    v = sorted(v)
    k = (len(v) - 1) * p
    i = int(k)
    j = min(i + 1, len(v) - 1)
    return v[i] + (v[j] - v[i]) * (k - i)


def main():
    cap_ref = M.cap_from_wessels()
    assert cap_ref == CAP, cap_ref
    R, t, pairs = M.load("norman")
    idx_all = M.build_index(t, pairs)
    pairs = [(a, b) for a, b in pairs
             if min(len(idx_all[k]) for k in
                    ("NT", f"S:{a}", f"S:{b}", f"AB:{M.ab_name(a, b)}")) >= M.MIN_ARM]
    keys = M.arm_keys(pairs)
    idx = {k: idx_all[k] for k in keys}
    print(f"Norman: {len(pairs)} pairs, {len(keys)} arms, cap={CAP}, reps={REPS}")

    rng = np.random.default_rng(20261211)
    rows = []
    for rep in range(REPS):
        perms = {k: rng.permutation(idx[k]) for k in keys}
        for cond, (cn, ca) in CONDITIONS.items():
            st = evaluate(R, perms, pairs, cn, ca)
            for kind in ("coupled", "decoupled"):
                rec = dict(dataset="norman", rep=rep, condition=cond,
                           **st[kind], **st["n"])
                rows.append(rec)
        if (rep + 1) % 25 == 0:
            print(f"  rep {rep + 1}/{REPS}", flush=True)

    D = pd.DataFrame(rows)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    D.to_csv(OUTDIR / "nt_counterfactual_repeats.tsv", sep="\t", index=False)

    # Summary
    summ = []
    for cond in CONDITIONS:
        for kind in ("coupled", "decoupled"):
            s = D[(D.condition == cond) & (D.kind == kind)]
            for stat in ("narrow_frac", "wide_frac", "mixed_frac"):
                v = s[stat].dropna().values
                summ.append(dict(condition=cond, kind=kind, stat=stat,
                                 median=float(np.median(v)), mean=float(v.mean()),
                                 lo=float(q(v, .025)), hi=float(q(v, .975)),
                                 n_rep=len(v), cells_med=float(s.cells_med.iloc[0])))
    S = pd.DataFrame(summ)
    S.to_csv(OUTDIR / "nt_counterfactual_summary.tsv", sep="\t", index=False)

    # 2x2 factorial contrasts (per replicate)
    piv = D.pivot_table(index="rep", columns="condition",
                        values=["narrow_frac", "wide_frac", "mixed_frac"],
                        aggfunc="first")
    fac = []
    for kind in ("coupled", "decoupled"):
        sub = D[D.kind == kind].pivot_table(index="rep", columns="condition",
                                           values=["narrow_frac", "wide_frac",
                                                   "mixed_frac"], aggfunc="first")
        for stat in ("narrow_frac", "wide_frac", "mixed_frac"):
            f = sub[stat]
            inter = f["all_capped"] - f["nt_capped"] - f["other_capped"] + f["full"]
            nn = f["nt_capped"] - f["full"]
            oo = f["other_capped"] - f["full"]
            tt = f["all_capped"] - f["full"]
            for name, v in (("NT_only", nn), ("other_only", oo),
                            ("both", tt), ("interaction", inter)):
                v = v.dropna().values
                fac.append(dict(kind=kind, stat=stat, term=name,
                                median=float(np.median(v)),
                                lo=float(q(v, .025)), hi=float(q(v, .975)),
                                frac_pos=float((v > 0).mean()), n_rep=len(v)))
    F = pd.DataFrame(fac)
    F.to_csv(OUTDIR / "nt_counterfactual_factorial.tsv", sep="\t", index=False)

    print("\n=== Median fractions across the four conditions ===")
    print(S.pivot_table(index=["kind", "stat"], columns="condition",
                        values="median").round(3).to_string())
    print("\n=== 2x2 factorial contrasts (proportions, not percentage points) ===")
    print(F.pivot_table(index=["kind", "stat"], columns="term",
                        values="median").round(4).to_string())
    print("\n=== Interaction term intervals ===")
    print(F[F.term == "interaction"][["kind", "stat", "median", "lo", "hi",
                                      "frac_pos"]].round(4).to_string(index=False))
    print(f"\nWrote {OUTDIR}/nt_counterfactual_*.tsv")


if __name__ == "__main__":
    main()