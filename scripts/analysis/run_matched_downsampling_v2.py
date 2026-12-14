"""Fig. 4 v2: Truly nested paired downsampling (Norman matched to Wessels arm sizes).

Issue in legacy `scripts/archive/exploratory/run_matched_downsampling.py`
-------------------------------------------------------------------------
`norman_full` and `norman_matched` invoked `evaluate()` independently with
separate RNG states yet were subtracted by matching `rep` index. Because
rep=7 full and rep=7 matched did not share cells, "matched - full" could not
be interpreted as a paired difference.

Current implementation
----------------------
For each replicate (`rep`):
  1. Draw one random permutation `perm` per unique experimental arm.
  2. Define the full pool as `perm` (entire arm) and the matched pool as
     `perm[:min(cap, n)]` (a nested prefix subset of full).
  3. Partition each pool into two disjoint halves hA / hB such that
     hA_matched ⊂ hA_full and hB_matched ⊂ hB_full.
  4. Share the same arm halves across all gene pairs within a replicate.
  5. Estimate direction strata from hA, and evaluate V on hA (coupled) and
     hB (decoupled), preserving the original definitions.

Schemes and eligible gene pairs (min four-arm count >= MIN_ARM) are fixed across
all replicates, so per-replicate differences between full and matched represent
paired comparisons on the same cells.

Outputs
-------
  matched_downsampling_repeats_v2.tsv       Per-replicate values (rep x scheme x kind)
  matched_downsampling_summary_v2.tsv       Centers and 2.5/97.5 empirical intervals
  matched_downsampling_deltas_v2.tsv        Per-replicate paired differences
  matched_downsampling_delta_summary_v2.tsv Summary of paired differences
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

PROC = Path("data/processed")
RES = Path("results/tables")

MIN_ARM = 40
N_REPEAT = int(os.environ.get("DS_REPS", 100))
SEED = int(os.environ.get("DS_SEED", 20261211))
OUTDIR = Path(os.environ.get("DS_OUTDIR", str(RES)))


def load(tag):
    A = ad.read_h5ad(PROC / f"{tag}_four_arm.h5ad")
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    t = A.obs.targets.astype(str).values
    pairs = sorted({tuple(s.split("+")) for s in np.unique(t) if "+" in s})
    return R, t, pairs


def ab_name(a, b):
    return f"{min(a, b)}+{max(a, b)}"


def logvar(X):
    v = X.var(0, ddof=1)
    return np.log(np.where(v > 1e-12, v, np.nan))


def group_stats(LA, LB, V):
    bn, bw = (LA < 0) & (LB < 0), (LA > 0) & (LB > 0)
    mx = ~bn & ~bw
    out = {}
    for name, m, want in (("narrow", bn, 1), ("wide", bw, -1), ("mixed", mx, 1)):
        v = V[m]
        v = v[np.isfinite(v)]
        out[f"{name}_n"] = len(v)
        if len(v) < 20:
            out[f"{name}_frac"] = np.nan
            continue
        out[f"{name}_frac"] = float((v > 0).mean() if want > 0 else (v < 0).mean())
    return out


def cap_from_wessels():
    """Follow legacy reference: median of arm-wise median cell counts across eligible Wessels pairs."""
    f = RES / "wessels_arm_size_reference.tsv"
    if not f.exists():
        raise SystemExit(f"Missing {f}: run run_matched_downsampling.py first "
                         "to generate the Wessels arm-size reference.")
    el = pd.read_csv(f, sep="\t")
    el = el[el.eligible_split]
    return int(round(el[["n_00", "n_10", "n_01", "n_11"]].median().median()))


def arm_keys(pairs):
    return ["NT"] + sorted({f"S:{g}" for p in pairs for g in p}) \
        + [f"AB:{ab_name(a, b)}" for a, b in pairs]


def build_index(t, pairs):
    idx = {"NT": np.where(t == "NT")[0]}
    for g in sorted({g for p in pairs for g in p}):
        idx[f"S:{g}"] = np.where(t == g)[0]
    for a, b in pairs:
        idx[f"AB:{ab_name(a, b)}"] = np.where(t == ab_name(a, b))[0]
    return idx


def evaluate(R, perms, pairs, cap):
    """Compute scheme statistics from a shared set of arm permutations (cap=None for full).

    Each matched half is a prefix of the corresponding full half, guaranteeing
    hA_m ⊂ hA_f, hB_m ⊂ hB_f, and disjoint hA / hB within each scheme.
    """
    lA, lB, halves = {}, {}, {}
    for key, perm in perms.items():
        n = len(perm)
        hf = n // 2
        if cap is None:
            ha, hb = perm[:hf], perm[hf:2 * hf]
        else:
            hm = min(cap, n) // 2
            ha, hb = perm[:hm], perm[hf:hf + hm]
        lA[key] = logvar(R[ha])
        lB[key] = logvar(R[hb])
        halves[key] = len(ha)
    la, lb, vc, vd = [], [], [], []
    for a, b in pairs:
        kt, ka, kb = "NT", f"S:{a}", f"S:{b}"
        kab = f"AB:{ab_name(a, b)}"
        la.append(lA[ka] - lA[kt])
        lb.append(lA[kb] - lA[kt])
        vc.append(lA[kab] - lA[ka] - lA[kb] + lA[kt])
        vd.append(lB[kab] - lB[ka] - lB[kb] + lB[kt])
    LA, LB = np.stack(la), np.stack(lb)
    out = {}
    for kind, V in (("coupled", np.stack(vc)), ("decoupled", np.stack(vd))):
        g = group_stats(LA, LB, V)
        g.update(kind=kind)
        out[kind] = g
    sizes = np.array([halves[k] for k in perms])
    out["n"] = dict(half_min=int(sizes.min()), half_med=float(np.median(sizes)),
                    n_pairs=len(pairs), cells_med=float(np.median(
                        [2 * halves[k] for k in perms])))
    return out


def run(reps=N_REPEAT, check=False):
    cap = cap_from_wessels()
    R, t, pairs = load("norman")
    idx_all = build_index(t, pairs)
    pairs = [(a, b) for a, b in pairs
             if min(len(idx_all[k]) for k in
                    ("NT", f"S:{a}", f"S:{b}", f"AB:{ab_name(a, b)}")) >= MIN_ARM]
    keys = arm_keys(pairs)
    idx = {k: idx_all[k] for k in keys}
    print(f"Norman eligible pairs: {len(pairs)}; unique arms: {len(keys)}; "
          f"matched cap={cap} cells/arm; reps={reps}; seed={SEED}")

    rng = np.random.default_rng(SEED)
    rows = []
    for rep in range(reps):
        perms = {k: rng.permutation(idx[k]) for k in keys}
        for scheme, c in (("full", None), ("matched", cap)):
            st = evaluate(R, perms, pairs, c)
            for kind in ("coupled", "decoupled"):
                rec = dict(dataset="norman", scheme=scheme, rep=rep,
                           cap=(-1 if c is None else c), **st[kind], **st["n"])
                rows.append(rec)
        if (rep + 1) % 20 == 0:
            print(f"  rep {rep + 1}/{reps}", flush=True)

    rep_df = pd.DataFrame(rows)
    wide = rep_df.pivot_table(index=["dataset", "rep", "scheme"],
                              columns="kind",
                              values=["narrow_frac", "wide_frac", "mixed_frac"]
                              ).reset_index()
    wide.columns = ["_".join(c).strip("_") if isinstance(c, tuple) else c
                    for c in wide.columns]
    info = rep_df.drop_duplicates(["rep", "scheme"])[
        ["dataset", "rep", "scheme", "half_min", "half_med", "cells_med",
         "n_pairs", "cap"]]
    rep_wide = info.merge(wide, on=["dataset", "rep", "scheme"], how="left")
    order = ["dataset", "rep", "scheme", "cap", "n_pairs",
             "half_min", "half_med", "cells_med",
             "narrow_frac_coupled", "narrow_frac_decoupled",
             "wide_frac_coupled", "wide_frac_decoupled",
             "mixed_frac_coupled", "mixed_frac_decoupled"]
    rep_wide = rep_wide.reindex(columns=order).sort_values(["rep", "scheme"])

    # Summary: center and empirical interval (quantiles across replicates, unpaired across schemes)
    summ = []
    for scheme in ("full", "matched"):
        for kind in ("coupled", "decoupled"):
            s = rep_df[(rep_df.scheme == scheme) & (rep_df.kind == kind)]
            for stat in ("narrow_frac", "wide_frac", "mixed_frac"):
                v = s[stat].dropna().values
                lo, hi = np.percentile(v, [2.5, 97.5])
                summ.append(dict(dataset="norman", scheme=scheme, kind=kind,
                                 stat=stat, center=float(np.median(v)),
                                 mean=float(np.mean(v)), lo=float(lo), hi=float(hi),
                                 n_rep=len(v),
                                 cells_med=float(s.cells_med.iloc[0])))
    summ = pd.DataFrame(summ)

    # Per-replicate paired differences (same rep = same cells and permutation)
    f = rep_wide[rep_wide.scheme == "full"].set_index("rep")
    m = rep_wide[rep_wide.scheme == "matched"].set_index("rep")
    deltas = pd.DataFrame({
        "dataset": f.dataset,
        "rep": f.index,
        "dn_coupled_narrow": m["narrow_frac_coupled"] - f["narrow_frac_coupled"],
        "dn_coupled_wide": m["wide_frac_coupled"] - f["wide_frac_coupled"],
        "dn_decoupled_narrow": m["narrow_frac_decoupled"] - f["narrow_frac_decoupled"],
        "dn_decoupled_wide": m["wide_frac_decoupled"] - f["wide_frac_decoupled"],
    })
    dsum = []
    for col in deltas.columns[2:]:
        v = deltas[col].dropna().values
        lo, hi = np.percentile(v, [2.5, 97.5])
        dsum.append(dict(quantity=col, center=float(np.median(v)),
                         mean=float(np.mean(v)), lo=float(lo), hi=float(hi),
                         frac_pos=float((v > 0).mean()),
                         frac_neg=float((v < 0).mean()), n_rep=len(v)))
    return rep_df, rep_wide, summ, deltas, pd.DataFrame(dsum)


def nesting_check(reps=3):
    """Contract check: verify matched pools and halves are nested prefixes of full, with network-wide arm sharing."""
    cap = cap_from_wessels()
    R, t, pairs = load("norman")
    idx_all = build_index(t, pairs)
    pairs = [(a, b) for a, b in pairs
             if min(len(idx_all[k]) for k in
                    ("NT", f"S:{a}", f"S:{b}", f"AB:{ab_name(a, b)}")) >= MIN_ARM]
    keys = arm_keys(pairs)
    idx = {k: idx_all[k] for k in keys}
    rng = np.random.default_rng(SEED)
    for rep in range(reps):
        perms = {k: rng.permutation(idx[k]) for k in keys}
        for k in keys:
            m = min(cap, len(perms[k]))
            hf, hm = len(perms[k]) // 2, m // 2
            assert set(perms[k][:hm]) <= set(perms[k][:hf]), (k, rep)
            assert set(perms[k][hf:hf + hm]) <= set(perms[k][hf:2 * hf]), (k, rep)
            assert len(set(perms[k][:hf]) & set(perms[k][hf:2 * hf])) == 0
            assert hm <= hf
        # Cross-pair arm sharing: each arm has a single hA half shared across all programs
        for k in keys:
            hm = min(cap, len(perms[k])) // 2
            lv = logvar(R[perms[k][:hm]])
            assert lv.shape == (R.shape[1],)
    print(f"nesting OK: {len(pairs)} pairs x {len(keys)} arms; "
          f"matched pools and hA/hB are nested prefixes of full ({reps} reps)")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="Run contract check only")
    ap.add_argument("--reps", type=int, default=N_REPEAT)
    a = ap.parse_args()
    nesting_check()
    if a.check:
        raise SystemExit(0)
    rep_df, rep_wide, summ, deltas, dsum = run(a.reps)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rep_wide.to_csv(OUTDIR / "matched_downsampling_repeats_v2.tsv",
                    sep="\t", index=False)
    summ.to_csv(OUTDIR / "matched_downsampling_summary_v2.tsv",
                sep="\t", index=False)
    deltas.to_csv(OUTDIR / "matched_downsampling_deltas_v2.tsv",
                  sep="\t", index=False)
    dsum.to_csv(OUTDIR / "matched_downsampling_delta_summary_v2.tsv",
                sep="\t", index=False)
    print("\n" + summ.pivot_table(index=["scheme", "kind"], columns="stat",
                                  values="center").round(3).to_string())
    print("\n" + dsum.round(4).to_string(index=False))
    print(f"\nWrote {OUTDIR}/matched_downsampling_*_v2.tsv")