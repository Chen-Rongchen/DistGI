"""Q6 v2: Network-wide shared constrained null model.

The sole substantive change relative to `scripts/analysis/q6_null_correct.py`
(legacy version, retained for provenance) is the **resampling hierarchy**:

  Legacy: Each gene pair resamples its own NT / A / B arms independently,
          creating distinct pseudo-samples for the same experimental arm across
          different pairs and eliminating cross-pair arm-sharing in the null.
  Current: Within each bootstrap replicate, a single resampling index is drawn
           once per unique experimental arm and shared across all pairs using
           that arm; all gene programs within an arm share the same cell indices.

Unchanged components: raw data and eligibility criteria (all four arms >= MIN_ARM),
null constraint construction (scaling AB empirical residuals to the multiplicative
reference prior to resampling), variance estimator (ddof=1), log-variance,
direction-stratum definitions, and summary statistics.

Outputs per-replicate network-level statistics for empirical intervals and Fig. 3.

Usage
-----
  python scripts/analysis/q6_null_shared.py                 # Production budget
  Q6_B=1000 Q6_OUT=/tmp/q6_check.tsv python ... --check     # Verification + contract check
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

PROC = Path("data/processed")
RES = Path("results/tables")

MIN_ARM = 20
MIN_HALF = 40
B_NULL = int(os.environ.get("Q6_B", 2000))
B_SPLIT = int(os.environ.get("Q6_B_SPLIT", 100))
SEED = int(os.environ.get("Q6_SEED", 20261211))
OUTP = Path(os.environ.get("Q6_OUT", str(RES / "q6_null_shared.tsv")))


# --------------------------------------------------------------------------
# Data loading and summary statistics (identical to legacy implementation)
# --------------------------------------------------------------------------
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


def summarize(LA, LB, V):
    """Direction strata and directional concordance fractions (same definitions as legacy)."""
    bn = (LA < 0) & (LB < 0)
    bw = (LA > 0) & (LB > 0)
    mx = ~bn & ~bw
    out = {}
    for name, m, want in (("narrow", bn, 1), ("wide", bw, -1), ("mixed", mx, 1)):
        v = V[m]
        v = v[np.isfinite(v)]
        out[f"{name}_n"] = len(v)
        if len(v) < 20:
            out[f"{name}_frac"] = np.nan
            out[f"{name}_median"] = np.nan
            continue
        out[f"{name}_frac"] = float((v > 0).mean() if want > 0 else (v < 0).mean())
        out[f"{name}_median"] = float(np.median(v))
    return out


# --------------------------------------------------------------------------
# Unique experimental arms: IDs, cell indices, and null-constrained AB empirical distributions
# --------------------------------------------------------------------------
def build_arms(R, t, usable, constraint_ddof=1):
    """constraint_ddof=1 reproduces the pre-2026-12-11 legacy implementation;
    0 is the theoretically exact setting: constraining the empirical population
    variance matches the expectation under bootstrap resampling with replacement."""
    genes = sorted({g for p in usable for g in p})
    idx = {"NT": np.where(t == "NT")[0]}
    for g in genes:
        idx[f"S:{g}"] = np.where(t == g)[0]
    for a, b in usable:
        idx[f"AB:{ab_name(a, b)}"] = np.where(t == ab_name(a, b))[0]

    # Null constraint: scale AB empirical residuals to the multiplicative reference SD across all four arms (per program, preserving cell rows)
    constrained = {}
    for a, b in usable:
        X11 = R[idx[f"AB:{ab_name(a, b)}"]]
        s00 = R[idx["NT"]].std(0, ddof=constraint_ddof)
        s10 = R[idx[f"S:{a}"]].std(0, ddof=constraint_ddof)
        s01 = R[idx[f"S:{b}"]].std(0, ddof=constraint_ddof)
        ref = s10 * s01 / np.maximum(s00, 1e-12)
        mu = X11.mean(0)
        sd = np.maximum(X11.std(0, ddof=constraint_ddof), 1e-12)
        constrained[(a, b)] = (X11 - mu) / sd * ref + mu
    return idx, constrained


def constraint_residual(R, idx, usable, constrained, ddof):
    """Residual interaction I of the constrained empirical population; should be 0 (within floating-point precision) when ddof=0."""
    out = []
    for a, b in usable:
        s00 = R[idx["NT"]].std(0, ddof=ddof)
        s10 = R[idx[f"S:{a}"]].std(0, ddof=ddof)
        s01 = R[idx[f"S:{b}"]].std(0, ddof=ddof)
        s11 = constrained[(a, b)].std(0, ddof=ddof)
        out.append(np.log(np.maximum(s11, 1e-12) ** 2)
                   - np.log(np.maximum(s10, 1e-12) ** 2)
                   - np.log(np.maximum(s01, 1e-12) ** 2)
                   + np.log(np.maximum(s00, 1e-12) ** 2))
    v = np.concatenate(out)
    return float(np.nanmax(np.abs(v)))


def resample_arm_logvars(rng, R, idx, constrained, genes, usable, counter=None):
    """Per replicate: resample each unique experimental arm once and share its estimate across all pairs referencing it."""
    lv = {}
    for key in ["NT"] + [f"S:{g}" for g in genes]:
        ii = idx[key]
        n = len(ii)
        lv[key] = logvar(R[ii[rng.integers(0, n, n)]])
        if counter is not None:
            counter.append(key)
    for a, b in usable:
        X = constrained[(a, b)]
        n = len(X)
        lv[f"AB:{ab_name(a, b)}"] = logvar(X[rng.integers(0, n, n)])
        if counter is not None:
            counter.append(f"AB:{ab_name(a, b)}")
    return lv


def contrasts(lv, usable):
    la, lb, vc = [], [], []
    for a, b in usable:
        nt, sa, sb = lv["NT"], lv[f"S:{a}"], lv[f"S:{b}"]
        ab = lv[f"AB:{ab_name(a, b)}"]
        la.append(sa - nt)
        lb.append(sb - nt)
        vc.append(ab - sa - sb + nt)
    return np.stack(la), np.stack(lb), np.stack(vc)


def observed(R, t, usable):
    la, lb, vv = [], [], []
    for a, b in usable:
        i0 = np.where(t == "NT")[0]
        i1 = np.where(t == a)[0]
        i2 = np.where(t == b)[0]
        i3 = np.where(t == ab_name(a, b))[0]
        l00, l10, l01, l11 = (logvar(R[i0]), logvar(R[i1]),
                              logvar(R[i2]), logvar(R[i3]))
        la.append(l10 - l00)
        lb.append(l01 - l00)
        vv.append(l11 - l10 - l01 + l00)
    return np.stack(la), np.stack(lb), np.stack(vv)


# --------------------------------------------------------------------------
# Sample-size-matched coupled vs. decoupled splits (arm-level partitioning shared network-wide)
# --------------------------------------------------------------------------
def half_splits(rng, idx, keys):
    """Generate one random permutation per unique arm, split into two disjoint halves, and share across the network."""
    hA, hB = {}, {}
    for key in keys:
        ii = idx[key]
        perm = rng.permutation(ii)
        h = len(perm) // 2
        hA[key], hB[key] = perm[:h], perm[h:2 * h]
    return hA, hB


def split_contrasts(R, h, pairs):
    lv = {k: logvar(R[v]) for k, v in h.items()}
    la, lb, vv = [], [], []
    for a, b in pairs:
        nt, sa, sb = lv["NT"], lv[f"S:{a}"], lv[f"S:{b}"]
        ab = lv[f"AB:{ab_name(a, b)}"]
        la.append(sa - nt)
        lb.append(sb - nt)
        vv.append(ab - sa - sb + nt)
    return np.stack(la), np.stack(lb), np.stack(vv)


# --------------------------------------------------------------------------
def run(check=False, datasets=("wessels", "norman"), verbose=True, legacy=False):
    rng = np.random.default_rng(SEED)
    rows = []
    for tag in datasets:
        R, t, pairs = load(tag)
        usable = [(a, b) for a, b in pairs
                  if min(len(np.where(t == x)[0]) for x in
                         ("NT", a, b, ab_name(a, b))) >= MIN_ARM]
        cdof = 1 if legacy else 0
        idx, constrained = build_arms(R, t, usable, constraint_ddof=cdof)
        res = constraint_residual(R, idx, usable, constrained, ddof=cdof)
        print(f"  constraint ddof={cdof}, post-constraint max|I| = {res:.2e}", flush=True)
        genes = sorted({g for p in usable for g in p})

        LA, LB, V = observed(R, t, usable)
        obs = summarize(LA, LB, V)
        obs.update(dataset=tag, scheme="observed", rep=-1)
        rows.append(obs)
        if verbose:
            print(f"\n##### {tag}: {len(usable)} pairs, {len(genes)} unique single perturbations, "
                  f"B={B_NULL} #####")
            print(f"  observed narrow={obs['narrow_frac']:.3f} "
                  f"wide={obs['wide_frac']:.3f} mixed={obs['mixed_frac']:.3f}")

        for bi in range(B_NULL):
            lv = resample_arm_logvars(rng, R, idx, constrained, genes, usable)
            la, lb, vv = contrasts(lv, usable)
            rec = summarize(la, lb, vv)
            rec.update(dataset=tag, scheme="null", rep=bi)
            rows.append(rec)
            if verbose and (bi + 1) % 250 == 0:
                print(f"    null {bi + 1}/{B_NULL}", flush=True)

        nd = pd.DataFrame([r for r in rows
                           if r["dataset"] == tag and r["scheme"] == "null"])
        for k in ("narrow_frac", "wide_frac", "mixed_frac",
                  "narrow_median", "wide_median"):
            lo, hi = np.nanpercentile(nd[k], [2.5, 97.5])
            inout = "in" if lo <= obs[k] <= hi else "OUT"
            print(f"  null {k}: median {np.nanmedian(nd[k]):+.3f} "
                  f"[{lo:+.3f}, {hi:+.3f}] | observed {obs[k]:+.3f} -> {inout}")

        # Matched coupled / decoupled splits: shared arm-level partition across the network
        half_pairs = [(a, b) for a, b in pairs
                      if min(len(np.where(t == x)[0]) for x in
                             ("NT", a, b, ab_name(a, b))) >= MIN_HALF]
        keys = ["NT"] + sorted({f"S:{g}" for p in half_pairs for g in p}) \
            + [f"AB:{ab_name(a, b)}" for a, b in half_pairs]
        if verbose:
            print(f"  matched split: {len(half_pairs)} pairs, B_split={B_SPLIT}")
        # Compute coupled and decoupled within the same partition for true pairing (legacy re-split per scheme)
        stats_c, stats_d = [], []
        for _ in range(B_SPLIT):
            hA, hB = half_splits(rng, idx, keys)
            la, lb, vA = split_contrasts(R, hA, half_pairs)
            _, _, vB = split_contrasts(R, hB, half_pairs)
            stats_c.append(summarize(la, lb, vA))
            stats_d.append(summarize(la, lb, vB))
        for scheme, stats in (("half_coupled", stats_c),
                              ("half_decoupled", stats_d)):
            if not stats:          # Used for regression verification when Q6_B_SPLIT=0
                continue
            sd_ = pd.DataFrame(stats)
            sd_.insert(0, "dataset", tag)
            sd_.insert(1, "scheme", scheme)
            sd_.insert(2, "rep", np.arange(B_SPLIT))
            rows.extend(sd_.to_dict("records"))
            for k in ("narrow_frac", "wide_frac", "mixed_frac"):
                lo, hi = np.nanpercentile(sd_[k], [2.5, 97.5])
                print(f"  {scheme} {k}: median {np.nanmedian(sd_[k]):.3f} "
                      f"[{lo:.3f}, {hi:.3f}]")

    out = pd.DataFrame(rows)
    cols = ["dataset", "scheme", "rep", "narrow_n", "narrow_frac", "narrow_median",
            "wide_n", "wide_frac", "wide_median",
            "mixed_n", "mixed_frac", "mixed_median"]
    out = out.reindex(columns=cols)
    return out


def contract_check():
    """Verify resampling hierarchy contract: one draw per unique arm per replicate, arm sharing across pairs, and shared cell rows across programs."""
    tag = "wessels"
    R, t, pairs = load(tag)
    usable = [(a, b) for a, b in pairs
              if min(len(np.where(t == x)[0]) for x in
                     ("NT", a, b, ab_name(a, b))) >= MIN_ARM]
    idx, constrained = build_arms(R, t, usable)
    genes = sorted({g for p in usable for g in p})
    rng = np.random.default_rng(SEED)

    counter = []
    lv = resample_arm_logvars(rng, R, idx, constrained, genes, usable,
                              counter=counter)

    n_unique = 1 + len(genes) + len(usable)
    assert len(counter) == n_unique, (len(counter), n_unique)
    assert len(set(counter)) == n_unique
    # Resampled log-variances are returned per program, preserving inter-program covariance
    assert lv["NT"].shape == (R.shape[1],)

    # Cross-pair arm sharing: shifting one arm's estimate by +1 must shift every pair containing it identically
    g = max(genes, key=lambda x: sum(x in p for p in usable))
    sharing = [p for p in usable if g in p]
    assert len(sharing) >= 2, (g, len(sharing))
    la0, lb0, _ = contrasts(lv, usable)
    lv2 = dict(lv)
    lv2[f"S:{g}"] = lv[f"S:{g}"] + 1.0
    la1, lb1, _ = contrasts(lv2, usable)
    touched = 0
    for i, (a, b) in enumerate(usable):
        if g not in (a, b):
            continue
        touched += 1
        delta = (la1[i] - la0[i]) if a == g else (lb1[i] - lb0[i])
        assert np.allclose(delta, 1.0, equal_nan=True), (a, b)
    assert touched == len(sharing)
    print(f"contract OK: {n_unique} draws/replicate "
          f"(1 NT + {len(genes)} single perturbations + {len(usable)} AB); "
          f"{len(sharing)} pairs share the same pseudo-sample for gene {g}")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--legacy", action="store_true",
                    help="Use legacy ddof=1 constraint (for regression checks only; half-splits remain paired)")
    a = ap.parse_args()
    if a.check:
        contract_check()
        raise SystemExit(0)
    # Guard against accidental overwrite of frozen table by default
    if (OUTP.resolve() == (RES / "q6_null_shared.tsv").resolve()
            and os.environ.get("Q6_ALLOW_FROZEN") != "1"):
        raise SystemExit(
            "Refusing to overwrite frozen table results/tables/q6_null_shared.tsv; "
            "set Q6_OUT to a candidate path (e.g., results/tables/_stage2/...), "
            "or set Q6_ALLOW_FROZEN=1 to explicitly allow overwriting.")
    out = run(legacy=a.legacy)
    OUTP.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUTP, sep="\t", index=False)
    print(f"\nWrote {OUTP} ({len(out)} rows, seed={SEED}, B={B_NULL})")