"""Same-index equivalence test: algebraic vs. physical null constraint.

Correctness criteria (replicate-by-replicate identity under shared bootstrap indices):
  V_alg   = D[log s*^2]   + 2*log(c)    (production path in calib_core.py)
  V_phys  = D[log s_c*^2]               (physical rescaling prior to resampling)
  V_wrong = D[log s_c*^2] + 2*log(c)    (double correction; bug in legacy Replogle script)

Requirements: V_alg == V_phys (within floating-point tolerance) and V_wrong == V_alg - V_obs.

Also reports tail exceedance counts and null distribution centers to confirm the
production path is unaffected.
"""
import argparse

import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path

PROC = Path("data/processed")
RES = Path("results/tables")


def kurt(x):
    x = np.asarray(x, float)
    m, s = x.mean(0), x.std(0, ddof=1)
    return ((x - m) ** 4).mean(0) / np.maximum(s ** 4, 1e-300)


def load(tag):
    A = ad.read_h5ad(PROC / f"{tag}_four_arm.h5ad")
    R = np.asarray(A.obsm["programs"], float)
    t = A.obs.targets.astype(str).values
    pairs = sorted({tuple(s.split("+")) for s in np.unique(t) if "+" in s})
    return R, t, pairs


def pick_combos(tag, R, t, pairs, min_arm=20):
    """Select representative combinations: max positive/negative |V|, near-zero, lowest n, and highest kurtosis."""
    cand = []
    for a, b in pairs:
        key = f"{min(a,b)}+{max(a,b)}"
        idx = {k: np.where(t == v)[0] for k, v in
               {"00": "NT", "10": a, "01": b, "11": key}.items()}
        n = {k: len(v) for k, v in idx.items()}
        if min(n.values()) < min_arm:
            continue
        lv = {k: np.log(np.maximum(R[v].var(0, ddof=1), 1e-300)) for k, v in idx.items()}
        V = lv["11"] - lv["10"] - lv["01"] + lv["00"]
        kk = kurt(R[idx["10"]]).mean()
        cand.append(dict(key=key, idx=idx, n=n, V=V, kappa=kk,
                         min_n=min(n.values()), absV=np.abs(V)))
    flat = []
    for c in cand:
        for j in range(len(c["V"])):
            flat.append((c["absV"][j], c, j))
    flat.sort(key=lambda x: -x[0])
    chosen = []
    if flat:
        chosen.append(("max|V|_pos", flat[0][1], flat[0][2]))
        neg = [f for f in flat if f[1]["V"][f[2]] < 0]
        if neg:
            chosen.append(("max|V|_neg", neg[0][1], neg[0][2]))
        mid = sorted(flat, key=lambda x: x[0])[len(flat) // 2]
        chosen.append(("near_zero", mid[1], mid[2]))
        low = min(cand, key=lambda c: c["min_n"])
        chosen.append(("lowest_n", low, int(np.argmax(np.abs(low["V"])))))
        hk = max(cand, key=lambda c: c["kappa"])
        chosen.append(("highest_kurt", hk, int(np.argmax(np.abs(hk["V"])))))
    return chosen


def run(tag, B=2000, seed=7):
    R, t, pairs = load(tag)
    rng = np.random.default_rng(seed)
    rows = []
    for label, c, j in pick_combos(tag, R, t, pairs):
        idx, n = c["idx"], c["n"]
        X = {k: R[v] for k, v in idx.items()}
        # Fix a single shared set of bootstrap weights per arm
        W = {k: rng.multinomial(n[k], np.full(n[k], 1.0 / n[k]), size=B).astype(float)
             for k in X}

        def lv_of(src, k):
            N = n[k]
            w = W[k]
            v = ((w @ (src ** 2)) - (w @ src) ** 2 / N) / (N - 1)
            return np.log(np.maximum(v, 1e-300))

        s = {k: X[k].std(0, ddof=1) for k in X}
        ref = s["10"] * s["01"] / np.maximum(s["00"], 1e-12)
        cc = ref / np.maximum(s["11"], 1e-12)
        sc = 2.0 * np.log(np.maximum(cc, 1e-12))
        mu11 = X["11"].mean(0)
        Xc = (X["11"] - mu11) / np.maximum(s["11"], 1e-12) * ref + mu11

        # Three arms remain unchanged; only arm 11 differs across formulations
        la10, la01, la00 = (lv_of(X[k], k) for k in ("10", "01", "00"))
        V_alg = lv_of(X["11"], "11") - la10 - la01 + la00 + sc[None, :]
        V_phys = lv_of(Xc, "11") - la10 - la01 + la00
        V_wrong = V_phys + sc[None, :]

        V_obs = (np.log(np.maximum(X["11"].var(0, ddof=1), 1e-300)) - la10.mean(0) * 0
                 - np.log(np.maximum(X["10"].var(0, ddof=1), 1e-300))
                 - np.log(np.maximum(X["01"].var(0, ddof=1), 1e-300))
                 + np.log(np.maximum(X["00"].var(0, ddof=1), 1e-300)))[j]

        a = V_alg[:, j]; p = V_phys[:, j]; w = V_wrong[:, j]
        kap = {k: kurt(X[k])[j] for k in X}
        se_pred = np.sqrt(sum((kap[k] - 1) / n[k] for k in X))
        rows.append(dict(
            dataset=tag, case=label, key=c["key"], program=j,
            n00=n["00"], n10=n["10"], n01=n["01"], n11=n["11"],
            V_obs=V_obs,
            max_abs_diff_alg_vs_phys=float(np.max(np.abs(a - p))),
            max_abs_diff_wrong_vs_minusV=float(np.max(np.abs(w + V_obs - a))),
            null_mean_alg=a.mean(), null_mean_phys=p.mean(), null_mean_wrong=w.mean(),
            null_sd_alg=a.std(), null_sd_phys=p.std(), se_pred=se_pred,
            p_alg=float((1 + (np.abs(a) >= abs(V_obs)).sum()) / (B + 1)),
            p_phys=float((1 + (np.abs(p) >= abs(V_obs)).sum()) / (B + 1)),
            p_wrong=float((1 + (np.abs(w) >= abs(V_obs)).sum()) / (B + 1)),
            B=B))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["norman", "wessels"])
    ap.add_argument("--B", type=int, default=2000)
    a = ap.parse_args()
    out = [run(t, B=a.B) for t in a.datasets]
    df = pd.concat(out, ignore_index=True)
    pd.set_option("display.width", 200)
    print(df[["dataset", "case", "key", "n11", "V_obs",
              "max_abs_diff_alg_vs_phys", "null_mean_alg", "null_mean_phys",
              "null_mean_wrong", "null_sd_alg", "se_pred",
              "p_alg", "p_phys", "p_wrong"]].to_string(index=False))
    print("\n=== Equivalence Summary ===")
    print(f"max |V_alg - V_phys|                = {df.max_abs_diff_alg_vs_phys.max():.3e}")
    print(f"max |V_wrong + V_obs - V_alg|        = {df.max_abs_diff_wrong_vs_minusV.max():.3e}")
    print(f"corr(null_mean_alg, V_obs)   = {np.corrcoef(df.null_mean_alg, df.V_obs)[0,1]:+.3f}")
    print(f"corr(null_mean_wrong, -V_obs)= {np.corrcoef(df.null_mean_wrong, -df.V_obs)[0,1]:+.3f}")
    print(f"p_alg  min={df.p_alg.min():.3e} | p_wrong min={df.p_wrong.min():.3e}")
    print(f"Mean SE relative error: {(df.null_sd_alg/df.se_pred-1).abs().mean()*100:.2f}%")
    df.to_csv(RES / "equivalence_test.tsv", sep="\t", index=False)
    print(f"\nWrote {RES / 'equivalence_test.tsv'}")