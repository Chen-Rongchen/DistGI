"""Formal Replogle calibration: reuses validated calib_core with data adaptation only.

Key design points
-----------------
* Core math is not reimplemented: bootstrap_logvar / null_scale / exceed_counts all come from calib_core.
* Exact guide matching: perturbation arm labels are uniquely keyed by sgRNA (including A/B position);
  identical sgRNAs are shared across constructs, while distinct guides targeting the same gene are never merged.
* NT control is shared across the full library.
* Also outputs kurtosis SE diagnostics (se_gaussian / se_kurtosis / se_bootstrap).

Combination convention: combos are tuples of (ab_label, a_label, b_label, "NT"), matching calib_core.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

import calib_core as cc

PROC = Path("data/processed")
RES = Path("results/tables")
CKPT = Path("results/checkpoints")
MIN_ARM = 20


def kurt(x):
    """Pearson kurtosis (normal = 3)."""
    x = np.asarray(x, float)
    m, s = x.mean(0), x.std(0, ddof=1)
    return ((x - m) ** 4).mean(0) / np.maximum(s ** 4, 1e-300)


def build_arms():
    """Build guide-exact-matched arms dictionary and combos list."""
    A = ad.read_h5ad(PROC / "replogle_four_arm.h5ad")
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    arm = A.obs.arm_id.astype(str).values

    g = pd.read_csv(RES / "replogle_gene_pair_mapping.tsv", sep="\t")
    ok = g[g.exact_match_ok].sort_values(
        ["gene_pair", "min_arm", "construct"], ascending=[True, False, True])
    rep = ok.drop_duplicates("gene_pair", keep="first")

    def arm_rows(label):
        return np.where(arm == label)[0]

    # Shared NT control across the library
    nt_idx = arm_rows("NT")
    assert len(nt_idx) >= MIN_ARM, "Insufficient NT cells"

    arms, combos = {}, []
    for r in rep.itertuples():
        la = f"A:{r.sgrna_A}"
        lb = f"B:{r.sgrna_B}"
        lab = f"D:{r.sgrna_A}|{r.sgrna_B}"
        idxs = {"NT": nt_idx, la: arm_rows(la), lb: arm_rows(lb), lab: arm_rows(lab)}
        if min(len(v) for v in idxs.values()) < MIN_ARM:
            continue
        for lab_, ii in idxs.items():
            if lab_ not in arms:
                sel = R[ii]
                arms[lab_] = (len(ii), sel, sel ** 2)
        combos.append((lab, la, lb, "NT"))

    print(f"Eligible combinations: {len(combos)} | Unique perturbation arms: {len(arms)} | "
          f"Programs: {R.shape[1]} | Tests: {len(combos) * R.shape[1]}")
    return R, arm, arms, combos


def observed_stats(R, arm, combos):
    """Compute observed V_raw and M (with M normalized in units of NT SD)."""
    cache = {}
    for name in {x for c in combos for x in c}:
        sel = R[np.where(arm == name)[0]]
        cache[name] = (sel.mean(0),
                       np.log(np.maximum(sel.var(0, ddof=1), 1e-300)),
                       sel.std(0, ddof=1))
    V = np.empty((len(combos), R.shape[1]))
    M = np.empty_like(V)
    for i, (lab, la, lb, nt) in enumerate(combos):
        V[i] = (cache[lab][1] - cache[la][1] - cache[lb][1] + cache[nt][1])
        M[i] = ((cache[lab][0] - cache[la][0] - cache[lb][0] + cache[nt][0])
                / np.maximum(cache[nt][2], 1e-12))
    return V, M, cache


def se_diagnostics(arms, combos, R, arm, scale, rng, B=2000, chunk=500):
    """Output per-combination kurtosis SE diagnostics (empirical bootstrap SD vs. two theoretical predictions)."""
    conds = sorted(arms)
    cidx = {c: i for i, c in enumerate(conds)}
    idx11 = np.array([cidx[c] for c, *_ in combos])
    idx10 = np.array([cidx[a] for _, a, b, nt in combos])
    idx01 = np.array([cidx[b] for _, a, b, nt in combos])
    idx00 = np.array([cidx[nt] for _, a, b, nt in combos])
    sc = np.stack([scale[c] for c, *_ in combos])

    K = np.zeros((len(combos), R.shape[1]))
    K2 = np.zeros_like(K)
    done, n = 0, 0
    while done < B:
        b = min(chunk, B - done)
        lv = cc.bootstrap_logvar(arms, conds, rng, b)
        L = np.stack([lv[c] for c in conds])
        v0 = (L[idx11] - L[idx10] - L[idx01] + L[idx00] + sc[:, None, :])
        K += v0.sum(axis=1)
        K2 += (v0 ** 2).sum(axis=1)
        done += b; n += b
    mean = K / n
    sd = np.sqrt(np.maximum(K2 / n - mean ** 2, 0))

    rows = []
    for i, (lab, la, lb, nt) in enumerate(combos):
        arms_i = {"00": nt, "10": la, "01": lb, "11": lab}
        kap = {k: kurt(arms[v][1]) for k, v in arms_i.items()}
        nn = {k: arms[v][0] for k, v in arms_i.items()}
        se_g = float(np.sqrt(sum(2.0 / nn[k] for k in nn)))
        se_k = np.sqrt(sum((kap[k] - 1) / nn[k] for k in nn))
        for j in range(R.shape[1]):
            rows.append(dict(
                gene_pair=lab, program=j,
                n00=nn["00"], n10=nn["10"], n01=nn["01"], n11=nn["11"],
                kappa00=kap["00"][j], kappa10=kap["10"][j],
                kappa01=kap["01"][j], kappa11=kap["11"][j],
                se_gaussian=se_g, se_kurtosis=se_k[j],
                se_bootstrap=sd[i, j], B=n))
    df = pd.DataFrame(rows)
    df["se_ratio_boot_over_kurt"] = df.se_bootstrap / df.se_kurtosis
    df["rel_error_kurt"] = df.se_ratio_boot_over_kurt - 1
    df["abs_rel_error_kurt"] = df.rel_error_kurt.abs()
    df["se_ratio_boot_over_gauss"] = df.se_bootstrap / df.se_gaussian
    return df


def main():
    global MIN_ARM
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=199999)
    ap.add_argument("--chunk", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261125)
    ap.add_argument("--min-arm", type=int, default=20)
    a = ap.parse_args()
    MIN_ARM = a.min_arm

    RES.mkdir(parents=True, exist_ok=True)
    CKPT.mkdir(parents=True, exist_ok=True)

    R, arm, arms, combos = build_arms()
    V, M, _ = observed_stats(R, arm, combos)
    scale = cc.null_scale(arms, combos)

    # Sanity check: constrained null population V should be ~0
    chk = []
    for (lab, la, lb, nt) in combos[:5]:
        s = {k: arms[v][1].std(0, ddof=1) for k, v in
             {"00": nt, "10": la, "01": lb, "11": lab}.items()}
        ref = s["10"] * s["01"] / np.maximum(s["00"], 1e-12)
        lv11 = np.log(np.maximum(arms[lab][1].var(0, ddof=1), 1e-300))
        v_cons = (lv11 + scale[lab]) - np.log(np.maximum(s["10"] ** 2, 1e-300)) \
            - np.log(np.maximum(s["01"] ** 2, 1e-300)) \
            + np.log(np.maximum(s["00"] ** 2, 1e-300))
        chk.append(float(np.max(np.abs(v_cons))))
    print(f"Max constrained null population V residual (first 5 combinations) = {max(chk):.3e}  (expected ~0)")

    print(f"\nStarting bootstrap: B={a.B}, chunk={a.chunk}", flush=True)
    rng = np.random.default_rng(a.seed)
    K = cc.exceed_counts(arms, combos, V, scale, rng, a.B, a.chunk, a.seed)
    p = (1.0 + K) / (1.0 + a.B)
    print(f"K range [{K.min()}, {K.max()}] | min p = {p.min():.3e}", flush=True)

    # Kurtosis SE diagnostics (independent RNG stream)
    print("\nComputing kurtosis SE diagnostics (B=2000)...", flush=True)
    se_df = se_diagnostics(arms, combos, R, arm, scale,
                           np.random.default_rng(a.seed + 7), B=2000)
    se_df.to_csv(RES / "dispersion_se_diagnostics.tsv", sep="\t", index=False)
    print(f"  Median se_bootstrap / se_kurtosis = {se_df.se_ratio_boot_over_kurt.median():.3f}")
    print(f"  Abs relative error median = {se_df.abs_rel_error_kurt.median()*100:.1f}%  "
          f"p90 = {se_df.abs_rel_error_kurt.quantile(.9)*100:.1f}%")

    # Results table
    from statsmodels.stats.multitest import multipletests
    rows = []
    for i, (lab, la, lb, nt) in enumerate(combos):
        arms_i = {"00": nt, "10": la, "01": lb, "11": lab}
        nn = {k: arms[v][0] for k, v in arms_i.items()}
        for j in range(R.shape[1]):
            rows.append(dict(
                dataset="replogle", construct=lab, program=j,
                n00=nn["00"], n10=nn["10"], n01=nn["01"], n11=nn["11"],
                M=M[i, j], V_raw=V[i, j],
                variance_ratio=float(np.exp(V[i, j])),
                sd_ratio=float(np.exp(V[i, j] / 2)),
                K=int(K[i, j]), B=a.B, p=float(p[i, j])))
    df = pd.DataFrame(rows)
    df["q_BH"] = multipletests(df.p, alpha=0.05, method="fdr_bh")[1]
    df["q_BY"] = multipletests(df.p, alpha=0.05, method="fdr_by")[1]
    df["small_mean"] = df.M.abs() <= 0.20
    df["response_mode"] = np.where(df.V_raw > 0, "expansion", "contraction")
    out = RES / f"replogle_calibrated_B{a.B}.tsv"
    df.to_csv(out, sep="\t", index=False)

    meta = dict(B=a.B, seed=a.seed, min_arm=a.min_arm, n_combos=len(combos),
                n_tests=len(df), n_arms=len(arms),
                bh_threshold_first_rank=0.05 / len(df))
    (CKPT / f"replogle_B{a.B}.json").write_text(json.dumps(meta, indent=2))

    nBH = int((df.q_BH <= 0.05).sum()); nBY = int((df.q_BY <= 0.05).sum())
    print(f"\n=== Replogle Formal Results (B={a.B}) ===")
    print(f"  Tests: {len(df)} | BH threshold: {0.05/len(df):.3e}")
    print(f"  min p: {df.p.min():.3e} | p<1e-3: {int((df.p<1e-3).sum())}")
    print(f"  BH discoveries: {nBH} | BY discoveries: {nBY}")
    print(f"  Small-mean BH: {int(((df.q_BH<=0.05)&df.small_mean).sum())} | "
          f"Small-mean BY: {int(((df.q_BY<=0.05)&df.small_mean).sum())}")
    if nBH:
        print(f"  Expansion: {int(((df.q_BH<=0.05)&(df.V_raw>0)).sum())} | "
              f"Contraction: {int(((df.q_BH<=0.05)&(df.V_raw<0)).sum())}")
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()