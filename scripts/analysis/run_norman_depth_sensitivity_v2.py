"""Module 1 v2: Redo Norman UMI-depth sensitivity using frozen production program members (full-family formal inference).

- Program gene memberships are loaded from data/processed/norman_program_members.tsv
  (bit-for-bit consistent with production obsm scores).
- R_sub and R_thin share the exact same cell subset (lib >= 7,335).
- Each of the three conditions uses ddof=0 null-constrained scaling + B bootstrap
  replicates, with independent BH/BY multiple-testing corrections.
- Output keys follow the actual computation order (pair-major), and four-arm
  variance ratios k_a are saved.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402

TARGET_UMI = 7335
SEED = 20261212
B = int(os.environ.get("DEPTH_B", 200000))
MIN_ARM = 20


def load_members(A, e2s):
    mem = pd.read_csv(ROOT / "data/processed/norman_program_members.tsv", sep="\t")
    sym_cols = {}
    for i, v in enumerate(A.var_names):
        sym_cols.setdefault(e2s.get(v, v), []).append(i)
    out = {}
    for name, g in mem.groupby("program", sort=False):
        cols = sorted({i for s in g.symbol for i in sym_cols.get(s, [])})
        out[name] = np.array(cols)
    return out


def build_scorer(members, unions, n_genes, n_prog_names):
    k = len(unions)
    S = sparse.lil_matrix((len(n_prog_names), k), dtype=np.float32)
    for j, nm in enumerate(n_prog_names):
        pos = np.searchsorted(unions, members[nm])
        S[j, pos] = 1.0 / len(members[nm])
    return S.tocsr()


def score_raw(X, lib, unions, S):
    out = np.zeros((X.shape[0], S.shape[0]), dtype=np.float32)
    step = 2000
    for s in range(0, X.shape[0], step):
        Y = X[s:s + step][:, unions].toarray().astype(np.float32)
        Y = np.log1p(Y * (1e4 / np.maximum(lib[s:s + step], 1))[:, None])
        out[s:s + step] = (S @ Y.T).T
    return out


def score_thin(X, uidx, S, rng):
    n, k = X.shape[0], S.shape[1]
    out = np.zeros((n, S.shape[0]), dtype=np.float32)
    for i in range(n):
        row = X.getrow(i)
        gid = row.indices
        cum = np.cumsum(row.data.astype(np.float64))
        u = rng.random(TARGET_UMI) * cum[-1]
        pos = np.minimum(np.searchsorted(cum, u, side="left"), len(gid) - 1)
        sel = uidx[gid[pos]]
        sel = sel[sel >= 0]
        t = np.log1p(np.bincount(sel, minlength=k).astype(np.float32) * (1e4 / TARGET_UMI))
        out[i] = S @ t
    return out


def arms_from(P, t, usable, names):
    idx = {"NT": np.where(t == "NT")[0]}
    for g in sorted({g for p in usable for g in p}):
        idx[f"S:{g}"] = np.where(t == g)[0]
    for a, b in usable:
        idx[f"AB:{a}_{b}"] = np.where(t == f"{a}+{b}")[0]
    arms, lv = {}, {}
    for a, b in usable:
        for key in ("NT", f"S:{a}", f"S:{b}", f"AB:{a}_{b}"):
            if key in arms:
                continue
            Xa = P[idx[key]]
            Y = np.ascontiguousarray(Xa - Xa.mean(0), dtype=np.float64)
            N = Xa.shape[0]
            arms[key] = (N, Y, Y * Y)
            lv[key] = np.log(np.maximum((Y * Y).sum(0) / (N - 1), 1e-300))
    combos = [(f"AB:{a}_{b}", f"S:{a}", f"S:{b}", "NT") for a, b in usable]
    return arms, lv, combos


def run_family(P, t, usable, names, tag):
    arms, lv, combos = arms_from(P, t, usable, names)
    V = np.stack([lv[ab] - lv[a] - lv[b] + lv[nt] for ab, a, b, nt in combos])
    scale = cc.null_scale(arms, combos, ddof=0)
    K = cc.exceed_counts(arms, combos, V, scale,
                         np.random.default_rng(SEED + 7), B, 2000, SEED + 7)
    p = (1.0 + K) / (1.0 + B)
    pf = p.ravel()
    q_bh = multipletests(pf, method="fdr_bh")[1].reshape(p.shape)
    q_by = multipletests(pf, method="fdr_by")[1].reshape(p.shape)
    var = {k: np.exp(lv[k]) for k in lv}
    print(f"  {tag}: BH={int((q_bh<=.05).sum())} BY={int((q_by<=.05).sum())}", flush=True)
    return dict(tag=tag, V=V, p=p, q_bh=q_bh, q_by=q_by, var=var, combos=combos)


def main():
    A = ad.read_h5ad(ROOT / "data/processed/norman_four_arm.h5ad")
    hg = pd.read_csv(ROOT / "data/raw/genesets/hgnc_complete_set.txt", sep="\t",
                     usecols=["symbol", "ensembl_gene_id"], low_memory=False).dropna()
    e2s = dict(zip(hg.ensembl_gene_id, hg.symbol))
    members = load_members(A, e2s)
    names = list(members)
    unions = np.unique(np.concatenate([members[n] for n in names]))
    uidx = np.full(A.shape[1], -1, dtype=np.int64)
    uidx[unions] = np.arange(len(unions))
    S = build_scorer(members, unions, A.shape[1], names)
    print(f"members: {len(names)} programs, {len(unions)} genes", flush=True)

    X = A.X.tocsr()
    lib = np.asarray(X.sum(1)).ravel()
    t = np.asarray(A.obs["targets"].astype(str))

    keep = np.where(lib >= TARGET_UMI)[0]
    tk, Xk, libk = t[keep], X[keep], lib[keep]
    print(f"kept {len(keep)} / {A.n_obs} cells", flush=True)

    def usable_of(tt):
        out = []
        for nm in sorted(set(tt)):
            if "+" not in nm:
                continue
            a, b = nm.split("+", 1)
            if min((tt == "NT").sum(), (tt == a).sum(), (tt == b).sum(),
                   (tt == nm).sum()) >= MIN_ARM:
                out.append((a, b))
        return out

    u_full, u_kept = usable_of(t), usable_of(tk)
    print(f"pairs: full {len(u_full)}, kept {len(u_kept)}", flush=True)
    tab = pd.DataFrame({"arm": sorted(set(tk))})
    tab["cells_kept"] = [int((tk == g).sum()) for g in tab["arm"]]
    tab["cells_full"] = [int((t == g).sum()) for g in tab["arm"]]
    tab["eligible_kept"] = tab["cells_kept"] >= MIN_ARM
    tab.to_csv("results/tables/norman_depth_arm_retention.tsv", sep="\t", index=False)

    P_full = score_raw(X, lib, unions, S)
    P_sub = score_raw(Xk, libk, unions, S)
    P_thin = score_thin(Xk, uidx, S, np.random.default_rng(SEED + 1))
    print("scored all conditions", flush=True)

    r_full_all = run_family(P_full, t, u_full, names, "orig_full_131")
    r_full = run_family(P_full, t, u_kept, names, "orig_full")
    r_sub = run_family(P_sub, tk, u_kept, names, "sub")
    r_thin = run_family(P_thin, tk, u_kept, names, "thin")
    assert [c[0] for c in r_full["combos"]] == [c[0] for c in r_sub["combos"]] == \
           [c[0] for c in r_thin["combos"]], "Inconsistent combo ordering across conditions"
    # Key-by-key validation against the production table (all 131 pairs)
    prod = pd.read_csv("results/tables/dispersion_calibrated_norman.tsv", sep="\t")
    keys = [f"{c[0].replace('AB:','').replace('_','+')}|{nm}"
            for c in r_full_all["combos"] for nm in names]
    vv = pd.DataFrame({"key": keys, "V": r_full_all["V"].ravel(),
                       "qBH": r_full_all["q_bh"].ravel()})
    prod["key"] = prod["pair_id"].astype(str) + "|" + prod["program"].astype(str)
    m = vv.merge(prod[["key", "V_raw", "q_BH"]], on="key", how="inner")
    print(f"validation: matched {len(m)}/{len(vv)}; "
          f"max|ΔV_raw|={float((m.V - m.V_raw).abs().max()):.2e}; "
          f"BH ours={int((vv.qBH<=.05).sum())} prod={int((prod.q_BH<=.05).sum())}; "
          f"overlap={len(set(vv.loc[vv.qBH<=.05,'key']) & set(prod.loc[prod.q_BH<=.05,'key']))}",
          flush=True)
    combos = r_full["combos"]
    out = pd.DataFrame({"pair": [c[0].replace("AB:", "").replace("_", "+") for c in combos
                                 for _ in names],
                        "program": np.tile(names, len(combos))})
    for tag, r in (("orig_full", r_full), ("sub", r_sub), ("thin", r_thin)):
        out[f"V_{tag}"] = r["V"].ravel()
        out[f"p_{tag}"] = r["p"].ravel()
        out[f"qBH_{tag}"] = r["q_bh"].ravel()
        out[f"qBY_{tag}"] = r["q_by"].ravel()
    out.to_csv("results/tables/norman_depth_sensitivity_calibrated.tsv",
               sep="\t", index=False)

    # Four-arm variance ratios (one row per arm-program, including NT)
    krows = []
    for key in r_sub["var"]:
        ks = r_sub["var"][key] / np.maximum(r_thin["var"][key], 1e-300)
        kf = r_full["var"][key] / np.maximum(r_sub["var"][key], 1e-300)
        for j, nm in enumerate(names):
            krows.append(dict(arm=key, program=nm, k_thin_over_sub=float(ks[j]),
                              k_sub_over_full=float(kf[j])))
    pd.DataFrame(krows).to_csv("results/tables/norman_depth_variance_ratios.tsv",
                               sep="\t", index=False)

    # Summary
    key = ["pair", "program"]
    def S_set(col):
        return set(map(tuple, out.loc[out[col] <= .05, key].values))
    o, s, th = S_set("qBH_orig_full"), S_set("qBH_sub"), S_set("qBH_thin")
    ob, sb, tb = S_set("qBY_orig_full"), S_set("qBY_sub"), S_set("qBY_thin")
    rows = []
    for tag, r, st, stby in (("sub", r_sub, s, sb), ("thin", r_thin, th, tb)):
        rows.append(dict(condition=tag,
                         BH=len(st), BY=len(stby),
                         BH_retained=len(o & st), BH_ret_frac=len(o & st) / max(len(o), 1),
                         BH_new=len(st - o),
                         BY_retained=len(ob & stby),
                         BY_ret_frac=len(ob & stby) / max(len(ob), 1)))
    summ = pd.DataFrame(rows)
    summ.to_csv("results/tables/norman_depth_sensitivity_summary.tsv", sep="\t", index=False)
    print(summ.round(3).to_string(index=False))

    # Direction-stratified and effect-magnitude threshold tables
    m = out.set_index(key)
    srows = []
    for tag, st in (("sub", s), ("thin", th)):
        for sign, lab in ((1, "V>0"), (-1, "V<0")):
            idx = [k for k in o if np.sign(m.loc[k, "V_orig_full"]) == sign]
            kept = sum(k in st for k in idx)
            srows.append(dict(condition=tag, stratum=lab, n=len(idx), kept=kept,
                              frac=kept / max(len(idx), 1)))
        v0 = m["V_orig_full"].values
        v1 = m[f"V_{tag}"].values
        for thr in (0.0, 0.1, 0.2):
            msk = np.abs(v0) >= thr
            srows.append(dict(condition=tag, stratum=f"|V0|>={thr}", n=int(msk.sum()),
                              kept=int(np.sum(np.sign(v0[msk]) == np.sign(v1[msk]))),
                              frac=float(np.mean(np.sign(v0[msk]) == np.sign(v1[msk])))))
    pd.DataFrame(srows).to_csv("results/tables/norman_depth_strata.tsv", sep="\t",
                               index=False)
    print(pd.DataFrame(srows).round(3).to_string(index=False))

    # Spot check: recompute I_V directly from cell-level scores for 3 pairs
    chk = []
    for c in combos[:3]:
        ab, a, b, nt = c
        ia, ib, iab, i0 = (np.where(t == g)[0] for g in
                           (a.replace("S:", ""), b.replace("S:", ""),
                            ab.replace("AB:", "").replace("_", "+"), "NT"))
        def lv(i):
            v = P_full[i].var(0, ddof=1)
            return np.log(np.maximum(v, 1e-300))
        Vd = lv(iab) - lv(ia) - lv(ib) + lv(i0)
        row = combos.index(c)
        chk.append(float(np.abs(Vd - r_full["V"][row]).max()))
    print("spot-check max|ΔV| (3 pairs):", max(chk))


if __name__ == "__main__":
    main()