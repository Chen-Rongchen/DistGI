"""Build Replogle exp6 program activity matrix and exact-match perturbation arm IDs.

Key design: under guide-exact matching, single-perturbation arms are defined per
(position, sgRNA) rather than pooled by gene symbol. Each cell receives an arm_id:

  NT                         non-targeting control
  A:<sgRNA>  / B:<sgRNA>     single perturbation targeting position A or B only
  D:<sgA>|<sgB>              dual-perturbation construct

Downstream scripts assemble four-arm contrasts by arm_id to prevent pooling
distinct guides into a single perturbation arm.
"""
import re
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path

RAW = Path("data/raw")
PROC = Path("data/processed")
GMT = RAW / "genesets/hallmark.gmt"
HGNC = RAW / "genesets/hgnc_complete_set.txt"
MIN_DETECT, MIN_SIZE = 0.05, 10


def gene_of(label):
    s = str(label)
    return "NT" if s.startswith("NegCtrl") else re.sub(r"_\d+$", "", s)


def read_gmt(path):
    out = {}
    for line in path.read_text().splitlines():
        f = line.split("\t")
        out[f[0].replace("HALLMARK_", "").lower()] = [g for g in f[2:] if g]
    return out


def ensembl2symbol():
    t = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], low_memory=False)
    t = t.dropna().drop_duplicates("ensembl_gene_id")
    return dict(zip(t.ensembl_gene_id, t.symbol))


def main():
    A = ad.read_h5ad(PROC / "replogle_exp6_raw.h5ad")
    ident = pd.read_csv(RAW / "replogle/GSM4367984_exp6.cell_identities.csv.gz")
    ident = ident[ident.good_coverage == True].copy()
    ident = ident.set_index("cell_barcode")

    keep = A.obs_names.isin(ident.index)
    print(f"Cells {A.n_obs} -> labeled {int(keep.sum())}")
    A = A[keep].copy()
    meta = ident.loc[A.obs_names]

    neg = lambda s: s.astype(str).str.startswith("sgNegCtrl")
    gA, gB = meta.gene_A.map(gene_of), meta.gene_B.map(gene_of)
    cA, cB = meta.A.astype(str), meta.B.astype(str)

    arm = np.empty(len(meta), dtype=object)
    is_nt = gA.eq("NT") & gB.eq("NT")
    is_a = gB.eq("NT") & ~gA.eq("NT")     # position A perturbed
    is_b = gA.eq("NT") & ~gB.eq("NT")     # position B perturbed
    is_d = ~gA.eq("NT") & ~gB.eq("NT")
    arm[is_nt.values] = "NT"
    arm[is_a.values] = ["A:" + s for s in cA[is_a]]
    arm[is_b.values] = ["B:" + s for s in cB[is_b]]
    arm[is_d.values] = ["D:" + a + "|" + b for a, b in zip(cA[is_d], cB[is_d])]
    assert not pd.isna(arm).any()

    A.obs["arm_id"] = pd.Categorical(arm)
    A.obs["gemgroup"] = meta.gemgroup.to_numpy()
    A.obs["kind"] = pd.Categorical(np.where(is_nt, "NT",
                            np.where(is_d, "double", "single")))
    print(A.obs.kind.value_counts().to_string())

    # ---------- Linearly weighted Hallmark scores (sparse computation) ----------
    X = A.X.astype(np.float32).tocsr()
    lib = np.asarray(X.sum(1)).ravel()
    Xn = X.multiply(1e4 / np.maximum(lib, 1)[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)

    e2s = ensembl2symbol()
    sym_cols = {}
    for i, v in enumerate(A.var_names):
        sym_cols.setdefault(e2s.get(v, v), []).append(i)

    ctrl_mask = A.obs.kind.values == "NT"
    det = np.asarray((Xn[ctrl_mask] > 0).mean(0)).ravel()
    sets = read_gmt(GMT)
    names, cols = [], []
    for name, genes in sets.items():
        idx = sorted({i for g in genes for i in sym_cols.get(g, []) if det[i] >= MIN_DETECT})
        if len(idx) < MIN_SIZE:
            continue
        names.append(name)
        cols.append(np.asarray(Xn[:, idx].sum(1)).ravel() / len(idx))
    R = np.column_stack(cols).astype(np.float32)
    A.obsm["programs"] = R
    A.uns["program_names"] = np.array(names, dtype=object)
    print(f"Programs: {len(names)}; matrix {R.shape}")

    A.write_h5ad(PROC / "replogle_four_arm.h5ad", compression="gzip")
    print("Wrote", PROC / "replogle_four_arm.h5ad")
    print("\nFirst 8 arm_id categories:", list(A.obs.arm_id.cat.categories[:8]))
    print("Total unique arms:", A.obs.arm_id.nunique())


if __name__ == "__main__":
    main()