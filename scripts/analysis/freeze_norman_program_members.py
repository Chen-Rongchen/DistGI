"""Recover and freeze production Norman program gene memberships (bit-for-bit identical to build_programs.score)."""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/processed"
GMT = ROOT / "data/raw/genesets/hallmark.gmt"
HGNC = ROOT / "data/raw/genesets/hgnc_complete_set.txt"
MIN_DETECT, MIN_SIZE = 0.05, 10


def read_gmt(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        f = line.split("\t")
        out[f[0].replace("HALLMARK_", "").lower()] = [g for g in f[2:] if g]
    return out


def main():
    hg = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"],
                     low_memory=False).dropna().drop_duplicates("ensembl_gene_id")
    e2s = dict(zip(hg.ensembl_gene_id, hg.symbol))
    sets = read_gmt(GMT)
    A = ad.read_h5ad(OUT / "norman_four_arm.h5ad")
    X = A.X.astype(np.float32).tocsr()
    lib = np.asarray(X.sum(1)).ravel()
    Xn = X.multiply(1e4 / np.maximum(lib, 1)[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)

    sym_cols = {}
    for i, v in enumerate(A.var_names):
        sym_cols.setdefault(e2s.get(v, v), []).append(i)

    det = np.asarray((Xn[A.obs.n_targets.values == 0] > 0).mean(0)).ravel()
    rows, cols, members = [], [], []
    for name, genes in sets.items():
        idx = sorted({i for g in genes for i in sym_cols.get(g, []) if det[i] >= MIN_DETECT})
        if len(idx) < MIN_SIZE:
            continue
        cols.append(np.asarray(Xn[:, idx].sum(1)).ravel() / len(idx))
        rows.append(name)
        for i in idx:
            members.append((name, str(A.var_names[i]),
                            str(e2s.get(A.var_names[i], A.var_names[i]))))
    R = np.column_stack(cols)
    print(f"programs {len(rows)}, R shape {R.shape}", flush=True)

    prod = np.asarray(A.obsm["programs"], dtype=np.float32)
    if prod.shape == R.shape:
        print("max|R - obsm| =", float(np.abs(prod - R).max()))
    else:
        print("shape mismatch", prod.shape, R.shape)
    print("program_names equal:",
          list(A.uns["program_names"]) == rows)

    pd.DataFrame(members, columns=["program", "var_name", "symbol"]).to_csv(
        OUT / "norman_program_members.tsv", sep="\t", index=False)
    print("wrote", OUT / "norman_program_members.tsv")


if __name__ == "__main__":
    main()
