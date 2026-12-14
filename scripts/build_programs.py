"""Build linearly weighted Hallmark program activity matrices.

Notes:
- Uses linear mean of log-normalized gene expression so the four-arm additive
  null hypothesis remains exact in program space.
- Wessels raw features use Ensembl IDs and are mapped to HGNC symbols to match MSigDB.
- Computed fully in sparse format without densifying the expression matrix.
"""
import numpy as np, pandas as pd, anndata as ad
from pathlib import Path

OUT = Path("data/processed"); GMT = Path("data/raw/genesets/hallmark.gmt")
HGNC = Path("data/raw/genesets/hgnc_complete_set.txt")
MIN_DETECT, MIN_SIZE = 0.05, 10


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


def score(A, sets, e2s):
    X = A.X.astype(np.float32).tocsr()
    lib = np.asarray(X.sum(1)).ravel()
    Xn = X.multiply(1e4 / np.maximum(lib, 1)[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)

    # Map feature columns to HGNC symbols (pass through if var_names are already symbols)
    sym_cols = {}
    for i, v in enumerate(A.var_names):
        s = e2s.get(v, v)
        sym_cols.setdefault(s, []).append(i)

    det = np.asarray((Xn[A.obs.n_targets.values == 0] > 0).mean(0)).ravel()
    names, cols, used = [], [], {}
    for name, genes in sets.items():
        idx = sorted({i for g in genes for i in sym_cols.get(g, []) if det[i] >= MIN_DETECT})
        if len(idx) < MIN_SIZE:
            continue
        names.append(name); cols.append(np.asarray(Xn[:, idx].sum(1)).ravel() / len(idx))
        used[name] = sorted({e2s.get(A.var_names[i], A.var_names[i]) for i in idx})
    return pd.DataFrame(np.column_stack(cols), index=A.obs_names, columns=names), used


e2s = ensembl2symbol(); sets = read_gmt(GMT)
print(f"Hallmark programs: {len(sets)} | HGNC mappings: {len(e2s)}", flush=True)

for tag in ("norman", "wessels"):
    p = OUT / f"{tag}_four_arm.h5ad"
    A = ad.read_h5ad(p)
    R, used = score(A, sets, e2s)
    A.obsm["programs"] = R.values.astype(np.float32)
    A.uns["program_names"] = np.array(R.columns, dtype=object)
    A.write_h5ad(p, compression="gzip")
    print(f"{tag}: {A.n_obs} cells x {R.shape[1]} programs", flush=True)
