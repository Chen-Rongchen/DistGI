"""Build raw Replogle 2020 exp6 (cholesterol/DNA repair) AnnData and inspect perturbation labels.

Verified dataset properties:
- GSM4367984_exp6: K562 CRISPRi cholesterol biosynthesis x DNA repair panel.
- Single and dual perturbations reside in the same 10x library (exp6), avoiding cross-experiment matching.
- Guide assignments are stored in cell_identities.csv.gz.
"""
import numpy as np
import pandas as pd
import scipy.io as sio
from anndata import AnnData
from pathlib import Path

RAW = Path("data/raw/replogle")
OUT = Path("data/processed")
P = "GSM4367984_exp6."

print("Loading features / barcodes...", flush=True)
feat = pd.read_csv(RAW / f"{P}features.tsv.gz", header=None, sep="\t")
bc = pd.read_csv(RAW / f"{P}barcodes.tsv.gz", header=None)[0].astype(str).values
ident = pd.read_csv(RAW / f"{P}cell_identities.csv.gz")
print(f"  features={len(feat)} barcodes={len(bc)} identities={len(ident)}")
print(f"  identities columns: {list(ident.columns)}")
print(f"  ident head(2):\n{ident.head(2).to_string()}")

print("Loading count matrix (908 MB, may take a few minutes)...", flush=True)
X = sio.mmread(RAW / f"{P}matrix.mtx.gz").T.tocsr()
print(f"  matrix {X.shape} nnz {X.nnz}", flush=True)
assert X.shape == (len(bc), len(feat)), (X.shape, len(bc), len(feat))

# Inspect candidate guide/gene columns from the identity table
gcols = [c for c in ident.columns if "guide" in c.lower() or "gene" in c.lower()]
print(f"  candidate guide columns: {gcols}", flush=True)
for c in gcols:
    vc = ident[c].astype(str).value_counts()
    print(f"    {c}: {ident[c].nunique()} unique values; top 5={list(vc.index[:5])}", flush=True)

ad = AnnData(X=X, obs=pd.DataFrame(index=pd.Index(bc, name="cell")),
             var=pd.DataFrame({"id": feat[0].astype(str).values,
                               "symbol": feat[1].astype(str).values
                               if feat.shape[1] > 1 else feat[0].astype(str).values},
                              index=feat[0].astype(str).values))
ad.obs["n_counts"] = np.asarray(ad.X.sum(1)).ravel()
ad.obs["n_genes"] = np.asarray((ad.X > 0).sum(1)).ravel()
ad.write_h5ad(OUT / "replogle_exp6_raw.h5ad", compression="gzip")
print(f"\nWrote {OUT / 'replogle_exp6_raw.h5ad'}", flush=True)