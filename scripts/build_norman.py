"""Build Norman four-arm AnnData from mtx, barcodes, genes, and per-cell perturbation labels."""
import numpy as np, pandas as pd, scipy.io as sio
from anndata import AnnData
from pathlib import Path

RAW = Path("data/raw/norman"); OUT = Path("data/processed"); OUT.mkdir(exist_ok=True, parents=True)

print("Loading count matrix...", flush=True)
X = sio.mmread(RAW / "matrix.mtx.gz").T.tocsr()   # genes x cells -> cells x genes
print("  shape", X.shape, "nnz", X.nnz, flush=True)

barcodes = pd.read_csv(RAW / "barcodes.tsv.gz", header=None)[0].values
genes = pd.read_csv(RAW / "genes.tsv.gz", header=None, sep="\t")
genes.columns = ["ensembl", "symbol"]
assert X.shape == (len(barcodes), len(genes))

print("Loading perturbation labels...", flush=True)
ident = pd.read_csv(RAW / "cell_identities.csv.gz")
ident = ident[(ident.good_coverage == True) & (ident.number_of_cells == 1)].copy()
ident["key"] = ident.guide_identity.str.split("__", n=1).str[0].map(
    lambda s: "+".join(sorted({g for g in s.split("_") if not g.startswith("NegCtrl")})) or "NT")

label_of = dict(zip(ident.cell_barcode, ident.key))
keep = np.array([b in label_of for b in barcodes])
print(f"  cells {len(barcodes)} -> retained {keep.sum()}", flush=True)

obs = pd.DataFrame(index=barcodes[keep])
obs["targets"] = pd.Categorical([label_of[b] for b in barcodes[keep]])
obs["n_targets"] = obs.targets.map(lambda s: 0 if s == "NT" else s.count("+") + 1).astype("int8")
obs["gemgroup"] = ident.set_index("cell_barcode").loc[barcodes[keep], "gemgroup"].values

ad = AnnData(X=X[keep], obs=obs,
             var=pd.DataFrame(genes.values, index=genes.symbol.values, columns=genes.columns))
ad.obs["n_counts"] = np.asarray(ad.X.sum(1)).ravel()
ad.obs["n_genes"] = np.asarray((ad.X > 0).sum(1)).ravel()

print(ad, flush=True)
print("\nArm distribution:\n", ad.obs.n_targets.value_counts().sort_index(), flush=True)
ad.write_h5ad(OUT / "norman_four_arm.h5ad", compression="gzip")
print("Wrote", OUT / "norman_four_arm.h5ad", flush=True)
