"""Build Wessels four-arm AnnData.

Verified dataset properties:
1. GEXGDO{n} maps one-to-one to metadata lane L{n} with 100% barcode overlap.
2. GenePair uses underscore delimiters (e.g., DOT1L_INTS1), with NT denoting
   non-targeting controls; Guide.Class labels Single/Dual/NT perturbations.
"""
import numpy as np, pandas as pd, scipy.io as sio, scipy.sparse as sp
from anndata import AnnData
from pathlib import Path

RAW = Path("data/raw/wessels/extracted"); OUT = Path("data/processed")
P = "THP1-CaRPool-seq_and_HEK293FTstabRNA."
LANE_OF = {"GEXGDO1": "L1", "GEXGDO2": "L2", "GEXGDO3": "L3", "GEXGDO4": "L4"}
CLASS_N = {"NT": 0, "Single": 1, "Dual": 2}

meta = pd.read_csv("data/raw/wessels/metadata.tsv.gz", sep="\t", index_col=0)
# Strip the index name (which contains an underscore) before splitting barcodes into lane and sequence
meta = meta.rename_axis(None)
meta[["lane", "bc"]] = meta.index.to_series().str.split("_", n=1, expand=True)

blocks, bcs, genes, dropped = [], [], None, 0
for gex, L in LANE_OF.items():
    Xi = sio.mmread(RAW / f"{P}{gex}.matrix.mtx.gz").T.tocsr()
    bc = pd.read_csv(RAW / f"{P}{gex}.barcodes.tsv.gz", header=None)[0].astype(str).values
    if genes is None:
        genes = pd.read_csv(RAW / f"{P}{gex}.features.tsv.gz", header=None, sep="\t")[0].astype(str).values
    assert Xi.shape[1] == len(genes)
    keep = np.isin(bc, meta.loc[meta.lane == L, "bc"].values)
    dropped += int((~keep).sum())
    blocks.append(Xi[keep]); bcs.append(np.array([f"{L}_{b}" for b in bc[keep]]))
    print(f"  {gex}->{L}: {Xi.shape[0]} -> {keep.sum()}", flush=True)

X = sp.vstack(blocks, format="csr"); index = np.concatenate(bcs)
print("Merged", X.shape, "nnz", X.nnz, "| dropped (missing in metadata)", dropped, flush=True)

sub = meta.reindex(index)
assert sub["GenePair"].notna().all()

# GenePair is underscore-delimited with NT as non-targeting; validate target counts against Guide.Class.
genes_of = sub["GenePair"].str.split("_").map(lambda gs: {g for g in gs if g != "NT"})
n_expect = sub["Guide.Class"].map(CLASS_N)
assert (genes_of.map(len) == n_expect).all(), "Target count mismatch with Guide.Class"
targets = genes_of.map(lambda s: "+".join(sorted(s)) or "NT")

obs = pd.DataFrame(index=pd.Index(index, name="cell"))
obs["targets"] = pd.Categorical(targets.values)
obs["n_targets"] = n_expect.astype("int8").values
obs["lane"] = sub["lane"].values
obs["HTO"] = sub["HTO"].values
obs["GuideClass"] = sub["Guide.Class"].values

ad = AnnData(X=X, obs=obs, var=pd.DataFrame({"id": genes}, index=genes))
ad.obs["n_counts"] = np.asarray(ad.X.sum(1)).ravel()
ad.obs["n_genes"] = np.asarray((ad.X > 0).sum(1)).ravel()

print(ad, flush=True)
print("\nArm distribution:\n", ad.obs.n_targets.value_counts().sort_index(), flush=True)
print("Dual-target conditions:", ad.obs.loc[ad.obs.n_targets == 2, "targets"].nunique(), flush=True)
print("Single-target conditions:", ad.obs.loc[ad.obs.n_targets == 1, "targets"].nunique(), flush=True)
ad.write_h5ad(OUT / "wessels_four_arm.h5ad", compression="gzip")
print("Wrote", OUT / "wessels_four_arm.h5ad", flush=True)
