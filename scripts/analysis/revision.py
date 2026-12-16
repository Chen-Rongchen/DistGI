"""Core four-arm verification utilities: shared-arm whole-cell resampling with fixed technical-partition sizes."""
import os
from multiprocessing import get_context
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import calib_core as cc

BASE = Path("results/tables")
OUT = Path("results/tables_v2")
OUT.mkdir(exist_ok=True, parents=True)
TAGS = ("norman", "replogle", "wessels")
WORKERS = int(os.environ.get("DISTGI_WORKERS", 24))
B = 199999


def read(name, folder=BASE):
    return pd.read_csv(folder / (name + ".tsv"), sep="\t")


def save(frame, name):
    path = OUT / (name + ".tsv")
    temp = path.with_suffix(".tmp")
    frame.to_csv(temp, sep="\t", index=False)
    temp.replace(path)


def adjust(table):
    table = table.copy()
    for method in ("bh", "by"):
        table["q_" + method.upper()] = multipletests(table.p, method="fdr_" + method)[1]
    return table


def screen(tag):
    with h5py.File(f"data/processed/{tag}_four_arm.h5ad") as h:
        scores = h["obsm/programs"][:].astype(float)
        names = h["uns/program_names"].asstr()[:]
        obs = h["obs"]
        def column(key):
            x = obs[key]
            if isinstance(x, h5py.Group):
                return x["categories"].asstr()[:][x["codes"][:]]
            return x[:]

        if tag == "replogle":
            labels = column("arm_id")
            ids = obs["cell"].asstr()[:]
            meta = pd.read_csv("data/raw/replogle/GSM4367984_exp6.cell_identities.csv.gz",
                               index_col="cell_barcode")
            groups = meta.loc[ids, "gemgroup"].to_numpy()
            original = read("replogle_calibrated_B199999").rename(columns={"construct":"pair_id"})
            original["program"] = names[original.program]
        else:
            labels = column("targets")
            groups = column("gemgroup" if tag == "norman" else "lane")
            original = read("dispersion_calibrated_" + tag)
    pairs = []
    for c in original.pair_id.unique():
        if tag == "replogle":
            a, b = c[2:].split("|")
            a, b = "A:" + a, "B:" + b
        else:
            a, b = c.split("+")
        pairs.append((c, a, b, "NT"))
    return scores, labels, groups, names, pairs, original


def arm_indices(labels, pairs):
    return {k: np.flatnonzero(labels == k) for k in sorted({k for row in pairs for k in row})}


def contrast(values, index):
    ab, a, b, nt = index.T
    return values[ab] - values[a] - values[b] + values[nt]


def blocks(scores, labels, pairs, groups=None):
    idx = arm_indices(labels, pairs)
    keys = {k:i for i,k in enumerate(idx)}
    index = np.array([[keys[k] for k in row] for row in pairs])
    data = []
    arms = {}
    for k, ii in idx.items():
        x = scores[ii].astype(float)
        x -= x.mean(axis=0)
        arms[k] = (len(x), x, x*x)
        parts = [x] if groups is None else [x[groups[ii] == g] for g in np.unique(groups[ii])]
        data.append([np.column_stack((u, u*u)) for u in parts])
    scale = cc.null_scale(arms, pairs)
    shift = np.stack([scale[c] for c, *_ in pairs])
    value = contrast(np.stack([np.log(x.var(axis=0, ddof=1)) for n,x,_ in arms.values()]), index)
    return data, index, shift, value


def moments(parts, count, rng):
    """Uniform multinomial count draws match whole-row resampling; accumulate raw moments by partition."""
    p = parts[0].shape[1] // 2
    sums = np.zeros((count, p*2))
    total = 0
    for x in parts:
        n = len(x)
        total += n
        draws = rng.integers(n, size=(count,n), dtype=np.int32)
        draws += np.arange(count, dtype=np.int32)[:,None] * n
        weights = np.bincount(draws.ravel(), minlength=count*n).reshape(count,n)
        sums += weights.astype(float) @ x
    return np.log(np.maximum((sums[:,p:] - sums[:,:p]**2/total)/(total-1), 1e-300))


def boot_chunk(job):
    number, count, seed = job
    data, index, shift, value = FAMILY
    rng = np.random.default_rng([seed, number])
    logs = np.stack([moments(parts, count, rng) for parts in data])
    null = contrast(logs, index) + shift[:,None,:]
    return (np.abs(null) >= np.abs(value[:,None,:])).sum(axis=1)


def test(scores, labels, pairs, names, seed, groups=None):
    global FAMILY
    FAMILY = blocks(scores, labels, pairs, groups)
    jobs = [(i, min(250,B-i*250), seed) for i in range((B+249)//250)]
    with get_context("fork").Pool(WORKERS) as pool:
        k = sum(pool.imap_unordered(boot_chunk, jobs))
    df = pd.DataFrame(dict(pair_id=np.repeat([c for c,*_ in pairs],len(names)),
                           program=np.tile(names,len(pairs)), V=FAMILY[-1].ravel(),
                           K=k.ravel(), B=B, p=(1+k.ravel())/(B+1)))
    FAMILY = None
    return adjust(df)


if __name__ == "__main__":
    for i, tag in enumerate(TAGS):
        scores, labels, groups, names, pairs, original = screen(tag)
        print("Starting partition-stratified resampling:", tag, flush=True)
        result = test(scores, labels, pairs, names, 120150+i, groups)
        assert np.allclose(original.V_raw, result.V)
        save(result, tag + "_stratified")
        print(tag, (result.q_BH<=.05).sum(), (result.q_BY<=.05).sum(), flush=True)
