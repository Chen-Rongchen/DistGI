"""Complete-family null and 5% mixed-signal simulations (B = 199,999) with refitted constraints and shared whole-cell resampling."""
from multiprocessing import get_context
import time

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from revision import (OUT, B, TAGS, WORKERS, screen, arm_indices, contrast,
                      moments, blocks, save)

N_FAMILIES = 100


def family(rep):
    tag, source, labels, pairs, indices = NETWORK
    dest = OUT / "family_runs" / f"{tag}_{rep:03}.tsv"
    if dest.exists():
        return pd.read_csv(dest, sep="\t",keep_default_na=False,na_values=[""])
    rng = np.random.default_rng([15122026, TAGS.index(tag), rep])
    pseudo = np.empty_like(source)
    for ii in indices.values():
        pseudo[ii] = source[rng.choice(ii, len(ii))]
    data, index, shift, obs = blocks(pseudo, labels, pairs)
    # Multiplicative scaling shifts only the AB log-variance, which cancels in the refitted constrained null draws.
    mask = np.zeros_like(obs, dtype=bool)
    mask.flat[rng.choice(obs.size, round(.05*obs.size), replace=False)] = True
    perturb = rng.choice([-.5,.5], size=mask.sum())
    threshold = np.abs(obs[mask] + perturb)
    count = np.zeros_like(obs, dtype=int)
    mixed_count = np.zeros_like(threshold, dtype=int)
    for start in range(0, B, 400):
        size = min(B-start, 400)
        lv = np.stack([moments(parts, size, rng) for parts in data])
        z = np.abs(contrast(lv,index) + shift[:,None,:])
        count += (z >= np.abs(obs[:,None,:])).sum(axis=1)
        mixed_count += (z.transpose(0,2,1)[mask] >= threshold[:,None]).sum(axis=1)
    rows = []
    for model in ("null","mixed"):
        if model == "mixed":
            count[mask] = mixed_count
        p = (1+count)/(B+1)
        truth = mask if model == "mixed" else np.zeros_like(mask)
        null_p = p[~truth]
        r = dict(dataset=tag,rep=rep,model=model,B=B,tests=p.size,signals=int(truth.sum()))
        for cutoff in (.05,.01,.0005,.000215,.00002,.000005):
            r[f"fpr_{cutoff:g}"] = (null_p <= cutoff).mean()
        for m in ("BH","BY"):
            hit = multipletests(p.ravel(),method="fdr_"+m.lower())[0].reshape(p.shape)
            r[m+"_R"] = int(hit.sum())
            r[m+"_false"] = int(hit[~truth].sum())
            r[m+"_fdp"] = r[m+"_false"]/max(1,r[m+"_R"])
            if truth.any():
                r[m+"_power"] = hit[truth].mean()
        rows.append(r)
    result = pd.DataFrame(rows)
    tmp = dest.with_suffix(".tmp")
    result.to_csv(tmp, sep="\t", index=False)
    tmp.replace(dest)
    return result


def run():
    global NETWORK
    (OUT/"family_runs").mkdir(exist_ok=True)
    results = []
    for tag in TAGS:
        scores, labels, groups, names, pairs, original = screen(tag)
        idx = arm_indices(labels,pairs)
        for c,a,b,nt in pairs:
            target = scores[idx[a]].std(0)*scores[idx[b]].std(0)/scores[idx[nt]].std(0)
            x = scores[idx[c]]
            scores[idx[c]] = (x-x.mean(0))*(target/x.std(0))+x.mean(0)
        NETWORK = tag, scores, labels, pairs, idx
        start = time.monotonic()
        with get_context("fork").Pool(WORKERS) as pool:
            for i,frame in enumerate(pool.imap_unordered(family, range(N_FAMILIES)),1):
                results.append(frame)
                if i==1 or i%10==0:
                    print(tag,i,round(time.monotonic()-start,1),flush=True)
    data = pd.concat(results).sort_values(["dataset","model","rep"])
    save(data,"family_raw")
    grouped = data.groupby(["dataset","model"])
    means = grouped.mean(numeric_only=True).drop(columns="rep")
    se = grouped[means.columns].sem().add_suffix("_mcse")
    save(means.join(se).reset_index(),"family_summary")


if __name__ == "__main__":
    run()
