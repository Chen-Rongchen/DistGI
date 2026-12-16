"""Evaluate 20 multinomial and 20 multivariate-hypergeometric UMI thinning replicates on Norman with fixed membership and high-depth cells."""
from multiprocessing import get_context

import anndata as ad
import numpy as np
import pandas as pd

import run_norman_depth_sensitivity_v2 as depth
from revision import read, save, screen, arm_indices, test, WORKERS, OUT


def thin(job):
    method, rep = job
    rng = np.random.default_rng(20261213 + rep)
    # Reuse frozen estimates and calibrated tests from the representative first multinomial draw.
    x = COUNTS.copy()
    target = depth.TARGET_UMI
    for i, n in enumerate(TOTAL):
        start, end = x.indptr[i:i+2]
        counts = x.data[start:end]
        # Collapse non-member genes into a single residual category to preserve full-library sampling probabilities.
        pop = np.append(counts, n-counts.sum())
        if method == "hypergeometric":
            draw = rng.multivariate_hypergeometric(pop, target)
        else:
            draw = rng.multinomial(target, pop/n)
        counts[:] = draw[:-1]
    y = x.astype(np.float64)
    y.data = np.log1p(y.data * (1e4 / target))
    scores = (y @ SCORER.T).toarray()
    variances = {k:scores[ii].var(0, ddof=1) for k,ii in INDEX.items()}
    effects = np.stack([np.log(variances[c]*variances[nt]/(variances[a]*variances[b]))
                        for c,a,b,nt in PAIRS])
    return method, rep, effects.ravel(), variances, scores if rep == 0 else None


def main():
    global COUNTS, TOTAL, SCORER, INDEX, PAIRS
    data = ad.read_h5ad("data/processed/norman_four_arm.h5ad")
    members = depth.load_members(data, {})
    genes = np.unique(np.concatenate(list(members.values())))
    scores, labels, _, names, rows, original = screen("norman")
    assert list(members) == list(names)
    SCORER = depth.build_scorer(members, genes, data.n_vars, names)
    lib = np.asarray(data.X.sum(axis=1)).ravel().astype(np.int64)
    keep = lib >= depth.TARGET_UMI
    COUNTS = data.X[keep][:,genes].tocsr().astype(np.int64)
    TOTAL = lib[keep]
    del data
    base = read("norman_depth_sensitivity_calibrated",OUT)
    PAIRS = [p for p in rows if p[0] in set(base.pair)]
    assert base.pair.tolist() == np.repeat([p[0] for p in PAIRS],len(names)).tolist()
    assert base.program.tolist() == np.tile(names,len(PAIRS)).tolist()
    selected = labels[keep]
    INDEX = arm_indices(selected, PAIRS)
    orig_idx = arm_indices(labels, PAIRS)
    sub = scores[keep]
    full_var = {k:scores[ii].var(0,ddof=1) for k,ii in orig_idx.items()}
    sub_var = {k:sub[ii].var(0,ddof=1) for k,ii in INDEX.items()}
    corrected = read("norman_depth_variance_ratios",OUT)
    save(corrected,"norman_depth_variance_ratios")
    matrix = corrected.pivot(index="arm",columns="program",values="k_thin_over_sub")[names]
    def arm_key(k):
        if k == "NT":
            return k
        return "AB:"+k.replace("+","_") if "+" in k else "S:"+k
    observed = corrected.pivot(index="arm",columns="program",values="k_sub_over_full")[names]
    for k in INDEX:
        assert np.allclose(observed.loc[arm_key(k)],sub_var[k]/full_var[k],atol=2e-5)
    first = {k:matrix.loc[arm_key(k)].values * sub_var[k] for k in INDEX}
    by_arm = {"NT":["NT"],"Single":[k for k in INDEX if k!="NT" and "+" not in k],
              "Double":[k for k in INDEX if "+" in k]}
    records = base[["pair","program","V_orig_full","V_sub"]].copy()
    summaries = []
    def record(method,rep,v,var):
        records[f"{method}_{rep:02}"] = v
        delta = v - base.V_sub
        row = dict(method=method,rep=rep,seed=20261213+rep,median_shift=delta.median(),
                   agreement=(v*base.V_orig_full>0).mean(),agreement_subset=(v*base.V_sub>0).mean(),
                   median_abs_shift=delta.abs().median())
        for kind,keys in by_arm.items():
            row[kind] = np.median([var[k]/sub_var[k] for k in keys])
        summaries.append(row)
    record("multinomial",0,base.V_thin,first)
    jobs = [("hypergeometric",r) for r in range(20)] + [("multinomial",r) for r in range(1,20)]
    with get_context("fork").Pool(min(WORKERS,20)) as pool:
        for method,rep,v,var,first_score in pool.imap(thin,jobs):
            record(method,rep,v,var)
            if first_score is not None:
                hyper = first_score
                ratios = np.stack([var[k]/sub_var[k] for k in INDEX])
                save(pd.DataFrame(dict(arm=np.repeat([arm_key(k) for k in INDEX],len(names)),
                                       program=np.tile(names,len(INDEX)),ratio=ratios.ravel())),
                     "hyper_arm_ratios")
            print(method,rep,flush=True)
    save(records,"depth_effects")
    save(pd.DataFrame(summaries),"depth_repeats")
    ref = test(hyper, selected, PAIRS, names, 120180)
    assert np.allclose(ref.V,records.hypergeometric_00)
    for col in ["V","p","q_BH","q_BY"]:
        base[col.replace("_","")+"_hyper"] = ref[col]
    for adj in ["BH","BY"]:
        for suffix,cols in [("three",["sub","thin"]),("four",["sub","thin","hyper"])]:
            flag = base[f"q{adj}_orig_full"]<=.05
            for col in cols:
                flag &= (base[f"q{adj}_{col}"]<=.05) & (base.V_orig_full*base["V_"+col]>0)
            base[adj+"_"+suffix] = flag
            print(adj,suffix,flag.sum())
    for method in ["multinomial","hypergeometric"]:
        effects = records.filter(regex="^"+method+"_")
        base[method+"_same_sign_fraction"] = (effects.mul(base.V_orig_full,axis=0)>0).mean(axis=1)
    save(base,"depth_discoveries")
    save(base[base.BH_three],"depth_candidates")


if __name__ == "__main__":
    main()
