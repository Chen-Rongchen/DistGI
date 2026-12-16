"""Rebuild both pairings with the original random streams using pixi run twoway."""
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

import q6_null_shared as q
from revision import screen, arm_indices
from revision_checks import alternate
from run_matched_downsampling_v2 import arm_keys, build_index
from run_nt_counterfactual import CONDITIONS

OUT = Path("results/tables_v23")
BASE = Path("results/tables_v2")


def save(df, name):
    df.to_csv(OUT / (name + ".tsv"), sep="\t", index=False)


def baseline(name):
    folder = Path("results/tables/_stage2") if name == "nt_counterfactual_repeats" else BASE
    return pd.read_csv(folder / (name + ".tsv"), sep="\t")


def compare(new, old, keys, columns):
    # Check the H1 results against the original partitions.
    x = new.set_index(keys).sort_index()
    y = old.set_index(keys).sort_index()
    pd.testing.assert_index_equal(x.index, y.index)
    np.testing.assert_allclose(x[columns], y[columns], atol=1e-12, rtol=0)


def pair_rates(first, second):
    a, b, v = first
    c, d, w = second
    for stat, sign in (("narrow", 1), ("wide", -1)):
        masks = [(x*sign < 0) & (y*sign < 0) for x, y in [(a,b),(c,d)]]
        f11, f12, f21, f22 = [(value[m]*sign > 0).mean() for m in masks for value in (v,w)]
        shared = (f11 + f22) / 2
        split = (f12 + f21) / 2
        yield dict(stat=stat, n1=masks[0].sum(), n2=masks[1].sum(),
                   F11=f11, F12=f12, F21=f21, F22=f22,
                   coupled=shared, decoupled=split, difference=split-shared)


def eligible(labels, minimum):
    n = Counter(labels)
    return [tuple(pair.split("+")) for pair in sorted(n) if "+" in pair
            and min(n[k] for k in ("NT",pair,*pair.split("+"))) >= minimum]


def main_splits():
    rng = np.random.default_rng(20261211)
    rows, details = [], []
    cand = baseline("candidate_splits")
    for tag in ("wessels", "norman"):
        scores, labels, _, programs, *_ = screen(tag)
        # Advance the shared q6 stream through the null indices without recomputing the statistics.
        full = sorted(eligible(labels,20))
        sizes = [len(ii) for ii in build_index(labels,full).values()]
        for _ in range(2000):
            for n in sizes:
                rng.integers(0,n,n)
        pairs = sorted(eligible(labels,40))
        idx = build_index(labels,pairs)
        if tag == "norman":
            ids = [q.ab_name(*pair) for pair in pairs]
            loc = ([ids.index(p) for p in cand.pair_id], [list(programs).index(p) for p in cand.program])
        for rep in range(100):
            first, second = [q.split_contrasts(scores,h,pairs) for h in q.half_splits(rng,idx,idx)]
            assert np.isfinite([first,second]).all()
            for s in pair_rates(first,second):
                s["stat"] += "_frac"
                rows.append(dict(dataset=tag,rep=rep,analysis="split",**s))
            if tag == "norman":
                a,b,v = (t[loc] for t in first)
                c,d,w = (t[loc] for t in second)
                wide1, wide2 = (a>0)&(b>0), (c>0)&(d>0)
                details.append(cand[["pair_id","program"]].assign(rep=rep,S_A_first=a,S_B_first=b,
                    IV_first=v,IV_second=w,wide_first=wide1,match_first=v*cand.V_raw>0,
                    match_second=w*cand.V_raw>0,wide_first_negative_second=wide1&(w<0),
                    S_A_second=c,S_B_second=d,wide_second=wide2,wide_second_negative_first=wide2&(v<0)))
    df = pd.DataFrame(rows)
    compare(df,baseline("paired_raw").query("analysis=='split'").rename(columns={"coupled":"F11","decoupled":"F12"}),
            ["dataset","rep","stat"],["F11","F12"])
    raw = pd.concat(details,ignore_index=True)
    compare(raw, baseline("candidate_splits_raw"),["pair_id","program","rep"],["S_A_first","S_B_first","IV_first","IV_second"])
    save(raw,"candidate_splits_raw")
    rev = raw.groupby(["pair_id","program"]).agg(wide_second=("wide_second","sum"),
            wide_second_negative_first=("wide_second_negative_first","sum"),median_IV_first=("IV_first","median"))
    result = cand.join(rev,on=["pair_id","program"])
    print(result.query("V_raw<0 & S_A>0 & S_B>0").filter(regex="wide").sum())
    save(result,"candidate_splits")
    return df


def blocked():
    rows = []
    for tag in ("norman","wessels","replogle"):
        scores, labels, groups, names, pairs, _ = screen(tag)
        extra = {"log":scores, "sqrt":alternate(tag,labels,names,scores)[0]}
        if tag=="norman":
            extra.update(alternate(tag,labels,names,scores,extra=True))
        n = Counter(labels)
        pairs = [p for p in pairs if min(n[k] for k in p)>=40]
        idx = arm_indices(labels,pairs)
        for rep in range(100):
            halves = partition(idx,groups,rep)
            for score,x in extra.items():
                lv = {k:np.array([np.log(x[ii].var(0,ddof=1)) for ii in both]) for k,both in halves.items()}
                sa = np.stack([lv[a]-lv[nt] for c,a,b,nt in pairs],axis=1)
                sb = np.stack([lv[b]-lv[nt] for c,a,b,nt in pairs],axis=1)
                iv = np.stack([lv[c]-lv[a]-lv[b]+lv[nt] for c,a,b,nt in pairs],axis=1)
                assert np.isfinite([sa,sb,iv]).all()
                for s in pair_rates(*zip(sa,sb,iv)):
                    rows.append(dict(dataset=tag,score=score,rep=rep,n_pairs=len(pairs),**s))
    df = pd.DataFrame(rows)
    compare(df,baseline("blocked_split_raw").rename(columns={"coupled":"F11","decoupled":"F12"}),
            ["dataset","score","rep","stat"],["F11","F12"])
    save(df,"blocked_split_raw")
    summarise(df,["dataset","score","stat","n_pairs"],"blocked_split")


def capped():
    scores, labels, *_ = screen("norman")
    pairs = sorted(eligible(labels,40))
    idx = build_index(labels,pairs)
    rng = np.random.default_rng(20261211)
    rows = []
    for rep in range(100):
        perms = {k:rng.permutation(idx[k]) for k in arm_keys(pairs)}
        for condition, caps in CONDITIONS.items():
            halves = {}, {}
            for key,p in perms.items():
                cap = caps[0 if key=="NT" else 1]
                half = len(p)//2
                h = min(half,cap//2) if cap else half
                halves[0][key], halves[1][key] = p[:h], p[half:half+h]
            estimates = [q.split_contrasts(scores,h,pairs) for h in halves]
            assert np.isfinite(estimates).all()
            for s in pair_rates(*estimates):
                rows.append(dict(dataset="norman",rep=rep,condition=condition,**s))
    raw = pd.DataFrame(rows)
    save(raw,"cap_directions")
    tables = []
    for method, col in [("coupled","F11"),("decoupled","F12")]:
        tbl = raw.pivot(index=["dataset","rep","condition"],columns="stat",values=method).add_suffix("_frac").reset_index()
        original = raw.pivot(index=["rep","condition"],columns="stat",values=col).add_suffix("_frac").reset_index()
        compare(original,baseline("nt_counterfactual_repeats").query("kind==@method"),
                ["rep","condition"],["wide_frac","narrow_frac"])
        tables.append(tbl.assign(kind=method))
    save(pd.concat(tables),"nt_counterfactual_repeats")
    x = raw.set_index(["dataset","rep","stat","condition"])[["coupled","decoupled"]].unstack("condition")
    g = sum(weight*x.xs(k,axis=1,level=1) for k,weight in
            [("all_capped",1),("nt_capped",-1),("other_capped",-1),("full",1)]).reset_index()
    g["stat"] += "_frac"
    return g.assign(analysis="gamma",difference=g.coupled-g.decoupled)


def summarise(df, keys, name):
    summary = df.groupby(keys).difference.agg(median="median",lo=lambda v:v.quantile(.025),
        hi=lambda v:v.quantile(.975),negative=lambda v:(v<0).mean(),n="size").reset_index()
    save(summary,name)
    print(summary.round(5).to_string(index=False),flush=True)


def partition(indices, groups, rep):
    rng = np.random.default_rng([122026,rep])
    halves = {}
    for key,ii in indices.items():
        left, right, odd = [],[],[]
        for g in np.unique(groups[ii]):
            u = rng.permutation(ii[groups[ii]==g])
            n = len(u)//2
            left.extend(u[:n])
            right.extend(u[n:2*n])
            if len(u)%2:
                odd.append(u[-1])
        # Randomly assign odd partition remainders to keep both halves equal.
        rng.shuffle(odd)
        h = len(odd)//2
        halves[key] = (left+odd[:h],right+odd[h:2*h])
    return halves


if __name__ == "__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    main = main_splits()
    save(main,"paired_directions")
    raw = pd.concat([main[["dataset","rep","stat","coupled","decoupled","analysis","difference"]],capped()])
    save(raw,"paired_raw")
    summarise(raw,["analysis","dataset","stat"],"paired")
    blocked()
