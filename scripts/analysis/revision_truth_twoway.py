"""Pool each direction across the same 1,000 networks, then average equally."""
import numpy as np
import pandas as pd
from revision_truth import A, B, PAIR, SIGNS, SEED, RUNS, HALF
from revision_twoway import save, baseline, compare, OUT


def simulate():
    rows = []
    for rep, seed in enumerate(np.random.SeedSequence(SEED).spawn(RUNS)):
        rng = np.random.default_rng(seed)
        cells = rng.normal(size=(56, 2*HALF))
        halves = rng.permuted(cells,axis=1).reshape(56,2,HALF)
        e = np.log(halves.var(axis=2,ddof=1))
        error = e[11:]-e[1+A]-e[1+B]+e[0]
        for name,shift,slope in [('zero_interaction',.2,0),('buffering',.2,-.35),
                                 ('reinforcement',.2,.35),('all_zero',0,0)]:
            iv = error + slope*PAIR[:,None]
            for h in (0,1):
                single = np.sign(shift*SIGNS + (e[1:11,h]-e[0,h]))
                group = (single[A]+single[B])/2
                for label,sign in ([('narrower',-1),('wider',1)] if shift else [('pooled',0)]):
                    use = group==sign if shift else group!=0
                    hits = (iv[use]*group[use,None]<0).sum(axis=0)
                    rows.append(dict(scenario=name,stratum=label,replicate=rep,group_half=h+1,
                        single_abs=shift,true_IV=sign*slope,observed_n=use.sum(),
                        shared_hits=hits[h], separate_hits=hits[1-h],
                        oracle_n=10 if shift else 0,
                        oracle_hits=(sign*iv[PAIR==sign,1-h]<0).sum() if shift else np.nan,
                        single_errors=(single!=SIGNS).sum() if shift else np.nan,
                        stratum_errors=(PAIR[use]!=sign).sum() if shift else np.nan))
    return pd.DataFrame(rows)


def summarise(name, label, block):
    # Align directions by network. Empty strata contribute zero to both counts.
    data = block.sort_values(["replicate","group_half"])
    def matrix(k):
        return data[k].to_numpy().reshape(RUNS,2)
    n = matrix('observed_n')
    row = dict(scenario=name,stratum=label,runs=RUNS,cells_per_half=HALF,
               single_abs=data.single_abs.iloc[0],true_IV=data.true_IV.iloc[0] if label!='pooled' or
               name in ('zero_interaction','all_zero') else np.nan, observed_pairs=n.sum(),
               empty_networks=(n.sum(1)==0).sum())

    def record(key, value, influence):
        row[key] = value
        row[key+'_mcse'] = influence.std(ddof=1)/np.sqrt(RUNS)
        return value,influence

    def ratio(key,num,den):
        y = matrix(num)
        f = y.sum(axis=0)/den.sum(axis=0)
        influence = (y-den*f)/den.mean(axis=0)
        return record(key,f.mean(),influence.mean(axis=1))

    c,ic = ratio('shared','shared_hits',n)
    s,isplit = ratio('split','separate_hits',n)
    record('split_minus_shared',s-c,isplit-ic)
    if name!='all_zero':
        o,io = ratio('oracle','oracle_hits',matrix('oracle_n'))
        record('split_minus_oracle',s-o,isplit-io)
        ratio('single_sign_error','single_errors',np.full_like(n,10))
        ratio('stratum_contamination','stratum_errors',n)
    return row


if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    raw = simulate()
    old = baseline('truth_networks')
    keys = ["scenario","stratum","replicate"]
    compare(raw.query('group_half==1'),old,keys,list(old.columns[3:]))
    save(raw,'truth_networks')
    results = []
    for name,block in raw.groupby("scenario",sort=False):
        if name!='all_zero':
            for label,g in block.groupby("stratum",sort=False):
                results.append(summarise(name,label,g))
            block = block.groupby(["replicate","group_half"],as_index=False).agg(
                observed_n=("observed_n","sum"),shared_hits=("shared_hits","sum"),
                separate_hits=("separate_hits","sum"),oracle_n=("oracle_n","sum"),
                oracle_hits=("oracle_hits","sum"),single_errors=("single_errors","first"),
                stratum_errors=("stratum_errors","sum"),single_abs=("single_abs","first"),
                true_IV=("true_IV","first"))
        results.append(summarise(name,"pooled",block))
    table = pd.DataFrame(results)
    save(table,"TableS4_truth")
    print(table.round(6).to_string(index=False))
