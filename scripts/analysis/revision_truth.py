"""Known-ground-truth shared-arm split simulations (1,000 networks) and control-versus-multiplicative reference sign comparisons."""
import sys
import numpy as np
import pandas as pd
from revision import TAGS, OUT, screen, arm_indices, read, save

SEED = 20261216
RUNS = 1000
HALF = 50
A, B = np.triu_indices(10, 1)
SIGNS = np.repeat([-1, 1], 5)
PAIR = (SIGNS[A] + SIGNS[B]) // 2


def simulate():
    rows = []
    for rep, seed in enumerate(np.random.SeedSequence(SEED).spawn(RUNS)):
        rng = np.random.default_rng(seed)
        # Split each arm once; all four scenarios share standardised draws so scaling variance shifts log-variances additively.
        cells = rng.normal(size=(56, 2*HALF))
        halves = rng.permuted(cells, axis=1).reshape(56, 2, HALF)
        err = np.log(halves.var(axis=2, ddof=1))
        single_err = err[1:11,0] - err[0,0]
        iv_err = err[11:] - err[1+A] - err[1+B] + err[0]
        for setting,shift,slope in [('zero_interaction',.2,0), ('buffering',.2,-.35),
                                    ('reinforcement',.2,.35), ('all_zero',0,0)]:
            single = np.sign(shift*SIGNS + single_err)
            group = (single[A]+single[B])/2
            iv = iv_err + slope*PAIR[:,None]
            for name,sign in ([('narrower',-1),('wider',1)] if shift else [('pooled',0)]):
                obs = group==sign if shift else group!=0
                hit = (iv[obs]*group[obs,None]<0).sum(axis=0)
                # True single-arm directions are undefined under all-zero shifts; each nonzero scenario has exactly 10 true pairs per concordant stratum.
                rows.append(dict(scenario=setting,stratum=name,replicate=rep,
                    single_abs=shift, true_IV=sign*slope, observed_n=obs.sum(),
                    shared_hits=hit[0], separate_hits=hit[1],
                    oracle_n=10 if shift else 0,
                    oracle_hits=(sign*iv[PAIR==sign,1]<0).sum() if shift else np.nan,
                    single_errors=(single!=SIGNS).sum() if shift else np.nan,
                    stratum_errors=(PAIR[obs]!=sign).sum() if shift else np.nan))
    return pd.DataFrame(rows)


def summary(raw):
    records = []
    for (setting,group), block in raw.groupby(['scenario','stratum'],sort=False):
        row = dict(scenario=setting,stratum=group,runs=len(block),cells_per_half=HALF,
                   single_abs=block.single_abs.iloc[0],true_IV=block.true_IV.iloc[0],
                   observed_pairs=block.observed_n.sum(),empty_networks=(block.observed_n==0).sum())
        # Ratio-estimator linearised influence contributions across independent networks, including empty strata.
        def record(key,value,influence):
            row[key] = value
            row[key+'_mcse'] = influence.std(ddof=1)/np.sqrt(len(block))
            return value, influence

        def fraction(key,num,den):
            value = num.sum()/den.sum()
            return record(key,value,(num-value*den)/den.mean())

        c,ic = fraction('coupled',block.shared_hits,block.observed_n)
        d,id_ = fraction('decoupled',block.separate_hits,block.observed_n)
        record('separate_minus_shared',d-c,id_-ic)
        if setting!='all_zero':
            o,io = fraction('oracle',block.oracle_hits,block.oracle_n)
            record('separate_minus_oracle',d-o,id_-io)
            fraction('single_sign_error',block.single_errors,pd.Series(10,index=block.index))
            fraction('stratum_contamination',block.stratum_errors,block.observed_n)
        records.append(row)
    return pd.DataFrame(records)


def reference():
    frames = []
    keys = ['pair_id','program']
    selected = read('concordant_candidates',OUT).query('BY_four')[keys]
    for tag in TAGS:
        x,labels,_,names,pairs,_ = screen(tag)
        lv = {k:np.log(x[ii].var(axis=0,ddof=1)) for k,ii in arm_indices(labels,pairs).items()}
        scores = pd.concat([pd.DataFrame(dict(pair_id=d,program=names,control=lv[d]-lv[n],
                       S_A=lv[a]-lv[n],S_B=lv[b]-lv[n])) for d,a,b,n in pairs])
        t = read(tag+'_records',OUT)[['dataset',*keys,'V_raw']].merge(scores,on=keys,validate='1:1')
        np.testing.assert_allclose(t.control-t.S_A-t.S_B,t.V_raw,atol=1e-12,rtol=0)
        t['opposite'] = t.control*t.V_raw < 0
        t['BY_four'] = (tag=='norman') & t.set_index(keys).index.isin(selected.set_index(keys).index)
        print(tag,len(t),t.opposite.sum(),t.control.corr(t.V_raw,method='spearman'))
        frames.append(t)
    full = pd.concat(frames,ignore_index=True)
    print(full.query('BY_four and V_raw<0 and S_A>0 and S_B>0').shape[0])
    save(full,'reference_signs')


if __name__=='__main__':
    if '--reference' in sys.argv:
        reference()
    raw = simulate()
    table = summary(raw)
    save(raw,'truth_networks')
    save(table,'TableS4_truth')
    print(table.round(4).to_string(index=False))
