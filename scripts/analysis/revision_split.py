"""Sensitivity verification of paired sample splitting under partition-balanced splits and square-root scores."""
from multiprocessing import get_context

import numpy as np
import pandas as pd
from revision import screen, arm_indices, save, WORKERS, test
from revision_checks import alternate


def split(rep):
    rng = np.random.default_rng([122026,rep])
    tag, data, groups, indices, pairs = INPUTS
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
        # Randomly assign unmatched cells from odd-sized partitions to keep both halves equal in total size.
        rng.shuffle(odd)
        h = len(odd)//2
        halves[key] = (left+odd[:h],right+odd[h:2*h])
    rows = []
    for score,x in data.items():
        lv = {k:np.array([np.log(x[ii].var(0,ddof=1)) for ii in both]) for k,both in halves.items()}
        sa = np.stack([lv[a][0]-lv[nt][0] for c,a,b,nt in pairs])
        sb = np.stack([lv[b][0]-lv[nt][0] for c,a,b,nt in pairs])
        est = np.stack([lv[c]-lv[a]-lv[b]+lv[nt] for c,a,b,nt in pairs],axis=1)
        for stat,sign in (("narrow",1),("wide",-1)):
            use = (sa*sign<0)&(sb*sign<0)
            coupled, decoupled = (est[:,use]*sign>0).mean(1)
            rows.append(dict(dataset=tag,score=score,rep=rep,stat=stat,coupled=coupled,
                             decoupled=decoupled,difference=decoupled-coupled,n_pairs=len(pairs)))
    return rows


if __name__=="__main__":
    rows = []
    for tag in ("norman","wessels","replogle"):
        x,labels,part,names,pairs,t = screen(tag)
        ii = arm_indices(labels,pairs)
        alt,_ = alternate(tag,labels,names,x)
        matrices = {"log":x,"sqrt":alt}
        if tag=="norman":
            extra = alternate(tag,labels,names,x,extra=True)
            for i,(name,score) in enumerate(extra.items()):
                tbl = test(score,labels,pairs,names,151230+i)
                save(tbl,tag+"_"+name)
                print(name,(tbl.q_BH<=.05).sum(),(tbl.q_BY<=.05).sum(),flush=True)
            matrices.update(extra)
        pairs = [row for row in pairs if min(len(ii[k]) for k in row)>=40]
        INPUTS = tag,matrices,part,arm_indices(labels,pairs),pairs
        with get_context("fork").Pool(min(WORKERS,8)) as pool:
            for batch in pool.imap(split,range(100)):
                rows.extend(batch)
    raw = pd.DataFrame(rows)
    save(raw,"blocked_split_raw")
    summary = raw.groupby(["dataset","score","stat","n_pairs"]).difference.agg(
        median="median",lo=lambda v:v.quantile(.025),hi=lambda v:v.quantile(.975),
        negative=lambda v:(v<0).mean()).reset_index()
    save(summary,"blocked_split")
    print(summary.round(4).to_string(index=False))
