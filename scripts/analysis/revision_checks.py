"""Technical-partition sensitivity, alternative scoring, pointwise bootstrap intervals, and paired split/capping differences."""
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from revision import (TAGS, OUT, read, save, test, screen, arm_indices, contrast, adjust)
from freeze_norman_program_members import read_gmt, GMT, HGNC


def paired():
    nt = read("_stage2/nt_counterfactual_repeats")
    split = read("q6_null_shared")
    frames = []
    for stat in ["narrow_frac","wide_frac"]:
        x = nt.pivot(index=["rep","kind"],columns="condition",values=stat)
        g = (x.all_capped-x.nt_capped-x.other_capped+x.full).unstack()
        g["difference"] = g.coupled-g.decoupled
        frames.append(g.assign(dataset="norman",stat=stat,analysis="gamma"))
        for tag in ["norman","wessels"]:
            z = split[(split.dataset==tag)&split.scheme.isin(["half_coupled","half_decoupled"])]
            z = z.pivot(index="rep",columns="scheme",values=stat)
            z.columns = z.columns.str.replace("half_","")
            z["difference"] = z.decoupled-z.coupled
            frames.append(z.assign(dataset=tag,stat=stat,analysis="split"))
    raw = pd.concat(frames).reset_index()
    save(raw,"paired_raw")
    summary = raw.groupby(["analysis","dataset","stat"]).difference.agg(
        median="median",lo=lambda s:s.quantile(.025),hi=lambda s:s.quantile(.975),
        negative=lambda s:(s<0).mean(),n="size").reset_index()
    save(summary,"paired")


def alternate(tag,labels,names,ref,extra=False):
    adata = ad.read_h5ad(f"data/processed/{tag}_four_arm.h5ad")
    genes = read_gmt(GMT)
    hg = pd.read_csv(HGNC,sep="\t",usecols=["symbol","ensembl_gene_id"],low_memory=False)
    mapping = hg.dropna().drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id").symbol
    sym = np.array([mapping.get(s,s) for s in adata.var_names])
    x = adata.X.astype(float).tocsr()
    det = np.asarray((x[labels=="NT"]>0).mean(0)).ravel()
    members = []
    w = sparse.lil_matrix((x.shape[1],len(names)))
    for j,name in enumerate(names):
        cols = np.flatnonzero(np.isin(sym,genes[name]) & (det>=.05))
        w[cols,j] = 1/len(cols)
        members.append(dict(dataset=tag,program=name,gmt=len(genes[name]),retained=len(cols),
                            distinct_symbols=len(set(sym[cols]))))
    w = w.tocsr()
    totals = np.asarray(x.sum(1)).ravel()
    scaled = x.multiply((1e4/np.maximum(totals,1))[:,None]).tocsr()
    assert np.allclose((scaled.log1p() @ w).toarray(),ref,atol=2e-6)
    if extra:
        median = np.median(totals)
        norm = ((scaled*(median/1e4)).log1p() @ w).toarray()
        # Standardise genes against all original control cells while holding program membership and log-CP10K scale fixed.
        log = scaled.log1p()
        nt = log[labels=="NT"]
        mu = np.asarray(nt.mean(0)).ravel()
        var = (np.asarray(nt.power(2).mean(0)).ravel()-mu**2)*nt.shape[0]/(nt.shape[0]-1)
        weight = w.T.tocsr()
        weight.data /= np.sqrt(var[weight.indices])
        zscore = (log @ weight.T).toarray()-weight @ mu
        print("Norman median library size:", median, flush=True)
        return {"median":norm,"zscore":zscore}
    return (scaled.sqrt() @ w).toarray(),members


def intervals(scores,idx,pairs,seed):
    # Resample whole program vectors and re-estimate the control SD each replicate to preserve dependence between M and its denominator.
    rng = np.random.default_rng(seed)
    order = {k:i for i,k in enumerate(idx)}
    index = np.array([[order[k] for k in row] for row in pairs])
    means = np.stack([scores[ii].mean(0) for ii in idx.values()])
    sd = scores[idx["NT"]].std(0,ddof=1)
    _,a,b,nt = index.T
    result = {f"mean_{key}":((means[col]-means[nt])/sd).ravel()
              for key,col in [("A",a),("B",b)]}
    boot_m = []
    boot_v = []
    for _ in range(20):
        mu = []
        logvar = []
        for ii in idx.values():
            x = scores[ii]
            n = len(x)
            draws = rng.integers(n,size=(100,n)) + np.arange(100)[:,None]*n
            weights = np.bincount(draws.ravel(),minlength=n*100).reshape(100,n).astype(float)
            avg = weights @ x/n
            mu.append(avg)
            logvar.append(np.log((weights @ (x*x)-n*avg**2)/(n-1)))
        boot_m.append(contrast(np.stack(mu),index)/np.exp(logvar[order["NT"]]/2))
        boot_v.append(contrast(np.stack(logvar),index))
    for key,raw in [("M",boot_m),("V",boot_v)]:
        lo,hi = np.quantile(np.concatenate(raw,axis=1),[.025,.975],axis=1)
        result[key+"_lo"] = lo.ravel()
        result[key+"_hi"] = hi.ravel()
    return result


def main():
    paired()
    members = []
    sizes = []
    stats = []
    for i,tag in enumerate(TAGS):
        x,labels,part,names,pairs,t = screen(tag)
        save(pd.crosstab(labels,part).rename_axis("arm").reset_index(),tag+"_coverage")
        idx = arm_indices(labels,pairs)
        order = {k:j for j,k in enumerate(idx)}
        index = np.array([[order[k] for k in row] for row in pairs])
        t["n_min"] = np.repeat(np.array([len(ii) for ii in idx.values()])[index].min(1),len(names))
        for n in [20,50,100]:
            s = adjust(t[t.n_min>=n])
            sizes.append(dict(dataset=tag,threshold=n,pairs=s.pair_id.nunique(),
                              BH=(s.q_BH<=.05).sum(),BY=(s.q_BY<=.05).sum()))
        if tag=="replogle":
            subset = t[~t.pair_id.str.contains("FDPS")].copy()
            subset["parent_q_BH"] = subset.q_BH
            subset["parent_q_BY"] = subset.q_BY
            save(adjust(subset),"non_FDPS")
        all_ok = np.ones(len(t),bool)
        for g in np.unique(part):
            # Arms dropping below 20 cells after partition omission lose eligibility and are recorded as eligibility changes.
            subsets = [ii[part[ii]!=g] for ii in idx.values()]
            ok = np.repeat(np.array(list(map(len,subsets)))[index].min(1)>=20,len(names))
            lv = np.stack([np.log(x[ii].var(0,ddof=1)) for ii in subsets])
            value = contrast(lv,index).ravel()
            t[f"omit_{g}"] = np.where(ok,value,np.nan)
            all_ok &= ok
            stats.append(dict(dataset=tag,partition=g,eligible=int(ok.sum()),
                same_sign=int(((value*t.V_raw>0)&ok).sum()),
                original_BH_same=int(((value*t.V_raw>0)&ok&(t.q_BH<=.05)).sum()),
                original_BY_same=int(((value*t.V_raw>0)&ok&(t.q_BY<=.05)).sum())))
        t["loo_eligible"] = all_ok
        t["loo_stable"] = all_ok & (t.filter(regex="^omit_").mul(t.V_raw,axis=0)>0).all(axis=1)
        for key,value in intervals(x,idx,pairs,151200+i).items():
            t[key] = value
        alt,counts = alternate(tag,labels,names,x)
        members.extend(counts)
        comp = test(alt,labels,pairs,names,151210+i)
        save(comp,tag+"_sqrt")
        for suffix,other in [("stratified",read(tag+"_stratified",OUT)),("sqrt",comp)]:
            assert t.pair_id.equals(other.pair_id) and t.program.equals(other.program)
            for col in ["V","p","q_BH","q_BY"]:
                t[col+"_"+suffix] = other[col]
        save(t,tag+"_records")
        print(tag,t.loo_stable[t.q_BH<=.05].sum(),(t.q_BY_sqrt<=.05).sum(),flush=True)
        if tag=="norman":
            save(t[(t.q_BH<=.05)&(t.M.abs()<=.2)],"small_mean")
    save(pd.DataFrame(stats),"leave_one")
    save(pd.DataFrame(sizes),"thresholds")
    save(pd.DataFrame(members),"genes")


if __name__=="__main__":
    main()
