"""Compare observed-abundance, uniform, reuse-based, and empirical-oracle allocations using nested common draw prefixes."""
import numpy as np
import pandas as pd
from scipy.stats import kurtosis

from revision import screen, arm_indices, read, save, contrast
from run_replay_fixed import continuous_alloc
from alloc_fix import allocate_with_remainder
from replay_r012 import SEED, STRATS


def main():
    rows = []
    components = []
    allocation = []
    prior = read("replay_r0_allocations_per_arm")
    effective = read("allocation_effective_weights")
    for tag,budget in (("norman",60000),("replogle",20000),("wessels",15000)):
        scores,labels,_,_,pairs,_ = screen(tag)
        source = prior[(prior.dataset==tag)&(prior.strategy=="frequency")]
        ii = arm_indices(labels,pairs)
        keys = list(ii) if tag=="wessels" else source.arm_id.tolist()
        ids = {k:i for i,k in enumerate(keys)}
        cap = {k:len(ii[k]) for k in keys}
        index = np.array([[ids[k] for k in row] for row in pairs])
        reuse = dict(zip(keys,np.bincount(index.ravel())))
        if tag=="wessels":
            w = np.array([kurtosis(scores[ii[k]],fisher=False).mean()-1 for k in keys])
            save(pd.DataFrame(dict(arm=keys,r=list(reuse.values()),n=list(cap.values()),w_bar=w)),
                 "wessels_weights")
        else:
            w = effective[effective.dataset==tag].set_index("arm").loc[keys,"w_bar"].to_numpy()
        truth = contrast(np.stack([np.log(scores[ii[k]].var(0)) for k in keys]), index)
        designs = {}
        legacy = {}
        for mode in ("R0","R1","R2"):
            upper = cap if mode!="R2" else dict.fromkeys(keys,budget)
            for s in STRATS+["empirical_oracle"]:
                r = dict(zip(keys,list(reuse.values())*w)) if s=="empirical_oracle" else reuse
                kind = "frequency" if s=="empirical_oracle" else s
                base,c = continuous_alloc(kind,keys,r,cap,budget,upper,10)
                size = allocate_with_remainder(base,budget,np.array(list(upper.values())),10,c)
                if s in STRATS:
                    legacy[mode,s] = size
                # Allocate integer remainders by each baseline strategy own largest fractional remainder rather than reuse weights.
                if s in ("uniform","original"):
                    size = np.floor(base).astype(int)
                    size[np.argsort(size-base,kind="stable")[:budget-size.sum()]] += 1
                    assert np.max(abs(size-base)) <= 1 and np.all(size<=list(upper.values()))
                assert size.sum()==budget
                designs[mode,s] = size
                allocation.extend(dict(dataset=tag,condition=mode,strategy=s,arm=k,allocated=n)
                                  for k,n in zip(keys,size))
        max_old = np.max(list(legacy.values()),axis=0)
        more = np.maximum(np.max(list(designs.values()),axis=0)-max_old,0)
        for (mode,s),n in legacy.items():
            if s!="frequency":
                designs[mode,"legacy_"+s] = n
        errors = {k:[] for k in STRATS+["empirical_oracle"]}
        for rep in range(100):
            rng = np.random.default_rng(SEED+rep*65537)
            perm = [rng.permutation(ii[k]) for k in keys]
            boot = [rng.choice(ii[k],n) for k,n in zip(keys,max_old)]
            # Preserve nested random prefixes across the three baseline strategies and extend draws if the empirical oracle requires more cells.
            boot = [np.concatenate((b,rng.choice(ii[k],n))) for k,b,n in zip(keys,boot,more)]
            for (mode,s),n in designs.items():
                indices = perm if mode=="R0" else boot
                logv = np.stack([np.log(scores[u[:m]].var(0,ddof=1)) for u,m in zip(indices,n)])
                err = contrast(logv,index)-truth
                if mode=="R2" and s in errors:
                    errors[s].append(err)
                rows.append(dict(dataset=tag,condition=mode,rep=rep,strategy=s,
                                 rmse=np.sqrt((err**2).mean()),bias=err.mean()))
        for strategy,values in errors.items():
            v = np.array(values)
            # Decompose MSE per record across replicates before averaging across records; squared mean error includes Monte Carlo noise.
            components.append(dict(dataset=tag,strategy=strategy,reps=len(v),
                mse=np.mean(v**2),variance=v.var(0).mean(),bias_sq=np.mean(v.mean(0)**2),
                mean_error=v.mean(),bias_sq_corrected=np.mean(v.mean(0)**2)-v.var(0).mean()/(len(v)-1)))
    save(pd.DataFrame(components),"r2_components")
    out = pd.DataFrame(rows)
    # Ensure R1 and R2 share the same with-replacement draw sequence across all 100 replicates.
    ref = read("_stage2/replay_r012_raw")
    ref.loc[ref.strategy!="frequency","strategy"] = "legacy_"+ref.loc[ref.strategy!="frequency","strategy"]
    compare = out.merge(ref,on=["dataset","condition","rep","strategy"],validate="one_to_one")
    assert len(compare)==1800 and np.allclose(compare.rmse_x,compare.rmse_y,atol=1e-12,rtol=0)
    wide = out.pivot(index=["dataset","condition","rep"],columns="strategy",values="rmse")
    for key in ("original","uniform","empirical_oracle"):
        wide["gain_vs_"+key] = 1-wide.frequency/wide[key]
    save(wide.reset_index(),"replay")
    save(pd.DataFrame(allocation),"allocations")
    print(wide.groupby(level=[0,1]).median().round(4).to_string())


if __name__=="__main__":
    main()
