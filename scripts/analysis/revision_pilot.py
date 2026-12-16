"""Paired 20% two-stage pilot simulations (100 replicates) evaluated at unit arm variance."""
from multiprocessing import get_context

import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import spearmanr

from revision import WORKERS, read, save, contrast, screen
from run_allocation_two_stage import SCEN, capped_alloc


def symmetric(kappa, count, rng):
    # Match the symmetric Beta and generalised normal families from hetero.py, solving arm-program shape parameters once.
    heavy = kappa > 3
    beta = kappa < 3
    z = np.empty((len(kappa), count))
    shape = (6/(3-kappa[beta])-3)[:,None]/2
    z[beta] = (rng.beta(shape, shape, (beta.sum(),count))-.5)*np.sqrt(4*(2*shape+1))
    lo = np.full(heavy.sum(), .5)
    hi = np.full(heavy.sum(), 5.)
    for _ in range(36):
        t = (lo+hi)/2
        below = gammaln(5*t)+gammaln(t)-2*gammaln(3*t) < np.log(kappa[heavy])
        lo[below] = t[below]
        hi[~below] = t[~below]
    # Here t is the reciprocal generalised-normal shape parameter, so |Z| follows Gamma(t, 1)**t.
    z[heavy] = rng.gamma(t[:,None], size=(heavy.sum(),count))**t[:,None]
    z[heavy] *= rng.choice([-1.,1.],size=(heavy.sum(),count))
    z[heavy] /= np.exp((gammaln(3*t)-gammaln(t))/2)[:,None]
    norm = ~(heavy|beta)
    z[norm] = rng.normal(size=(norm.sum(),count))
    return z


def experiment(job):
    tag, scenario, rep = job
    n, reuse, index = NETWORKS[tag]
    rng = np.random.default_rng([20261215,rep, int(tag=="replogle")])
    d = SCEN[scenario]
    a = len(reuse)
    weight = np.exp(rng.normal(0, 2*np.sqrt(np.log1p(d)), size=(a,1)))
    weight *= 2.5/weight.mean()
    jitter = np.exp(rng.normal(0,.05,(a,50))) if d else 1
    kappa = np.maximum(1+weight*jitter,1.85)*np.ones((a,50))
    oracle = kappa.mean(1)-1
    p = np.sqrt(reuse)/np.sqrt(reuse).sum()
    loss = np.dot(p,oracle)/np.dot(p,np.sqrt(oracle))**2-1
    fractions = [.2]
    max_pilot = int(max(fractions)*n/a)
    def draw(i, count):
        return symmetric(kappa[i],count,rng)
    pilot = np.stack([draw(i,max_pilot) for i in range(a)])
    designs = {}
    quality = {}
    for frac in fractions:
        size = int(frac*n/a)
        x = pilot[:,:,:size]
        kurt = ((x-x.mean(2,keepdims=True))**4).mean(2)/x.var(2,ddof=1)**2
        estimate = np.maximum(kurt.mean(1)-1,.05)
        quality[frac] = spearmanr(estimate,oracle).statistic if d else np.nan
        for s,w in (("reuse",np.ones(a)),("oracle",oracle),("pooled",estimate),
                    ("shrinkage",(estimate+np.median(estimate))/2),("separate",estimate)):
            offset = size if s=="separate" else 0
            lower = size if s in ("pooled","shrinkage") else 10
            alloc = capped_alloc(np.sqrt(reuse*w), n-offset*a, lower)
            assert alloc.sum()+offset*a == n
            designs[frac,s] = (offset,alloc)
    required = np.max([start+v for start,v in designs.values()],axis=0)
    logvars = {k:np.empty((a,50)) for k in designs}
    for i in range(a):
        z = np.column_stack((pilot[i],draw(i, max(0,required[i]-max_pilot))))
        for key,(offset,alloc) in designs.items():
            logvars[key][i] = np.log(z[:,offset:offset+alloc[i]].var(1,ddof=1))
    rows = []
    for (frac,s),lv in logvars.items():
        err = contrast(lv,index)
        rows.append(dict(dataset=tag,scenario=scenario,rep=rep,pilot=frac,strategy=s,
                         pilot_per_arm=int(frac*n/a),realized_D=loss,spearman=quality[frac],
                         rmse=np.sqrt(np.mean(err**2)),bias=err.mean()))
    return rows


def main():
    global NETWORKS
    NETWORKS = {}
    table = read("replay_r0_allocations_per_arm")
    for tag,n in [("norman",60000),("replogle",20000)]:
        _,_,_,_,pairs,_ = screen(tag)
        ref = table[(table.dataset==tag)&(table.strategy=="frequency")]
        keys = {arm:i for i,arm in enumerate(ref.arm_id)}
        index = np.array([[keys[k] for k in pair] for pair in pairs])
        assert np.array_equal(np.bincount(index.ravel()),ref.reuse)
        NETWORKS[tag] = n,ref.reuse.to_numpy(),index
    jobs = [(tag,sc,r) for tag in NETWORKS for sc in list(SCEN) for r in range(100)]
    with get_context("fork").Pool(WORKERS) as pool:
        raw = pd.DataFrame([row for rows in pool.imap(experiment,jobs) for row in rows])
    keys = ["dataset","scenario","pilot"]
    ref = raw[raw.strategy=="reuse"][keys+["rep","rmse"]].rename(columns={"rmse":"baseline"})
    raw = raw.merge(ref,on=keys+["rep"],validate="many_to_one")
    raw["ratio"] = raw.rmse/raw.baseline
    raw["win"] = raw.ratio<1
    save(raw,"pilot_raw")
    summary = raw.groupby(keys+["strategy"]).agg(ratio=("ratio","mean"),mcse=("ratio","sem"),
        mean_bias=("bias","mean"),bias_mcse=("bias","sem"),win=("win","mean"),
        D=("realized_D","mean"),runs=("ratio","size"),rho=("spearman","median")).reset_index()
    save(summary,"pilot_summary")
    print(summary.query("strategy=='pooled'").round(5).to_string(index=False))


if __name__ == "__main__":
    main()
