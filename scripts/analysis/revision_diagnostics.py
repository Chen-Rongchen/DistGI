"""Single-record empirical marginal null/power calibration and small-sample bias-variance diagnostics."""
from multiprocessing import get_context

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from revision import TAGS, WORKERS, screen, arm_indices, save


def single(rep):
    tag, scores, idx, pairs = SAMPLE
    rng = np.random.default_rng([152026, TAGS.index(tag), rep])
    row = pairs[rng.integers(len(pairs))]
    program = rng.integers(scores.shape[1])
    obs = 0.
    null = np.zeros(9999)
    for key,sign in zip(row,[1,-1,-1,1]):
        x = scores[idx[key],program]
        # Standardise each arm to unit empirical variance; independent scale shifts cancel in the null and log-variance contrast.
        y = rng.choice((x-x.mean())/x.std(),len(x))
        obs += sign*np.log(y.var(ddof=1))
        pop = np.log(y.var())
        for start in range(0,len(null),200):
            chunk = null[start:start+200]
            z = rng.choice(y,(len(chunk),len(y)))
            chunk += sign*(np.log(z.var(1,ddof=1))-pop)
    row_out = dict(dataset=tag,rep=rep,pair=row[0],program_index=program,
                   min_n=min(len(idx[k]) for k in row))
    for effect in (0,-.8,-.4,.4,.8):
        row_out[f"p_{effect}"] = (1+(np.abs(null)>=abs(obs+effect)).sum())/10000
    return row_out


def error_components():
    rng = np.random.default_rng(151220260)
    rows = []
    for name in ["Gaussian","Gamma","t6"]:
        for n in [10,20,46,89,200]:
            errors = []
            for _ in range(20):
                shape = (1000,3,n)
                if name=="Gaussian":
                    x = rng.standard_normal(shape)
                elif name=="Gamma":
                    x = rng.gamma(2,size=shape)
                else:
                    x = rng.standard_t(6,shape)
                # Use a 10x larger control arm so finite-sample log-variance bias does not cancel as in fully balanced designs.
                if name=="Gaussian":
                    control = rng.standard_normal((1000,10*n))
                elif name=="Gamma":
                    control = rng.gamma(2,size=(1000,10*n))
                else:
                    control = rng.standard_t(6,(1000,10*n))
                lv = np.log(x.var(2,ddof=1))
                errors.extend(lv[:,0]-lv[:,1]-lv[:,2]+np.log(control.var(1,ddof=1)))
            v = np.array(errors)
            rows.append(dict(distribution=name,n=n,n_nt=n*10,reps=len(v),bias=v.mean(),
                             bias_sq=v.mean()**2,variance=v.var(),mse=np.mean(v**2)))
    save(pd.DataFrame(rows),"bias_variance")


def main():
    global SAMPLE
    error_components()
    rows = []
    for tag in TAGS:
        x, labels, _, _, pairs, _ = screen(tag)
        SAMPLE = tag,x,arm_indices(labels,pairs),pairs
        with get_context("fork").Pool(WORKERS) as pool:
            rows.extend(pool.imap(single,range(2000),chunksize=5))
        print(tag,flush=True)
    raw = pd.DataFrame(rows)
    save(raw,"marginal_raw")
    summary = []
    for tag,f in raw.groupby("dataset"):
        for effect in [0,-.8,-.4,.4,.8]:
            for alpha in [.01,.05]:
                hits = (f[f"p_{effect}"]<=alpha).sum()
                lo,hi = proportion_confint(hits,len(f),method="wilson")
                summary.append(dict(dataset=tag,effect=effect,alpha=alpha,reps=len(f),reject=hits,
                                    rate=hits/len(f),lo=lo,hi=hi))
    tab = pd.DataFrame(summary)
    save(tab,"marginal")
    print(tab.query("effect==0").round(4).to_string(index=False))


if __name__=="__main__":
    main()
