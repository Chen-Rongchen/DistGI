"""Compile supplementary summary tables (Table S1-S3) and cross-check formal families, depth sensitivity, splits, and replay."""
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from revision import TAGS, OUT, save


def get(name):
    return pd.read_csv(OUT/(name+".tsv"),sep="\t",keep_default_na=False,na_values=[""])


def main():
    inventory, sensitivity, leave = [], [], []
    family = get("family_raw")
    marginal = get("marginal")
    replay = get("replay")
    for tag in TAGS:
        base = get(tag+"_records")
        keys = ["pair_id","program"]
        assert not base.duplicated(keys).any()
        assert np.allclose(base.p,(base.K+1)/200000) and (base.B==199999).all()
        for k in ["BH","BY"]:
            assert np.allclose(base["q_"+k],multipletests(base.p,method="fdr_"+k.lower())[1])
        f = family[family.dataset==tag]
        assert (f.B==199999).all() and (f.tests==len(base)).all()
        null = f[f.model=="null"]
        mix = f[f.model=="mixed"]
        assert len(null)==len(mix)==100 and null.rep.nunique()==mix.rep.nunique()==100
        assert np.allclose(null.BY_fdp,(null.BY_R>0))
        g = marginal[(marginal.dataset==tag)&(marginal.effect==0)]
        x = dict(dataset=tag,partitions=get(tag+"_coverage").shape[1]-1,
                 cells=get(tag+"_coverage").iloc[:,1:].to_numpy().sum(),
                 pairs=base.pair_id.nunique(),tests=len(base),programs=base.program.nunique(),
                 min_q_BH=base.q_BH.min(),min_q_BY=base.q_BY.min(),
                 BH=(base.q_BH<=.05).sum(),BY=(base.q_BY<=.05).sum(),
                 fpr_01=g[g.alpha==.01].rate.item(),fpr_05=g[g.alpha==.05].rate.item())
        for k in ["BH","BY"]:
            x["FWER_"+k] = null[k+"_fdp"].mean()
            x["mixed_FDP_"+k] = mix[k+"_fdp"].mean()
            x["mixed_power_"+k] = mix[k+"_power"].mean()
        for mode in ["R2","R1","R0"]:
            z = replay[(replay.dataset==tag)&(replay.condition==mode)]
            x[mode+"_gain"] = z.gain_vs_original.median()
            if mode=="R2":
                x.update(R2_lo=z.gain_vs_original.quantile(.025),R2_hi=z.gain_vs_original.quantile(.975),
                         R2_win=(z.gain_vs_original>0).mean(),R2_vs_uniform=z.gain_vs_uniform.median())
        inventory.append(x)
        for col in base.filter(regex="^omit_"):
            ok = base[col].notna()
            d = base[ok]
            same = d[col]*d.V_raw>0
            leave.append(dict(dataset=tag,partition=col[5:],eligible=len(d),
                same_sign=same.sum(),agreement=same.mean(),pearson=d[col].corr(d.V_raw),
                spearman=d[col].corr(d.V_raw,method="spearman"),
                original_BH_same=((d.q_BH<=.05)&same).sum(),original_BY_same=((d.q_BY<=.05)&same).sum()))
        def compare(name,t):
            z = base[keys+["V_raw","q_BH","q_BY"]].merge(t,on=keys,suffixes=("_parent",""),validate="one_to_one")
            same = z.V_raw*z.V>0
            row = dict(dataset=tag,analysis=name,pairs=z.pair_id.nunique(),tests=len(z),
                       agreement=same.mean(),spearman=z.V_raw.corr(z.V,method="spearman"),
                       min_q_BH=z.q_BH.min(),min_q_BY=z.q_BY.min())
            for k in ("BH","BY"):
                hits = z["q_"+k]<=.05
                old = z["q_"+k+"_parent"]<=.05
                kept = (hits&old&same).sum()
                row.update({k:hits.sum(),k+"_original_eligible":old.sum(),k+"_retained":kept,
                            k+"_retention":kept/old.sum() if old.any() else np.nan})
            sensitivity.append(row)
        for n in [20,50,100]:
            t = base.loc[base.n_min>=n,keys+["V_raw","p"]].rename(columns={"V_raw":"V"})
            for k in ["BH","BY"]:
                t["q_"+k] = multipletests(t.p,method="fdr_"+k.lower())[1]
            compare("min"+str(n),t)
        for name in ["stratified","sqrt"]+(["median","zscore"] if tag=="norman" else []):
            compare(name,get(tag+"_"+name))
        if tag=="replogle":
            compare("exclude_FDPS",get("non_FDPS").rename(columns={"V_raw":"V"}))
        if tag=="norman":
            for cut in [.1,.2,.3]:
                compare("abs_M_"+str(cut),base.loc[base.M.abs()<=cut,keys+["V_raw","q_BH","q_BY"]].rename(columns={"V_raw":"V"}))
            candidate = get("depth_candidates").rename(columns={"pair":"pair_id"}).merge(base,on=keys,validate="one_to_one")
            for name in ["median","zscore"]:
                candidate = candidate.merge(get(tag+"_"+name)[keys+["V","q_BH","q_BY"]].rename(
                    columns={k:k+"_"+name for k in ["V","q_BH","q_BY"]}),on=keys,validate="one_to_one")
            save(candidate,"concordant_candidates")
    save(pd.DataFrame(leave),"leave_one")
    save(pd.DataFrame(inventory),"TableS1_inventory")
    save(pd.DataFrame(sensitivity),"TableS2_sensitivity")
    pilot = get("pilot_summary")
    assert (pilot.runs==100).all() and (pilot.pilot==.2).all()
    paired = get("paired_raw")
    sign = np.where(paired.analysis=="split",1,-1)
    assert np.allclose(paired.difference,sign*(paired.decoupled-paired.coupled))
    for r in get("paired").itertuples():
        v = paired.loc[(paired.dataset==r.dataset)&(paired.analysis==r.analysis)&(paired.stat==r.stat),"difference"]
        assert len(v)==100 and np.allclose(v.quantile([.025,.5,.975]),[r.lo,r.median,r.hi])
        assert np.isclose((v<0).mean(),r.negative)
    assert len(candidate)==92 and candidate.BY_three.sum()==22
    c = candidate[candidate.BY_three]
    assert c.loo_stable.all() and c.BY_four.all()
    assert (c[["multinomial_same_sign_fraction","hypergeometric_same_sign_fraction"]]==1).all().all()
    for suffix in ["median","zscore","stratified","sqrt"]:
        assert (c["q_BY_"+suffix]<=.05).all() and (c["V_"+suffix]*c.V_raw>0).all()
    counts = pd.DataFrame([dict(dataset="norman",scenario=k,strategy="concordance",
                BH=candidate["BH_"+k].sum(),BY=candidate["BY_"+k].sum(),
                BY_pairs=candidate[candidate["BY_"+k]].pair_id.nunique()) for k in ["three","four"]])
    save(pd.concat([pilot,counts],ignore_index=True),"TableS3_pilot_candidates")
    effects = get("depth_discoveries")
    for n,col,ref in [("k_thin_over_sub","thin","sub"),("k_sub_over_full","sub","orig_full"),("ratio","hyper","sub")]:
        tab = get("hyper_arm_ratios" if n=="ratio" else "norman_depth_variance_ratios")
        lv = np.log(tab.set_index(["arm","program"])[n])
        for p,d in effects.groupby("pair"):
            a,b = p.split("+")
            delta = lv["AB:"+a+"_"+b]+lv["NT"]-lv["S:"+a]-lv["S:"+b]
            assert np.allclose(delta.loc[d.program],d["V_"+col]-d["V_"+ref],atol=2e-5)
    for name in ["r2_components","bias_variance"]:
        t = get(name)
        assert np.allclose(t.bias_sq+t.variance,t.mse)
    for (tag,mode,strategy),z in get("allocations").groupby(["dataset","condition","strategy"]):
        assert z.allocated.sum()==dict(norman=60000,replogle=20000,wessels=15000)[tag]
        if mode=="R2" and strategy=="uniform":
            assert np.ptp(z.allocated)<=1
    print(pd.DataFrame(inventory).round(5).to_string(index=False))


if __name__=="__main__":
    main()
