"""Step 2: Two-stage allocation comparison with a fixed 20% pilot (separate vs. pooled pilot).

Ground-truth parameters match run_allocation_hetero.py identically (same RNG seeds
and generation order). Pilot cells are drawn from the first n_p entries of each
parent sequence; pooled strategies retain pilot cells in the final estimate
(without replacement or double counting), whereas separate strategies evaluate on
the disjoint segment [n_p, n_p + n_a].
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/simulation"))
import hetero  # noqa: E402
import run_allocation_v3 as A3  # noqa: E402

OUT = Path(os.environ.get("TS_OUT", "results/tables"))
REPS = int(os.environ.get("TS_REPS", 20))
PILOT_FRAC = 0.20
W_MEAN = 2.5
SCEN = {"homogeneous": 0.0, "low": 0.01, "moderate": 0.02,
        "high": 0.05, "very_high": 0.10}
STRATS = ["original", "uniform", "direct_reuse", "asym_oracle",
          "separate_plugin", "separate_shrinkage",
          "pooled_reuse", "pooled_plugin", "pooled_shrinkage"]


def capped_alloc(sqrt_w: np.ndarray, N: int, n_p: int) -> np.ndarray:
    lo, hi = 0.0, 1e7
    for _ in range(100):
        lam = 0.5 * (lo + hi)
        if np.maximum(n_p, lam * sqrt_w).sum() > N:
            hi = lam
        else:
            lo = lam
    base = np.maximum(n_p, lo * sqrt_w)
    n = np.maximum(np.floor(base).astype(int), n_p)
    rem = N - int(n.sum())
    if rem > 0:
        frac = base - np.floor(base)
        for i in np.argsort(-frac):
            if rem == 0:
                break
            n[i] += 1
            rem -= 1
    while rem < 0:
        for i in np.argsort(-(n - n_p)):
            if rem == 0:
                break
            if n[i] > n_p:
                n[i] -= 1
                rem += 1
    return n


def logvar_prefix(x: np.ndarray, m: int) -> float:
    s1 = x[:m].sum()
    s2 = (x[:m] ** 2).sum()
    v = (s2 - s1 * s1 / m) / (m - 1)
    return float(np.log(max(v, 1e-300)))


def logvar_window(x: np.ndarray, i: int, m: int) -> float:
    seg = x[i:i + m]
    assert seg.size == m, f"window truncated: {seg.size} != {m}"
    s1 = seg.sum()
    s2 = (seg ** 2).sum()
    v = (s2 - s1 * s1 / m) / (m - 1)
    return float(np.log(max(v, 1e-300)))


def main():
    rows, pstats = [], []
    for tag in ("norman", "replogle"):
        arms, combos, reuse, obs = A3.load_network(tag)
        A = len(arms)
        N = 60000 if tag == "norman" else 20000
        n_p = max(int(PILOT_FRAC * N / A), 20)
        for scen, D in SCEN.items():
            cv_w = np.sqrt((1 + D) ** 4 - 1) if D > 0 else 0.0
            sigma = np.sqrt(np.log(1 + cv_w ** 2)) if cv_w > 0 else 0.0
            for rep in range(REPS):
                # ---- Ground truth (identical generation order to run_allocation_hetero.py) ----
                rng = np.random.default_rng(20261211 + rep * 7919)
                if sigma > 0:
                    w_arm = np.exp(rng.normal(0, sigma, A))
                    w_arm *= W_MEAN / w_arm.mean()
                    jitter = np.exp(rng.normal(0, 0.05, (A, 50)))
                else:
                    w_arm = np.full(A, W_MEAN)
                    jitter = np.ones((A, 50))
                kappa = np.maximum(1.0 + w_arm[:, None] * jitter, 1.85)
                sd = np.exp(rng.normal(0, 0.35, (A, 50)))
                V = rng.choice((-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6),
                               size=(len(combos), 50))
                ai = {a: i for i, a in enumerate(arms)}
                for j, c in enumerate(combos):
                    base = (sd[ai[c["a"]]] ** 2 * sd[ai[c["b"]]] ** 2
                            / sd[ai[c["nt"]]] ** 2)
                    sd[ai[c["ab"]]] = np.sqrt(base * np.exp(V[j]))
                kbar = kappa.mean(1)

                # ---- Parent sequences: pilot prefix + appended extension ----
                rng2 = np.random.default_rng(900001 + rep * 104729)
                mother = []
                khat = np.empty((A, 50))
                for i in range(A):
                    mp = np.empty((50, n_p))
                    for p in range(50):
                        mp[p] = sd[i, p] * hetero.draw(kappa[i, p], n_p, rng2)
                        khat[i, p] = hetero.pearson_kurtosis(mp[p])
                    mother.append(mp)
                km = khat.mean(1)
                km_shr = 0.5 * km + 0.5 * np.median(km)

                # ---- Allocations ----
                r_arr = (np.array([reuse[a] for a in arms], dtype=float)
                         if isinstance(reuse, dict)
                         else np.asarray(reuse, dtype=float))
                sqrt_r = np.sqrt(r_arr)
                sqrt_r = sqrt_r / sqrt_r.mean()

                allocs = {}
                for sname in ("original", "uniform", "asym_oracle"):
                    allocs[sname] = A3.allocate(sname, arms, reuse, obs, N,
                                                kbar, None, 10)
                for nm, wv in (("separate_plugin", km),
                               ("separate_shrinkage", km_shr)):
                    allocs[nm] = A3.allocate("plugin", arms, reuse, obs,
                                             N - n_p * A, wv, None, 10)
                # direct_reuse and pooled_reuse share the same integer rounding routine (n_min=10 vs. n_p)
                na0 = capped_alloc(sqrt_r, N, 10)
                allocs["direct_reuse"] = {arms[i]: int(na0[i]) for i in range(A)}
                for nm, wv in (("pooled_reuse", None),
                               ("pooled_plugin", km),
                               ("pooled_shrinkage", km_shr)):
                    sw = sqrt_r if wv is None else sqrt_r * np.sqrt(
                        np.maximum(wv - 1.0, 0.05))
                    na = capped_alloc(sw, N, n_p)
                    allocs[nm] = {arms[i]: int(na[i]) for i in range(A)}

                # ---- Extend parent sequences ----
                need = {a: max([(int(allocs[s][a]) + n_p) if s.startswith("separate_")
                                else int(allocs[s][a]) for s in STRATS] + [n_p])
                        for a in arms}
                for i, a in enumerate(arms):
                    extra = need[a] - n_p
                    if extra > 0:
                        more = np.empty((50, extra))
                        for p in range(50):
                            more[p] = sd[i, p] * hetero.draw(kappa[i, p], extra, rng2)
                        mother[i] = np.hstack([mother[i], more])

                # ---- Evaluation ----
                logv = {}
                for s in STRATS:
                    lv = np.empty((A, 50))
                    for i in range(A):
                        m = int(allocs[s][arms[i]])
                        for p in range(50):
                            if s.startswith("separate_"):
                                lv[i, p] = logvar_window(mother[i][p], n_p, m)
                            else:
                                lv[i, p] = logvar_prefix(mother[i][p], m)
                    Vh = np.empty((len(combos), 50))
                    for k, c in enumerate(combos):
                        Vh[k] = (lv[ai[c["ab"]]] - lv[ai[c["a"]]]
                                 - lv[ai[c["b"]]] + lv[ai[c["nt"]]])
                    logv[s] = Vh
                    err = Vh - V
                    rows.append(dict(dataset=tag, scenario=scen, rep=rep,
                                     strategy=s, budget=N, n_p=n_p,
                                     rmse=float(np.sqrt((err ** 2).mean())),
                                     bias=float(err.mean()),
                                     n_arms=int(A)))
                # Pilot estimation quality
                w_true = kbar - 1.0
                w_hat = km - 1.0
                rho = spearmanr(w_hat, w_true).statistic
                top = np.argsort(-w_true)[: max(1, A // 5)]
                hit = float(np.isin(top, np.argsort(-w_hat)[: max(1, A // 5)]).mean())
                pstats.append(dict(dataset=tag, scenario=scen, rep=rep,
                                   spearman=float(rho),
                                   rel_err_med=float(np.median(np.abs(w_hat / w_true - 1))),
                                   top20_hit=hit))
            print(f"  {tag} {scen} done", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(OUT / "allocation_two_stage_raw.tsv", sep="\t", index=False)
    W = D.pivot_table(index=["dataset", "scenario", "rep"],
                      columns="strategy", values="rmse")
    rel = W.div(W["direct_reuse"], axis=0)
    S = pd.DataFrame({
        "rmse_mean": W.mean().rename(lambda c: f"rmse_{c}"),
    })
    out = W.groupby(level=[0, 1]).mean().add_prefix("rmse_")
    out = out.join(rel.groupby(level=[0, 1]).mean().add_prefix("rel_"))
    out = out.join(rel.groupby(level=[0, 1]).quantile(0.025).add_prefix("rel_lo_"))
    out = out.join(rel.groupby(level=[0, 1]).quantile(0.975).add_prefix("rel_hi_"))
    out = out.join((rel < 1).groupby(level=[0, 1]).mean().add_prefix("win_"))
    out = out.join(D.groupby(["dataset", "scenario"]).n_p.first()).reset_index()
    out.to_csv(OUT / "allocation_two_stage_summary.tsv", sep="\t", index=False)
    P = pd.DataFrame(pstats)
    P.to_csv(OUT / "allocation_two_stage_pilot_quality.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    cols = ["dataset", "scenario", "rel_asym_oracle", "rel_pooled_reuse",
            "rel_direct_reuse", "rel_pooled_plugin", "rel_pooled_shrinkage",
            "rel_separate_plugin", "rel_separate_shrinkage"]
    print(out[cols].round(4).to_string(index=False))
    print("\nPilot estimation quality:")
    print(P.groupby(["dataset", "scenario"])[["spearman", "rel_err_med", "top20_hit"]]
          .median().round(3).to_string())


if __name__ == "__main__":
    main()
