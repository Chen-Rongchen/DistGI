"""Module B allocation experiment v3 (final): separated RNG streams + finite-budget sweep.

Strict RNG stream separation
----------------------------
  truth_rng : generates ground-truth parameters (kappa, sd, V_true)
  pilot_rng : estimates kurtosis and constructs Plug-in / Shrinkage allocation weights
  fit_rng   : fits the finite-sample Oracle curve
  eval_rng  : evaluates allocation performance (shared across strategies for paired comparison)

Issue in v2: pilot and fit shared fit_rng, and fit_rng also generated truth,
causing kurtosis estimates for plugin/shrinkage to be coupled with true sd
and introducing optimization bias.

Pilot cells count toward the total budget and are subtracted before main allocation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

import generator as g

RES = Path("results/tables")
CKPT = Path("results/checkpoints")

STRATS = ["original", "uniform", "frequency", "asym_oracle",
          "fs_oracle", "plugin", "shrinkage"]


def load_network(tag):
    import anndata as ad
    if tag == "replogle":
        gm = pd.read_csv(RES / "replogle_gene_pair_mapping.tsv", sep="\t")
        ok = gm[gm.exact_match_ok].sort_values(
            ["gene_pair", "min_arm", "construct"], ascending=[True, False, True])
        rep = ok.drop_duplicates("gene_pair", keep="first")
        combos = [dict(pair=r.gene_pair, a="A:" + r.sgrna_A,
                       b="B:" + r.sgrna_B,
                       ab="D:" + r.sgrna_A + "|" + r.sgrna_B, nt="NT",
                       n00=4563, n10=r.n10, n01=r.n01, n11=r.n11)
                  for r in rep.itertuples()]
    else:
        A = ad.read_h5ad(Path("data/processed") / f"{tag}_four_arm.h5ad")
        t = A.obs.targets.astype(str).values
        pairs = sorted({tuple(s.split("+")) for s in np.unique(t) if "+" in s})
        combos = []
        for a, b in pairs:
            ab = f"{min(a,b)}+{max(a,b)}"
            n = {"00": int((t == "NT").sum()), "10": int((t == a).sum()),
                 "01": int((t == b).sum()), "11": int((t == ab).sum())}
            if min(n.values()) < 20:
                continue
            combos.append(dict(pair=ab, a=a, b=b, ab=ab, nt="NT",
                               **{f"n{k}": v for k, v in n.items()}))
    reuse, obs = {}, {}
    for c in combos:
        for role in ("nt", "a", "b", "ab"):
            reuse[c[role]] = reuse.get(c[role], 0) + 1
    for c in combos:
        for role, code in (("nt", "n00"), ("a", "n10"),
                           ("b", "n01"), ("ab", "n11")):
            obs.setdefault(c[role], c[code])
    return list(reuse.keys()), combos, reuse, obs


def make_truth(arms, combos, n_prog, rng, k_lo=2.2, k_hi=9.0,
               v_grid=(-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6)):
    A = len(arms)
    kappa = np.exp(rng.uniform(np.log(k_lo), np.log(k_hi), (A, n_prog)))
    sd = np.exp(rng.normal(0, 0.35, (A, n_prog)))
    ai = {a: i for i, a in enumerate(arms)}
    V = rng.choice(v_grid, size=(len(combos), n_prog))
    for j, c in enumerate(combos):
        base = sd[ai[c["a"]]] ** 2 * sd[ai[c["b"]]] ** 2 / sd[ai[c["nt"]]] ** 2
        sd[ai[c["ab"]]] = np.sqrt(base * np.exp(V[j]))
    return kappa, sd, V, ai


def renormalize(n, N, n_min, iters=300):
    n = np.maximum(np.asarray(n, float), float(n_min))
    for _ in range(iters):
        gap = N - n.sum()
        if abs(gap) < 1e-9:
            break
        if gap > 0:
            n += gap * n / max(n.sum(), 1e-9)
        else:
            slack = n - n_min
            if slack.sum() <= 0:
                break
            n -= (-gap) * slack / slack.sum()
            n = np.maximum(n, n_min)
    n = np.rint(n).astype(int)
    d = N - n.sum()
    if d != 0:
        idx = np.argsort(-n)[:abs(d)]
        n[idx] += np.sign(d)
    return n


def allocate(strategy, arms, reuse, obs, N, kappa_use, fs_curve, n_min=10):
    A = len(arms)
    r = np.maximum(np.array([reuse[a] for a in arms], float), 1.0)
    if strategy == "original":
        w = np.array([max(obs.get(a, 1), 1) for a in arms], float)
    elif strategy == "uniform":
        w = np.ones(A)
    elif strategy == "frequency":
        w = np.sqrt(r)
    elif strategy in ("asym_oracle", "plugin", "shrinkage"):
        w = np.sqrt(r * np.maximum(kappa_use - 1.0, 0.05))
    elif strategy == "fs_oracle":
        n0 = np.maximum(N * np.sqrt(r) / np.sqrt(r).sum(), n_min)
        f = lambda x: float(np.sum(r * fs_curve(np.exp(x))))
        try:
            out = minimize(f, np.log(n0), method="SLSQP",
                           constraints=[{"type": "eq",
                                         "fun": lambda x: np.exp(x).sum() - N}],
                           bounds=[(np.log(n_min), np.log(N))] * A,
                           options=dict(maxiter=300, ftol=1e-10))
            n = np.exp(out.x)
        except Exception:
            n = n0
        n = renormalize(n, N, n_min)
        return {a: int(n[i]) for i, a in enumerate(arms)}
    else:
        raise ValueError(strategy)
    n = renormalize(N * w / w.sum(), N, n_min)
    return {a: int(n[i]) for i, a in enumerate(arms)}


def simulate_V(arms, combos, ai, sd, alloc, rng, dist, n_prog):
    """Draw once per (arm, program) and reuse estimates across combinations to preserve shared-network correlation."""
    A = len(arms)
    logvar = np.empty((A, n_prog))
    for i, a in enumerate(arms):
        n = alloc[a]
        for p in range(n_prog):
            z = g.draw(dist, n, rng)
            logvar[i, p] = np.log(max(np.var(sd[i, p] * z, ddof=1), 1e-300))
    V = np.empty((len(combos), n_prog))
    for j, c in enumerate(combos):
        V[j] = (logvar[ai[c["ab"]]] - logvar[ai[c["a"]]]
                - logvar[ai[c["b"]]] + logvar[ai[c["nt"]]])
    return V


def build_fs_curve(ns, rng, dist, reps=3000):
    return np.array([
        np.var([np.log(max(np.var(g.draw(dist, n, rng), ddof=1), 1e-300))
                for _ in range(reps)], ddof=1) for n in ns])


def pilot_kappa(sd, pilot_rng, dist, n_prog, pilot_total, A):
    n_p = max(int(pilot_total / A), 20)
    kp = np.empty((A, n_prog))
    for i in range(A):
        for p in range(n_prog):
            x = sd[i, p] * g.draw(dist, n_p, pilot_rng)
            m, s = x.mean(), x.std(ddof=1)
            kp[i, p] = ((x - m) ** 4).mean() / max(s ** 4, 1e-300)
    return kp, n_p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["replogle", "norman"])
    ap.add_argument("--budgets", type=int, nargs="+",
                    default=[8000, 20000, 60000])
    ap.add_argument("--norman-budgets", type=int, nargs="+",
                    default=[20000, 60000, 150000])
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--programs", type=int, default=6)
    ap.add_argument("--dist", default="gaussian")
    ap.add_argument("--pilot-frac", type=float, default=0.20)
    ap.add_argument("--seed", type=int, default=20261205)
    a = ap.parse_args()

    RES.mkdir(parents=True, exist_ok=True)
    CKPT.mkdir(parents=True, exist_ok=True)
    rows = []

    for tag in a.datasets:
        arms, combos, reuse, obs = load_network(tag)
        A = len(arms)
        budgets = a.norman_budgets if tag == "norman" else a.budgets
        print(f"\n=== {tag}: {len(combos)} combinations, {A} arms ===", flush=True)

        for N in budgets:
            n_min = 10
            if A * n_min > N:
                print(f"  Budget {N} infeasible")
                continue

            truth_rng = np.random.default_rng(a.seed + N)
            kappa_t, sd_t, V_t, ai = make_truth(arms, combos, a.programs, truth_rng)

            fit_rng = np.random.default_rng(a.seed + 100000 + N)
            ns = np.array([10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500,
                           750, 1000, 1500, 2000, 3000, 5000, 8000])
            curve = build_fs_curve(ns, fit_rng, a.dist)
            fs_curve = lambda n: np.interp(n, ns, curve,
                                           left=curve[0], right=curve[-1])

            kbar = kappa_t.mean(1)
            evals = {s: allocate(s, arms, reuse, obs, N, kbar, fs_curve, n_min)
                     for s in ("original", "uniform", "frequency",
                               "asym_oracle", "fs_oracle")}

            # Plug-in / Shrinkage: pilot cells deducted from budget; independent RNG stream
            pilot_rng = np.random.default_rng(a.seed + 200000 + N)
            pil = int(N * a.pilot_frac)
            kp, n_p = pilot_kappa(sd_t, pilot_rng, a.dist, a.programs, pil, A)
            N_main = N - pil
            km = kp.mean(1)
            evals["plugin"] = allocate("plugin", arms, reuse, obs, N_main,
                                       km, fs_curve, n_min)
            pooled = float(np.median(km))
            evals["shrinkage"] = allocate("shrinkage", arms, reuse, obs, N_main,
                                          0.5 * km + 0.5 * pooled,
                                          fs_curve, n_min)
            n_med = np.median([evals["frequency"][x] for x in arms])
            print(f"  Budget N={N} (plugin main allocation {N_main}, pilot {n_p}/arm) "
                  f"frequency median/arm {n_med:.0f}", flush=True)

            for rep in range(a.reps):
                for strat in STRATS:
                    # Shared eval stream across strategies for paired comparison
                    ev_rng = np.random.default_rng(a.seed + 900000 + rep * 7919 + N)
                    Vh = simulate_V(arms, combos, ai, sd_t, evals[strat],
                                    ev_rng, a.dist, a.programs)
                    err = Vh - V_t
                    ae = np.abs(err).ravel()
                    k = max(1, ae.size // 10)
                    rows.append(dict(
                        dataset=tag, budget=N, strategy=strat, rep=rep,
                        n_arm_med=n_med,
                        rmse=float(np.sqrt((err ** 2).mean())),
                        worst10=float(np.sort(ae)[-k:].mean()),
                        bias=float(err.mean())))
            print(f"    {a.reps} replicates completed", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(RES / "alloc_v3_raw.tsv.gz", sep="\t", index=False)

    S = D.groupby(["dataset", "budget", "strategy"]).agg(
        rmse_med=("rmse", "median"),
        rmse_mean=("rmse", "mean"),
        worst10=("worst10", "median"),
        n_arm_med=("n_arm_med", "first")).reset_index()
    S.to_csv(RES / "alloc_v3_summary.tsv", sep="\t", index=False)

    for (tag, N), sub in S.groupby(["dataset", "budget"]):
        base = sub[sub.strategy == "original"].rmse_mean.iloc[0]
        sub = sub.copy()
        sub["vs_orig_pct"] = (sub.rmse_mean / base - 1) * 100
        print(f"\n=== {tag} budget {N} (original RMSE={base:.4f}, "
              f"median/arm {sub.n_arm_med.iloc[0]:.0f}) ===")
        print(sub[["strategy", "rmse_mean", "worst10", "vs_orig_pct"]]
              .round(4).to_string(index=False))

        piv = D[(D.dataset == tag) & (D.budget == N)].pivot_table(
            index="rep", columns="strategy", values="rmse")
        for pair in (("frequency", "original"), ("asym_oracle", "frequency"),
                     ("plugin", "frequency")):
            d = piv[pair[0]] - piv[pair[1]]
            print(f"  Paired {pair[0]}-{pair[1]}: median {d.median():+.4f} "
                  f"[{d.quantile(.025):+.4f},{d.quantile(.975):+.4f}] "
                  f"win rate vs baseline {(d<0).mean():.2f}")

    (CKPT / "alloc_v3.json").write_text(json.dumps(vars(a), indent=2))


if __name__ == "__main__":
    main()