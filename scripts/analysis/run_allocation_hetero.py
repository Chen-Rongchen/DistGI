"""2C.3 Heterogeneous-kurtosis simulation (production version).

Scenarios are parameterized by the theoretical efficiency loss D = CV_p^2(sqrt(w)):
    L_Reuse / L_Oracle = 1 + D
Under lognormal weights w_a, CV^2(sqrt(w)) = (1 + CV^2(w))^{1/4} - 1,
so CV(w) = sqrt((1 + D)^4 - 1). Across all scenarios, the mean of w is
normalized to the same level (2.5), varying only heterogeneity.

Strategies: original / uniform / frequency / asym_oracle / plugin / shrinkage.
Both plugin and shrinkage allocate 20% pilot cells (counted within the total
budget) to estimate arm-level kurtosis from pilot samples.

Outputs are written to results/tables/_stage2/.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/simulation"))
import run_allocation_v3 as A3  # noqa: E402
import hetero  # noqa: E402

OUT = Path(os.environ.get("HET_OUT", "results/tables/_stage2"))
REPS = int(os.environ.get("HET_REPS", 20))
PILOT_FRAC = 0.20
W_MEAN = 2.5
SCEN = {
    "homogeneous": 0.00,
    "low": 0.01,
    "moderate": 0.02,
    "high": 0.05,
    "very_high": 0.10,
}
STRATS = ["original", "uniform", "frequency", "asym_oracle",
          "plugin", "shrinkage"]


def cv2_weights(kappa, reuse, arms):
    r = np.array([reuse[a] for a in arms], float)
    w = kappa.mean(1) - 1.0
    p = np.sqrt(r) / np.sqrt(r).sum()
    return float((p * w).sum() / (p * np.sqrt(w)).sum() ** 2 - 1.0)


def simulate_V_paired(arms, combos, sd, allocs, rng, kappa, n_prog):
    nmax = {a: max(int(allocs[s][a]) for s in allocs) for a in arms}
    logvar = {}
    for i, a in enumerate(arms):
        n = nmax[a]
        lv = np.empty((n_prog, len(allocs)))
        for p in range(n_prog):
            z = hetero.draw(kappa[i, p], n, rng)
            x = sd[i, p] * z
            c = np.cumsum(x)
            c2 = np.cumsum(x * x)
            for j, s in enumerate(allocs):
                m = int(allocs[s][a])
                var = (c2[m - 1] - c[m - 1] ** 2 / m) / (m - 1)
                lv[p, j] = np.log(max(var, 1e-300))
        logvar[a] = lv
    out = {}
    for j, s in enumerate(allocs):
        V = np.empty((len(combos), n_prog))
        for k, c in enumerate(combos):
            V[k] = (logvar[c["ab"]][:, j] - logvar[c["a"]][:, j]
                    - logvar[c["b"]][:, j] + logvar[c["nt"]][:, j])
        out[s] = V
    return out


def pilot_kappa_hetero(arms, sd, rng, kappa, n_p, n_prog):
    A = len(arms)
    kp = np.empty((A, n_prog))
    for i in range(A):
        for p in range(n_prog):
            x = sd[i, p] * hetero.draw(kappa[i, p], n_p, rng)
            kp[i, p] = hetero.pearson_kurtosis(x)
    return kp


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag in ("norman", "replogle"):
        arms, combos, reuse, obs = A3.load_network(tag)
        A = len(arms)
        N = 60000 if tag == "norman" else 20000
        for scen, D in SCEN.items():
            cv_w = np.sqrt((1 + D) ** 4 - 1) if D > 0 else 0.0
            sigma = np.sqrt(np.log(1 + cv_w ** 2)) if cv_w > 0 else 0.0
            for rep in range(REPS):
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
                ai = {a: i for i, a in enumerate(arms)}
                V = rng.choice((-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6),
                               size=(len(combos), 50))
                for j, c in enumerate(combos):
                    base = sd[ai[c["a"]]] ** 2 * sd[ai[c["b"]]] ** 2 / sd[ai[c["nt"]]] ** 2
                    sd[ai[c["ab"]]] = np.sqrt(base * np.exp(V[j]))
                kbar = kappa.mean(1)
                allocs = {}
                for s in ("original", "uniform", "frequency", "asym_oracle"):
                    allocs[s] = A3.allocate(s, arms, reuse, obs, N, kbar, None, 10)
                # Pilot-based strategies: pilot cells are deducted from the total budget
                pil = int(N * PILOT_FRAC)
                n_p = max(int(pil / A), 20)
                kp = pilot_kappa_hetero(arms, sd, rng, kappa, n_p, 50)
                km = kp.mean(1)
                allocs["plugin"] = A3.allocate("plugin", arms, reuse, obs, N - n_p * A,
                                               km, None, 10)
                pooled = float(np.median(km))
                allocs["shrinkage"] = A3.allocate(
                    "shrinkage", arms, reuse, obs, N - n_p * A,
                    0.5 * km + 0.5 * pooled, None, 10)
                Vs = simulate_V_paired(arms, combos, sd, allocs, rng, kappa, 50)
                D_real = cv2_weights(kappa, reuse, arms)
                for s, Vh in Vs.items():
                    err = Vh - V
                    rows.append(dict(dataset=tag, scenario=scen, D_target=D,
                                     D_real=D_real, rep=rep, strategy=s, budget=N,
                                     rmse=float(np.sqrt((err ** 2).mean())),
                                     bias=float(err.mean())))
            print(f"  {tag} {scen} done", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "hetero_sim_raw.tsv", sep="\t", index=False)
    S = D.groupby(["dataset", "scenario", "strategy"]).agg(
        rmse_mean=("rmse", "mean"), rmse_sd=("rmse", "std"),
        n=("rmse", "size")).reset_index()
    piv = S.pivot_table(index=["dataset", "scenario"], columns="strategy",
                        values="rmse_mean")
    W = D.pivot_table(index=["dataset", "scenario", "rep"],
                      columns="strategy", values="rmse")
    rel = W.div(W["frequency"], axis=0)
    rel_mean = rel.groupby(level=[0, 1]).mean().add_prefix("rel_")
    rel_lo = rel.groupby(level=[0, 1]).quantile(0.025).add_prefix("rel_lo_")
    rel_hi = rel.groupby(level=[0, 1]).quantile(0.975).add_prefix("rel_hi_")
    win = (rel < 1).groupby(level=[0, 1]).mean().add_prefix("win_")
    Dm = D.groupby(["dataset", "scenario"]).agg(
        D_target=("D_target", "first"), D_mean=("D_real", "mean"),
        D_first=("D_real", "first"))
    Dm["R_theory_mean"] = (D.assign(R_th=1 / np.sqrt(1 + D.D_real))
                           .groupby(["dataset", "scenario"]).R_th.mean())
    Dm["R_theory_at_mean"] = 1 / np.sqrt(1 + Dm["D_mean"])
    out = (piv.join(rel_mean).join(rel_lo).join(rel_hi).join(win).join(Dm)
           .reset_index())
    out.to_csv(OUT / "hetero_sim_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(out.round(4).to_string())


if __name__ == "__main__":
    main()