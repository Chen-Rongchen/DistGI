"""DistGI calibration core: unique perturbation arm caching and weighted-moment bootstrap.

Algebraic identity (exact, not a separate estimator):
  Constrained data Y11_0 = mean(Y11) + c * (Y11 - mean(Y11)), with c^2 = s11_0^2 / s11^2.
  Resampled variance satisfies log var*(Y11_0) = log var*(Y11) + 2 log c,
  so V0* = D[log var*] + 2 log c, where c is fixed prior to resampling.

Sample variances use ddof=1 consistently, and the null reference uses the matching
estimator to avoid sample-size-induced reference bias.
"""
from pathlib import Path

import numpy as np

PROC = Path("data/processed")


def load_dataset(tag, min_arm):
    """Return (AnnData, arm dict mapping condition -> (N, Y, Y2), list of four-arm combos)."""
    import anndata as ad
    A = ad.read_h5ad(PROC / f"{tag}_four_arm.h5ad")
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    targets = A.obs.targets.astype(str).values

    conds = ["NT"] + sorted({s for s in np.unique(targets)
                             if "+" not in s and s != "NT"}) + \
            sorted({s for s in np.unique(targets) if "+" in s})
    cond_idx = {c: i for i, c in enumerate(conds)}
    arms = {}
    for c in conds:
        sel = R[targets == c]
        if len(sel) == 0:
            continue
        arms[c] = (len(sel), sel, sel ** 2)

    combos = []
    for c in conds:
        if "+" not in c:
            continue
        a, b = c.split("+")
        if a in arms and b in arms and "NT" in arms:
            if min(arms["NT"][0], arms[a][0], arms[b][0], arms[c][0]) < min_arm:
                continue
            combos.append((c, a, b, "NT"))
    return A, arms, combos


def observed(A, tag):
    """Extract program matrix, target labels, and program names for observed V_raw and M."""
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    t = A.obs.targets.astype(str).values
    names = [str(x) for x in A.uns["program_names"]]
    return R, t, names


def sample_sizes(arms, combos):
    n = {c: arms[c][0] for c in arms}
    return n


def bootstrap_logvar(arms, conds, rng, chunk):
    """Return chunk x P log-variance matrix per unique condition via multinomial weighted moments (equivalent to row resampling)."""
    out = {}
    for c in conds:
        N, Y, Y2 = arms[c]
        w = rng.multinomial(N, np.full(N, 1.0 / N), size=chunk).astype(np.float64)
        w1 = w @ Y
        w2 = w @ Y2
        var = (w2 - w1 ** 2 / N) / (N - 1)
        out[c] = np.log(np.maximum(var, 1e-300))
    return out


def null_scale(arms, combos, ddof=0):
    """Compute the null-constrained scaling shift 2 * log(c) for each combo and program.

    ddof=0 (default, since 2026-12-11): constrains the empirical population variance to match
    the expectation under resampling with replacement, giving exact null expectation I = 0;
    ddof=1 is retained only for reproducing legacy results.
    """
    scale = {}
    for c, a, b, nt in combos:
        _, Y11, _ = arms[c]
        s11 = Y11.std(0, ddof=ddof)
        s10 = arms[a][1].std(0, ddof=ddof)
        s01 = arms[b][1].std(0, ddof=ddof)
        s00 = arms[nt][1].std(0, ddof=ddof)
        ref = s10 * s01 / np.maximum(s00, 1e-12)
        cc = ref / np.maximum(s11, 1e-12)
        scale[c] = 2.0 * np.log(np.maximum(cc, 1e-12))
    return scale


def stat_matrix(A, combos):
    """Compute observed V_raw and M matrices of shape (n_combos, n_programs)."""
    R = np.asarray(A.obsm["programs"], dtype=np.float64)
    t = A.obs.targets.astype(str).values
    cache = {}
    for name in {x for c in combos for x in (c[0], c[1], c[2], c[3])}:
        sel = R[t == name]
        cache[name] = (sel.mean(0), np.log(np.maximum(sel.var(0, ddof=1), 1e-300)),
                       sel.std(0, ddof=1))
    V = np.empty((len(combos), R.shape[1]))
    M = np.empty_like(V)
    for i, (c, a, b, nt) in enumerate(combos):
        lp = {k: cache[k][1] for k in (c, a, b, nt)}
        mu = {k: cache[k][0] for k in (c, a, b, nt)}
        V[i] = lp[c] - lp[a] - lp[b] + lp[nt]
        M[i] = (mu[c] - mu[a] - mu[b] + mu[nt]) / np.maximum(cache[nt][2], 1e-12)
    return V, M


def exceed_counts(arms, combos, Vobs, scale, rng, n_resamples, chunk, seed):
    """Accumulate exceedance counts |V0*| >= |Vobs|. Returns integer matrix K (n_combos x n_programs)."""
    conds = sorted(arms)
    cidx = {c: i for i, c in enumerate(conds)}
    idx11 = np.array([cidx[c] for c, *_ in combos])
    idx10 = np.array([cidx[a] for _, a, b, nt in combos])
    idx01 = np.array([cidx[b] for _, a, b, nt in combos])
    idx00 = np.array([cidx[nt] for _, a, b, nt in combos])
    sc = np.stack([scale[c] for c, *_ in combos])

    K = np.zeros_like(Vobs, dtype=np.int64)
    thr = np.abs(Vobs)
    done = 0
    while done < n_resamples:
        b = min(chunk, n_resamples - done)
        lv = bootstrap_logvar(arms, conds, rng, b)
        L = np.stack([lv[c] for c in conds])                    # conds x b x P
        # Batch over combos to bound peak memory
        BATCH = 2000
        for lo in range(0, len(combos), BATCH):
            hi = min(lo + BATCH, len(combos))
            v0 = (L[idx11[lo:hi]] - L[idx10[lo:hi]]
                  - L[idx01[lo:hi]] + L[idx00[lo:hi]] + sc[lo:hi, None, :])
            K[lo:hi] += (np.abs(v0) >= thr[lo:hi, None, :]).sum(axis=1)
        done += b
    return K