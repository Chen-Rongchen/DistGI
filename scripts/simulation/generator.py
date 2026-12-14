"""Unified simulation data generator: shared ground-truth parameters and sampling for Modules A/B.

Design constraints
------------------
* Ground-truth parameters (true_logvar / true_kurtosis / true_V / true_direction) correspond
  one-to-one with observed samples across all three estimation tiers.
* Shared perturbation arms: the true parameters and sampled cells of each NT or single-perturbation
  arm are reused across all associated dual perturbations rather than generated independently.
* Exact null by construction: sigma_11^2 = (sigma_10^2 * sigma_01^2 / sigma_00^2) * exp(V_true),
  so the multiplicative variance reference holds identically at V_true = 0 without post-hoc scaling.

All standardized parent distributions satisfy E[Z] = 0 and Var(Z) = 1.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


# ---------------------------------------------------------------- distributions

def standardize(z):
    """Standardize array to zero sample mean and unit sample variance."""
    z = np.asarray(z, dtype=float)
    return (z - z.mean()) / z.std(ddof=1)


def draw(name, n, rng):
    """Draw samples from a parent distribution standardized by theoretical moments (mean 0, var 1).

    Note: never standardize by sample moments, which would fix Var(s^2) = 0 and remove
    log-variance sampling variability.
    """
    if name == "gaussian":
        return rng.standard_normal(n)
    if name == "t6":
        df = 6.0
        return rng.standard_t(df, n) / np.sqrt(df / (df - 2.0))
    if name == "t4":
        return None if False else _t_std(4.0, n, rng)
    if name == "lognorm":
        s = 0.8
        z = rng.lognormal(0.0, s, n)
        # lognormal(mu=0, s) has mean exp(s^2/2) and variance (exp(s^2) - 1) * exp(s^2)
        m = np.exp(s * s / 2.0)
        v = (np.exp(s * s) - 1.0) * np.exp(s * s)
        return (z - m) / np.sqrt(v)
    if name == "mixture":
        mix = rng.random(n) < 0.2
        z = rng.standard_normal(n)
        z[mix] += 2.0
        # Mixture has theoretical mean 0.2 * 2 = 0.4 and variance 1 + 0.2 * 0.8 * 4 = 1.64
        return (z - 0.4) / np.sqrt(1.64)
    raise ValueError(f"Unknown distribution: {name}")


def _t_std(df, n, rng):
    """Standardize Student-t draws by theoretical variance df / (df - 2)."""
    return rng.standard_t(df, n) / np.sqrt(df / (df - 2.0))


def kurtosis_expectation(name):
    """Theoretical Pearson kurtosis of each parent distribution (for testing)."""
    return {"gaussian": 3.0, "t6": 6.0, "t4": None,
            "lognorm": None, "mixture": None}[name]


# ---------------------------------------------------------------- network

@dataclass
class Arm:
    """Ground-truth parameters for a unique perturbation arm."""
    name: str
    mu: float                       # mean program activity
    sd: float                       # true standard deviation
    dist: str                       # parent distribution name
    logvar: float = field(init=False)

    def __post_init__(self):
        self.logvar = float(np.log(self.sd ** 2))


def build_network(rng, n_single=6, n_pairs=None, dist="gaussian",
                  single_effect="medium", nt_sd=1.0, nt_mu=0.0,
                  v_true_grid=(-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6),
                  anchor=None):
    """Construct a perturbation network with shared NT, single, and dual arms.

    Parameters
    ----------
    single_effect : {'none', 'weak', 'medium', 'strong'}
        Log-scale magnitude of single-perturbation effects on standard deviation.
    anchor : str, optional
        If specified, constructs a star network of X+anchor pairs (mimicking FDPS in Replogle).
    """
    eff = {"none": 0.0, "weak": 0.15, "medium": 0.35, "strong": 0.6}[single_effect]

    arms = {"NT": Arm("NT", nt_mu, nt_sd, dist)}

    singles = [f"G{i}" for i in range(n_single)]
    for g in singles:
        # Single-perturbation variance effect with random sign
        d = eff * rng.choice([-1.0, 1.0])
        arms[g] = Arm(g, nt_mu + rng.normal(0, 0.2), nt_sd * float(np.exp(d)), dist)

    pairs = []
    if anchor is not None:
        for g in singles:
            pairs.append((g, anchor))
    else:
        allg = singles + ([anchor] if anchor else [])
        for i, a in enumerate(allg):
            for b in allg[i + 1:]:
                pairs.append((a, b))
    if n_pairs is not None:
        pairs = pairs[:n_pairs]

    combos = []
    for (a, b) in pairs:
        key = f"{min(a,b)}+{max(a,b)}"
        V = float(rng.choice(v_true_grid))
        # Construct true dual-perturbation variance matching multiplicative reference + V_true
        sd11 = float(np.sqrt(arms[a].sd ** 2 * arms[b].sd ** 2
                             / arms["NT"].sd ** 2 * np.exp(V)))
        arms[key] = Arm(key, nt_mu + rng.normal(0, 0.3), sd11, dist)
        combos.append(dict(pair=key, a=a, b=b, nt="NT", V_true=V))
    return arms, combos


# ---------------------------------------------------------------- sampling

def sample_arms(arms, n_per_arm, rng):
    """Sample cells per arm once; shared arms are reused across all combinations.

    n_per_arm : int or dict mapping arm name -> sample size n.
    """
    out = {}
    for name, arm in arms.items():
        n = n_per_arm if isinstance(n_per_arm, int) else int(n_per_arm[name])
        z = draw(arm.dist, n, rng)
        out[name] = arm.mu + arm.sd * z
    return out


def true_direction(arms, combo):
    """True single-arm direction sign: -1 ('narrow') if sd < NT, +1 ('widen') if sd > NT."""
    d = []
    for k in (combo["a"], combo["b"]):
        d.append(np.sign(np.log(arms[k].sd ** 2) - np.log(arms[combo["nt"]].sd ** 2)))
    return tuple(d)


# ---------------------------------------------------------------- estimators

def logvar(x):
    return float(np.log(max(np.var(x, ddof=1), 1e-300)))


def est_V(data, combo):
    """Four-arm plug-in estimator V_raw."""
    return (logvar(data[combo["pair"]]) - logvar(data[combo["a"]])
            - logvar(data[combo["b"]]) + logvar(data[combo["nt"]]))


def est_M(data, combo, nt_sd):
    return ((data[combo["pair"]].mean() - data[combo["a"]].mean()
             - data[combo["b"]].mean() + data[combo["nt"]].mean()) / nt_sd)


def classify_direction(data, arms_names, nt="NT"):
    """Classify single-arm variance direction from observed data (estimated grouping)."""
    d = []
    for k in arms_names:
        d.append(np.sign(logvar(data[k]) - logvar(data[nt])))
    return tuple(d)


def kurt_pearson(x):
    x = np.asarray(x, float)
    m, s = x.mean(), x.std(ddof=1)
    return float(((x - m) ** 4).mean() / max(s ** 4, 1e-300))


def se_kurtosis(data, combo):
    """Kurtosis-adjusted theoretical standard error of V: sqrt(sum((kappa - 1) / n))."""
    tot = 0.0
    for k in (combo["pair"], combo["a"], combo["b"], combo["nt"]):
        x = data[k]
        tot += (kurt_pearson(x) - 1.0) / len(x)
    return float(np.sqrt(tot))


def se_gaussian(data, combo):
    """Gaussian-assumption standard error of V."""
    return float(np.sqrt(sum(2.0 / len(data[k])
                             for k in (combo["pair"], combo["a"], combo["b"], combo["nt"]))))