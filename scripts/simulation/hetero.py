"""Generator for Section 2C.3: sample observations with specified parent kurtosis.

The generalized normal (Subbotin) distribution has Pearson kurtosis

    kappa(beta) = Gamma(5/beta) Gamma(1/beta) / Gamma(3/beta)^2

where beta = 2 is Gaussian (kappa = 3), beta < 2 is heavy-tailed (kappa > 3), and
beta > 2 is light-tailed, approaching Uniform (kappa -> 1.8) as beta -> inf.
Thus generalized normal spans (1.8, inf), covering the 2.2-9.0 range.
For kappa < 3, the implementation uses a symmetric Beta(a, a) distribution:

    kappa(a) = 3 - 6 / (2a + 3)     (a = 1 gives Uniform with kappa = 1.8; a < 1 approaches 1)

Both families are symmetric and standardized by theoretical mean and standard deviation
(never sample moments, which would make sample variance constant). The caller caps
kappa at >= 1.85 to avoid extreme Beta boundary behavior.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, special, stats

LOG2PI = np.log(2 * np.pi)


def gennorm_kurtosis(beta: float) -> float:
    return float(special.gamma(5 / beta) * special.gamma(1 / beta)
                 / special.gamma(3 / beta) ** 2)


def beta_kurtosis(a: float) -> float:
    return 3.0 - 6.0 / (2.0 * a + 3.0)


def family_for(kappa: float):
    """Return (family, param, mean, sd), where mean and sd are theoretical moments."""
    kappa = float(kappa)
    if abs(kappa - 3.0) < 1e-8:
        return ("norm", 0.0, 0.0, 1.0)
    if kappa > 3.0:
        beta = optimize.brentq(lambda b: gennorm_kurtosis(b) - kappa, 0.2, 2.0,
                               xtol=1e-10)
        sd = np.sqrt(special.gamma(3 / beta) / special.gamma(1 / beta))
        return ("gennorm", float(beta), 0.0, float(sd))
    a = (6.0 / (3.0 - kappa) - 3.0) / 2.0
    if a <= 1.0:
        raise ValueError(f"kappa={kappa} is below the representable range of symmetric Beta (requires kappa > 1.8)")
    sd = np.sqrt(1.0 / (4.0 * (2.0 * a + 1.0)))
    return ("beta", float(a), 0.5, float(sd))


def draw(kappa: float, n: int, rng) -> np.ndarray:
    """Draw n samples with target parent kurtosis, standardized by theoretical moments (mean 0, var 1)."""
    fam, p, mu, sd = family_for(kappa)
    if fam == "norm":
        z = rng.standard_normal(n)
    elif fam == "gennorm":
        z = stats.gennorm.rvs(p, size=n, random_state=rng)
    else:
        z = stats.beta.rvs(p, p, size=n, random_state=rng)
    return (np.asarray(z, float) - mu) / sd


def pearson_kurtosis(x) -> float:
    x = np.asarray(x, float)
    m, s = x.mean(), x.std(ddof=1)
    return float(((x - m) ** 4).mean() / max(s ** 4, 1e-300))


def self_check(kappas=(2.2, 2.5, 3.0, 5.0, 9.0), n=200_000, seed=20261211):
    rng = np.random.default_rng(seed)
    out = []
    for k in kappas:
        fam, p, mu, sd = family_for(k)
        x = draw(k, n, rng)
        out.append(dict(target=k, family=fam, param=p,
                        empirical=pearson_kurtosis(x),
                        mean=x.mean(), sd=x.std(ddof=1)))
    return out


if __name__ == "__main__":
    for r in self_check():
        print(f"kappa={r['target']:4.1f}  family={r['family']:7s} param={r['param']:.4f}  "
              f"empirical={r['empirical']:.3f}  mean={r['mean']:+.4f}  sd={r['sd']:.4f}")