"""Budget integerization fix: allocate rounding residuals by marginal gain.

Marginal gain: dJ_a = c_a / (n_a * (n_a + 1)), where c_a = r_a * (kappa_a - 1)
(uniform treats kappa as identical with c_a = r_a; original preserves its
proportional allocation rule before filling the remainder).

Only adjusts post-rounding residuals so that sum(n) == N holds exactly.
"""
from __future__ import annotations

import numpy as np


def fill_remainder(n, N, capv, n_min, weights):
    """Allocate integer rounding residuals one by one to the arm with highest marginal gain until sum(n) == N.

    n       Current integer allocation (copied and returned)
    N       Target total budget
    capv    Per-arm capacity upper bounds
    n_min   Lower bound per arm
    weights Per-arm weights c_a = r_a * (kappa_a - 1)
    """
    n = np.asarray(n, dtype=np.int64).copy()
    capv = np.asarray(capv, dtype=np.int64)
    w = np.asarray(weights, dtype=float)

    # Handle overspend first: reclaim from the arm with lowest marginal loss (above lower bound)
    guard = 0
    while n.sum() > N and guard < 100000:
        guard += 1
        slack = n - n_min
        avail = slack > 0
        if not avail.any():
            break
        # Marginal loss = c / ((n - 1) * n); reclaim from the arm with minimum loss
        loss = np.where(avail, w / np.maximum((n - 1) * n, 1), np.inf)
        i = int(np.argmin(loss))
        n[i] -= 1

    # Then handle underspend: fill by highest marginal gain
    guard = 0
    while n.sum() < N and guard < 100000:
        guard += 1
        room = capv - n
        avail = room > 0
        if not avail.any():
            break
        gain = np.where(avail, w / np.maximum(n * (n + 1), 1), -np.inf)
        i = int(np.argmax(gain))
        n[i] += 1

    return n


def allocate_with_remainder(base_n, N, capv, n_min, weights):
    """Round base allocation, clip to bounds, and use fill_remainder to match budget N exactly."""
    n = np.rint(np.asarray(base_n, float)).astype(np.int64)
    n = np.clip(n, n_min, capv)
    return fill_remainder(n, N, capv, n_min, weights)