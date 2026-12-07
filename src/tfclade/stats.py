"""Multiple testing and resampling, kept in one place so every script agrees."""
from __future__ import annotations

import numpy as np


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """Return BH-adjusted p-values (q-values), monotone and capped at 1."""
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n, dtype=float)
    q[order] = np.clip(ranked, 0, 1)
    return q


def empirical_p(observed: float, null: np.ndarray, tail: str = "greater") -> float:
    """Permutation p-value with the +1 correction, so it is never zero."""
    null = np.asarray(null, dtype=float)
    if tail == "greater":
        hits = int(np.sum(null >= observed))
    elif tail == "less":
        hits = int(np.sum(null <= observed))
    else:
        centre = null.mean()
        hits = int(np.sum(np.abs(null - centre) >= abs(observed - centre)))
    return (hits + 1) / (null.size + 1)


def cluster_bootstrap(values: np.ndarray, clusters: np.ndarray, statistic=np.mean,
                      n: int = 2000, seed: int = 0, alpha: float = 0.05):
    """Bootstrap a statistic by resampling *clusters*, not rows.

    Sequences from one genus are not independent observations, so a confidence
    interval drawn over sequences is too narrow.  Resampling whole clusters
    (species or genera) gives an interval that respects the real unit of
    replication.
    """
    values = np.asarray(values)
    clusters = np.asarray(clusters)
    groups = [values[clusters == c] for c in np.unique(clusters)]
    rng = np.random.default_rng(seed)
    draws = np.empty(n, dtype=float)
    k = len(groups)
    for i in range(n):
        pick = rng.integers(0, k, size=k)
        draws[i] = statistic(np.concatenate([groups[j] for j in pick]))
    lo, hi = np.quantile(draws, [alpha / 2, 1 - alpha / 2])
    return float(statistic(values)), float(lo), float(hi)
