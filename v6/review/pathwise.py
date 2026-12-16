#!/usr/bin/env python3
"""Reference implementation of V6 angular correction via linear algebra, not trigonometric roots."""
from itertools import combinations
from math import sqrt, pi
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check


def direct(s, c, d, k, r, t, lag):
    n = len(s)
    subsets = list(combinations(range(n), k))
    lam = lag / (t - lag)
    b, v = sqrt(lam / t), 1 / sqrt(lam * t)
    A, U = s + b * c, s - v * c
    def selected(a):
        return frozenset(sorted(range(n), key=lambda j: (-a[j], j))[:k])
    def weight(pool, live):
        return int(pool == live) - 1 / len(subsets)
    def active(u, pool):
        ranked = sorted(pool, key=lambda j: (-u[j], j))
        return sum(u[j] for j in ranked[:r]) / r - sum(u[j] for j in pool) / k
    live = selected(A)
    est = 0.
    for pool in subsets:
        pool = frozenset(pool)
        est += weight(pool, live) * active(U, pool)
        for j, m in combinations(sorted(pool), 2):
            g, h = c[j] - c[m], d[j] - d[m]
            x = (s[j] - s[m]) / v
            sq = g * g + h * h
            if x * x >= sq:
                continue
            p = sqrt(sq - x * x)
            loc = (g * c + h * d) * x / sq
            side = (-h * c + g * d) * p / sq
            for cr in (loc + side, loc - side):
                ax, ux = s + b * cr, s - v * cr
                tie = (ux[j] + ux[m]) * .5
                if sum(ux[u] > tie for u in pool if u not in (j, m)) == r - 1:
                    est -= p * weight(pool, selected(ax)) / (2 * pi * v * r * lag)
    return est


def main():
    rng = np.random.default_rng(836153)
    maxdiff = 0.
    for i in range(4):
        k, r, t, lag, mu, cov = check.configuration(i)
        n = len(mu)
        lam = lag / (t - lag)
        S = mu + rng.multivariate_normal(np.zeros(n), cov / t, 100)
        C = rng.multivariate_normal(np.zeros(n), cov, 100)
        D = rng.multivariate_normal(np.zeros(n), cov, 100)
        produced, _ = check.model_estimate(S, C, D, k, r, t, lag, lam, True)
        for shift in (.2, -.3):
            moved, _ = check.model_estimate(S + shift, C - 2 * shift, D + shift, k, r, t, lag, lam, True)
            assert np.max(np.abs(moved - produced)) < 1e-13
        expected = np.array([direct(s, c, d, k, r, t, lag) for s, c, d in zip(S, C, D)])
        maxdiff = max(maxdiff, np.max(np.abs(produced - expected)))
    print("400 independent endpoint path checks; maximum error:", maxdiff)
    assert maxdiff < 1e-13


if __name__ == "__main__":
    main()
