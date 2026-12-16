#!/usr/bin/env python3
"""Deterministic rank-probability oracle for the frozen V6 design."""
from functools import lru_cache
from itertools import combinations
import argparse
import csv
import sys

import numpy as np
from scipy.special import ndtr, ndtri
from numpy.polynomial.legendre import leggauss

DESIGNS = [
    (3, 2, 1, 120, 1, [.04, 0, 0], [.03, .015, .09], 0),
    (4, 3, 1, 7, 2, [.04, .012, .008, -.005], [.025, .055, .032, .080], .35),
    (4, 3, 2, 7, 2, [.04, .012, .008, -.005], [.025, .055, .032, .080], .35),
    (5, 4, 2, 8, 3, [.045, .02, .008, .007, -.02], [.03, .047, .028, .075, .038], .65),
]


@lru_cache(maxsize=None)
def grid(order, dims):
    nodes, w = leggauss(order)
    nodes, w = (nodes + 1) / 2, w / 2
    us = np.meshgrid(*([nodes] * dims), indexing="ij")
    weights = np.meshgrid(*([w] * dims), indexing="ij")
    return [u.ravel() for u in us], np.prod(weights, axis=0).ravel()


def orthant(mu, cov, order):
    # Triangular conditioning maps the orthant to the unit hypercube.
    scale = np.sqrt(np.diag(cov))
    mu, corr = np.asarray(mu) / scale, cov / np.outer(scale, scale)
    idx = np.argsort(mu)
    mu = mu[idx]
    chol = np.linalg.cholesky(corr[np.ix_(idx, idx)])
    if len(mu) == 1:
        return float(ndtr(mu[0]))
    uniforms, weights = grid(order, len(mu) - 1)
    seq = []
    for i in range(len(mu)):
        shift = sum((chol[i, j] * seq[j] for j in range(i)), 0)
        # Negate the latent standard normals to integrate over upper bounds.
        p = ndtr((mu[i] - shift) / chol[i, i])
        weights = weights * p
        if i < len(mu) - 1:
            seq.append(ndtri(np.clip(uniforms[i] * p,
                                     np.finfo(float).tiny, 1 - np.finfo(float).eps)))
    return float(weights.sum())


def rank_probs(mu, cov, k, order):
    n = len(mu)
    eye = np.eye(n)
    total = {}
    for winners in combinations(range(n), k):
        outside = [j for j in range(n) if j not in winners]
        if not outside:
            total[winners] = 1.
            continue
        v = 0.
        # Disjoint decomposition by largest-scoring loser. Each pivot
        # reduces comparisons to N−1 linearly independent contrasts.
        for anchor in outside:
            a = np.stack([eye[j] - eye[anchor] for j in winners] +
                         [eye[anchor] - eye[j] for j in outside if j != anchor])
            v += orthant(a @ mu, a @ cov @ a.T, order)
        total[winners] = v
    return total


def estimate(mu, cov, k, r, t, lag, lam, order, inner_sign=1):
    outer = rank_probs(mu, cov * (1 + lam) / t, k, order)
    values = []
    for selected, p in outer.items():
        sub = np.array(selected)
        means = inner_sign * mu[sub]
        inner = rank_probs(means, cov[np.ix_(sub, sub)] / lag, r, order)
        payoff_terms = [q * (means[list(winners)].mean() - means.mean())
                        for winners, q in inner.items()]
        values.append((p - 1 / len(outer)) * sum(payoff_terms))
    return sum(values), sum(outer.values())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orders", type=int, nargs="+", default=[48, 96, 144])
    args = p.parse_args()
    rows = csv.writer(sys.stdout)
    rows.writerow(["cell", "setting", "order", "target", "sum_outer",
                   "common_shift_error", "permutation_error", "complement_error",
                   "common_covariance_error"])
    for order in args.orders:
        for cell, (n, k, r, t, lag, mu, sigma, rho) in enumerate(DESIGNS):
            mu, sigma = np.array(mu), np.array(sigma)
            cov = np.outer(sigma, sigma) * rho ** np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
            perm = np.roll(np.arange(n), 1)
            for setting, factor in [("boundary", 1), ("interior", 2)]:
                lam = factor * lag / (t - lag)
                def est(a, s, j, inner_sign=1):
                    return estimate(a, s, k, j, t, lag, lam, order, inner_sign)[0]
                target, total = estimate(mu, cov, k, r, t, lag, lam, order)
                rows.writerow([cell, setting, order, target, total,
                               est(mu + .12, cov, r) - target,
                               est(mu[perm], cov[np.ix_(perm, perm)], r) - target,
                               (k-r) / r * est(mu, cov, k-r, -1) - target,
                               est(mu, cov + np.full((n,n), .05**2), r) - target])


if __name__ == "__main__":
    main()
