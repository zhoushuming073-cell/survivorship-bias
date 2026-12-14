"""Ex-post and ex-ante asset pool selection operators."""

from __future__ import annotations

from typing import Dict, Any
import numpy as np


def compute_full_period_score(R: np.ndarray, mode: str = "sum") -> np.ndarray:
    """
    Compute full-period selection score S_i for panel R of shape (n_rep, N, T).
    - mode == "sum": additive simple return sum sum_{t=1}^T R_{it}
    - mode == "compound": geometric cumulative return prod_{t=1}^T (1 + R_{it}) - 1
    """
    if mode == "sum":
        return R.sum(axis=2)
    elif mode == "compound":
        # Guard against R <= -1 in unbounded Gaussian stress checks by clipping 1+R at 1e-12
        gross = np.clip(1.0 + R, 1e-12, None)
        return np.exp(np.log(gross).sum(axis=2)) - 1.0
    else:
        raise ValueError(f"Unknown selection mode: {mode}")


def select_expost_topk(
    R: np.ndarray,
    K: int,
    mode: str = "sum",
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """
    Select Top-K assets by full-period score per replication.
    Returns index array of shape (n_rep, K) sorted ascending by asset index for determinism.
    """
    n_rep, N, _ = R.shape
    if K < 1 or K > N:
        raise ValueError(f"Require 1 <= K <= N, got K={K}, N={N}")
    if K == N:
        return np.broadcast_to(np.arange(N)[None, :], (n_rep, N)).copy()

    scores = compute_full_period_score(R, mode=mode)
    if rng is not None:
        # Infinitesimal deterministic tie-breaker if discrete ties ever occur
        scores = scores + rng.uniform(-1e-14, 1e-14, size=scores.shape)
    idx = np.argpartition(scores, N - K, axis=1)[:, N - K :]
    idx.sort(axis=1)
    return idx


def select_control_random(
    rng: np.random.Generator,
    n_rep: int,
    N: int,
    K: int,
) -> np.ndarray:
    """
    Ex-ante uniform random selection of K distinct assets without replacement per replication,
    strictly independent of R. Returns index array (n_rep, K) sorted ascending.
    """
    if K < 1 or K > N:
        raise ValueError(f"Require 1 <= K <= N, got K={K}, N={N}")
    if K == N:
        return np.broadcast_to(np.arange(N)[None, :], (n_rep, N)).copy()
    u = rng.random((n_rep, N))
    idx = np.argpartition(u, K, axis=1)[:, :K]
    idx.sort(axis=1)
    return idx


def select_fixed_threshold(
    R: np.ndarray,
    c: float,
    rng: np.random.Generator,
    mode: str = "sum",
) -> Dict[str, Any]:
    """
    Fixed-threshold ex-post selection U_c = {i : S_i > c} paired with matched-size ex-ante
    random control pools. Explicitly tracks empty (K_c=0), singleton (K_c=1), and valid (K_c>=2)
    replications.
    """
    n_rep, N, _ = R.shape
    scores = compute_full_period_score(R, mode=mode)
    ep_mask = scores > c
    K_c = ep_mask.sum(axis=1)

    empty_mask = K_c == 0
    single_mask = K_c == 1
    valid_mask = K_c >= 2

    # Matched-size random control masks: for each rep with K_c = k, pick first k of random perm
    rand_keys = rng.random((n_rep, N))
    ranks = np.argsort(np.argsort(rand_keys, axis=1), axis=1)
    ctrl_mask = ranks < K_c[:, None]

    return {
        "ep_mask": ep_mask,
        "ctrl_mask": ctrl_mask,
        "K_c": K_c,
        "empty_mask": empty_mask,
        "single_mask": single_mask,
        "valid_mask": valid_mask,
        "p_empty": float(empty_mask.mean()),
        "p_single": float(single_mask.mean()),
        "p_valid": float(valid_mask.mean()),
    }
