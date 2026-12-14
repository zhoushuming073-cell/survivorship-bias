"""
V3 Exact Analytical Random-Subset Control for Linear Strategies (R5)
and Unified-Coordinate Cross-Window Rolling Transaction Cost Engine (R6).
"""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np


# ===========================================================================
# 1. R5: Exact O(N) Analytical Uniform Random-Subset Mean for L-MOM / L-REV
# ===========================================================================
def analytical_random_subset_lmom_mean(
    R_TN: np.ndarray,
    K: int,
    L: int,
    eval_start: int,
) -> Tuple[np.ndarray, float]:
    """
    Exact uniform average of L-MOM active return g_t(U) over ALL binom(N, K)
    equal-probability K-subsets U of {0, ..., N-1}:

      E_U[g_t(U)] = ((K - 1) / K) * (N / (N - 1)) * g_t(Full N),

    where g_t(Full N) = (1/N) * sum_{i=1}^N (s_{i,t} - bar_s_t) * r_{i,t}.
    For L-REV, the exact random-subset average is simply -E_U[g_t(U)].

    Zero Monte Carlo subset-sampling variance; O(T * N) time complexity!
    """
    T, N = R_TN.shape
    if K < 2 or K > N:
        raise ValueError(f"Require 2 <= K <= N, got N={N}, K={K}")
    csum = np.vstack([np.zeros((1, N)), np.cumsum(R_TN, axis=0)])
    S = (csum[eval_start:T] - csum[eval_start - L:T - L]) / float(L)
    R_ev = R_TN[eval_start:T, :]
    g_full = ((S - S.mean(axis=1, keepdims=True)) * R_ev).mean(axis=1)
    factor = ((K - 1.0) / float(K)) * (float(N) / float(N - 1))
    ser = factor * g_full
    return ser, float(ser.mean())


# ===========================================================================
# 2. R6: Unified-Coordinate Cross-Window Rolling Portfolio & TC Engine
# ===========================================================================
def _compute_signals(
    R_TN: np.ndarray,
    L: int,
    vol_window: int,
    eval_start: int,
    vol_floor: float = 1e-4,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute rolling L-month mean signal and vol_window-month sample std on full N coordinates."""
    T, N = R_TN.shape
    csum = np.vstack([np.zeros((1, N)), np.cumsum(R_TN, axis=0)])
    sig_mom = (csum[eval_start:T] - csum[eval_start - L:T - L]) / float(L)

    csum2 = np.vstack([np.zeros((1, N)), np.cumsum(R_TN * R_TN, axis=0)])
    w_sum = csum[eval_start:T] - csum[eval_start - vol_window:T - vol_window]
    w_sum2 = csum2[eval_start:T] - csum2[eval_start - vol_window:T - vol_window]
    var_w = np.maximum((w_sum2 - (w_sum * w_sum) / float(vol_window)) / max(vol_window - 1, 1), 0.0)
    sig_vol = np.maximum(np.sqrt(var_w), vol_floor)
    return sig_mom, sig_vol


def _target_weights_on_pool(
    sig_mom_t: np.ndarray,
    sig_vol_t: np.ndarray,
    pool: np.ndarray,
    strategy: str,
    N: int,
) -> np.ndarray:
    """
    Build target weight vector w_t in R^N (supported strictly on `pool`) for a single month t.
    Uses exact same portfolio definitions as PR #2 / PR #3:
      - EW:      1/K on pool
      - L-MOM:   (1/K) + (s_i - mean(s_pool))/K on pool  (overlay on EW)
      - L-REV:   (1/K) - (s_i - mean(s_pool))/K on pool
      - LO-MOM:  1/m on top m = max(1, K//2) of pool by sig_mom_t
      - LO-REV:  1/m on bottom m = max(1, K//2) of pool by sig_mom_t
      - IVOL:    (1/sig_vol_i) / sum(1/sig_vol_j) on pool
    """
    w = np.zeros(N, dtype=float)
    K = len(pool)
    if strategy == "EW":
        w[pool] = 1.0 / K
        return w

    s_p = sig_mom_t[pool]
    if strategy == "L-MOM":
        w[pool] = (1.0 / K) + (s_p - s_p.mean()) / float(K)
    elif strategy == "L-REV":
        w[pool] = (1.0 / K) - (s_p - s_p.mean()) / float(K)
    elif strategy in ("LO-MOM", "LO-REV"):
        m_half = max(1, K // 2)
        order = np.argsort(s_p, kind="mergesort")
        if strategy == "LO-MOM":
            chosen = pool[order[K - m_half:]]
        else:
            chosen = pool[order[:m_half]]
        w[chosen] = 1.0 / float(m_half)
    elif strategy == "IVOL":
        inv_v = 1.0 / sig_vol_t[pool]
        w[pool] = inv_v / inv_v.sum()
    else:
        raise ValueError(f"Unknown strategy: {strategy}")
    return w


def _simulate_full_coordinate_leg(
    W_full: np.ndarray,
    R_eval: np.ndarray,
    pool_by_t: List[np.ndarray],
    boundary_indices: List[int],
    tc_rate: float,
    initial_month_entry_tc: bool = False,
) -> Dict[str, Any]:
    r"""
    Simulate one portfolio leg on full N-asset coordinates across T_eval months,
    carrying drifted end-of-month weights continuously across ALL pool transitions!

    Convention (matching PR #3 interior months):
      - One-way turnover at month t: TO_t = 0.5 * ||w_t - w_{t-1}^drift||_1
      - Round-trip-consistent L1 TC deduction: cost_t = tc_rate * ||w_t - w_{t-1}^drift||_1 = 2 * tc_rate * TO_t
        (i.e. tc_bps is applied per unit of |Delta w_i|, exact same convention as PR #3 line 199 & 215!)
      - At month t = 0:
          * initial_month_entry_tc=False (default steady-state): dw_0 = 0 (initial build cost excluded, reported explicitly)
          * initial_month_entry_tc=True: dw_0 = ||w_0||_1 (initial build cost included)
      - At every month t >= 1 (including window boundaries!):
          w_{t-1}^drift = w_{t-1} * (1 + r_{t-1}) / max(1 + w_{t-1}^T r_{t-1}, 1e-6)
          Delta_i = |w_{t,i} - w_{t-1,i}^drift|
        Decomposed on pool sets U_{t-1} and U_t:
          * exit_L1:   sum_{i in U_{t-1} \ U_t} Delta_i   (exited assets sold down to 0)
          * entry_L1:  sum_{i in U_t \ U_{t-1}} Delta_i   (entering assets bought from 0)
          * retain_L1: sum_{i in U_{t-1} & U_t} Delta_i   (retained assets rebalanced)
    """
    T_eval, N = R_eval.shape
    r_gross = (W_full * R_eval).sum(axis=1)
    dw_l1 = np.zeros(T_eval, dtype=float)
    exit_l1 = np.zeros(T_eval, dtype=float)
    entry_l1 = np.zeros(T_eval, dtype=float)
    retain_l1 = np.zeros(T_eval, dtype=float)

    if initial_month_entry_tc and T_eval > 0:
        dw_l1[0] = float(np.abs(W_full[0]).sum())
        entry_l1[0] = dw_l1[0]

    for t in range(1, T_eval):
        denom = max(1.0 + float(r_gross[t - 1]), 1e-6)
        w_drift = W_full[t - 1] * (1.0 + R_eval[t - 1]) / denom
        diff = np.abs(W_full[t] - w_drift)
        dw_l1[t] = float(diff.sum())

        prev_set = set(int(x) for x in pool_by_t[t - 1])
        curr_set = set(int(x) for x in pool_by_t[t])
        exits = list(prev_set - curr_set)
        entries = list(curr_set - prev_set)
        retains = list(prev_set & curr_set)
        if exits:
            exit_l1[t] = float(diff[exits].sum())
        if entries:
            entry_l1[t] = float(diff[entries].sum())
        if retains:
            retain_l1[t] = float(diff[retains].sum())

    r_net = r_gross - tc_rate * dw_l1
    to_monthly = 0.5 * dw_l1  # one-way turnover per month

    # Boundary-specific one-way decompositions (note: for L1 decomposition, exit_l1 is the total sold weight
    # and entry_l1 is total bought weight; one-way TO = 0.5*(exit_l1 + entry_l1 + retain_l1))
    b_to = [float(to_monthly[b]) for b in boundary_indices]
    b_exit = [float(exit_l1[b]) for b in boundary_indices]
    b_entry = [float(entry_l1[b]) for b in boundary_indices]
    b_retain = [float(retain_l1[b]) for b in boundary_indices]

    mean_to = float(to_monthly[1:].mean()) if T_eval > 1 else 0.0
    if initial_month_entry_tc and T_eval > 0:
        mean_to = float(to_monthly.mean())

    return {
        "r_gross": r_gross,
        "r_net": r_net,
        "dw_l1": dw_l1,
        "to_monthly": to_monthly,
        "mean_to": mean_to,
        "boundary_to_list": b_to,
        "boundary_exit_l1": b_exit,
        "boundary_entry_l1": b_entry,
        "boundary_retain_l1": b_retain,
        "total_boundary_tc_drag": float(tc_rate * sum(dw_l1[b] for b in boundary_indices)),
        "mean_boundary_to": float(np.mean(b_to)) if b_to else 0.0,
    }


def compute_unified_coordinate_rolling_tc(
    R_TN: np.ndarray,
    pool_schedule: List[Tuple[int, int, np.ndarray]],
    L: int,
    vol_window: int,
    eval_start: int,
    strategies: List[str],
    tc_bps: float,
    vol_floor: float = 1e-4,
    initial_month_entry_tc: bool = False,
) -> Dict[str, Dict[str, Any]]:
    """
    Evaluate strategies vs EW benchmark across a piecewise-constant pool schedule
      pool_schedule = [(t_start, t_end, pool_indices), ...]
    on full N-asset coordinates with continuous cross-window holdings propagation.
    `t_start, t_end` are 0-based indices into the evaluation slice R_TN[eval_start:].
    """
    T, N = R_TN.shape
    T_eval = T - eval_start
    R_eval = R_TN[eval_start:T, :]
    sig_mom, sig_vol = _compute_signals(R_TN, L=L, vol_window=vol_window, eval_start=eval_start, vol_floor=vol_floor)
    tc_rate = tc_bps / 10000.0

    pool_by_t: List[np.ndarray] = [np.array([], dtype=int)] * T_eval
    boundary_indices: List[int] = []
    for wi, (t0, t1, pool_idx) in enumerate(pool_schedule):
        p_arr = np.sort(np.asarray(pool_idx, dtype=int))
        if wi > 0 and t0 < T_eval:
            boundary_indices.append(int(t0))
        for t in range(t0, min(t1, T_eval)):
            pool_by_t[t] = p_arr

    # Build EW leg weights across full N coordinates
    W_ew = np.zeros((T_eval, N), dtype=float)
    for t in range(T_eval):
        W_ew[t] = _target_weights_on_pool(sig_mom[t], sig_vol[t], pool_by_t[t], "EW", N)
    ew_leg = _simulate_full_coordinate_leg(
        W_ew, R_eval, pool_by_t, boundary_indices, tc_rate, initial_month_entry_tc=initial_month_entry_tc
    )

    out: Dict[str, Dict[str, Any]] = {}
    for s in strategies:
        W_s = np.zeros((T_eval, N), dtype=float)
        for t in range(T_eval):
            W_s[t] = _target_weights_on_pool(sig_mom[t], sig_vol[t], pool_by_t[t], s, N)
        s_leg = _simulate_full_coordinate_leg(
            W_s, R_eval, pool_by_t, boundary_indices, tc_rate, initial_month_entry_tc=initial_month_entry_tc
        )
        out[s] = {
            "act_gross": s_leg["r_gross"] - ew_leg["r_gross"],
            "act_net": s_leg["r_net"] - ew_leg["r_net"],
            "r_strat_gross": s_leg["r_gross"],
            "r_strat_net": s_leg["r_net"],
            "r_ew_gross": ew_leg["r_gross"],
            "r_ew_net": ew_leg["r_net"],
            "to_strat_monthly": s_leg["mean_to"],
            "to_ew_monthly": ew_leg["mean_to"],
            "strat_boundary_to_list": s_leg["boundary_to_list"],
            "ew_boundary_to_list": ew_leg["boundary_to_list"],
            "strat_exit_to_boundary": s_leg["boundary_exit_l1"],
            "strat_entry_to_boundary": s_leg["boundary_entry_l1"],
            "strat_retain_to_boundary": s_leg["boundary_retain_l1"],
            "ew_exit_to_boundary": ew_leg["boundary_exit_l1"],
            "ew_entry_to_boundary": ew_leg["boundary_entry_l1"],
            "ew_retain_to_boundary": ew_leg["boundary_retain_l1"],
            "strat_boundary_tc_drag_ann_pct": (s_leg["total_boundary_tc_drag"] / T_eval) * 1200.0,
            "ew_boundary_tc_drag_ann_pct": (ew_leg["total_boundary_tc_drag"] / T_eval) * 1200.0,
            "net_boundary_tc_impact_ann_pct": ((ew_leg["total_boundary_tc_drag"] - s_leg["total_boundary_tc_drag"]) / T_eval) * 1200.0,
            "n_boundaries": len(boundary_indices),
            "boundary_indices": boundary_indices,
        }
    return out
