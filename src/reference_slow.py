"""
Work Package A.2: Completely Independent Slow Reference Implementation.

Design rule: ZERO imports from src.selection, src.strategies, src.metrics, or src.theory_exact!
Implemented from first principles with explicit pure-Python loops over replications, periods,
and assets, plus exact brute-force enumeration of ALL C(N, K) control subsets for small N.

Used exclusively for differential auditing, tie-handling verification, turnover/drift/cost
verification, and hand-calculable micro-example checks against the vectorized fast pipeline.
"""

from __future__ import annotations

import itertools
import math
from typing import Dict, List, Sequence, Tuple
import numpy as np


def slow_full_period_scores(R_2d: Sequence[Sequence[float]], mode: str = "sum") -> List[float]:
    """Compute full-period score for each asset i = 0..N-1 from a 2D return matrix (N x T)."""
    N = len(R_2d)
    scores: List[float] = []
    for i in range(N):
        row = R_2d[i]
        if mode == "sum":
            scores.append(float(sum(row)))
        elif mode == "compound":
            acc = 0.0
            for r in row:
                g = max(1.0 + float(r), 1e-12)
                acc += math.log(g)
            scores.append(math.exp(acc) - 1.0)
        else:
            raise ValueError(f"Unknown mode: {mode}")
    return scores


def slow_select_topk(R_2d: Sequence[Sequence[float]], K: int, mode: str = "sum") -> List[int]:
    """Select Top-K asset indices (sorted ascending by asset index). Ties broken by larger score; exact ties arbitrary."""
    scores = slow_full_period_scores(R_2d, mode=mode)
    N = len(scores)
    # Sort indices by (score ascending, index ascending) -> take top K
    ranked = sorted(range(N), key=lambda idx: (scores[idx], idx))
    return sorted(ranked[N - K :])


def slow_weights_single_period(
    strategy: str,
    hist_2d: Sequence[Sequence[float]],
    lam: float = 1.0,
    vol_floor: float = 1e-6,
) -> List[float]:
    """
    Pure-Python period-t portfolio weights for K assets given history window hist_2d of shape (K x L).
    Matches definitions in theory/notation-and-assumptions.md verbatim.
    """
    K = len(hist_2d)
    L = len(hist_2d[0])
    if strategy == "EW":
        return [1.0 / K] * K

    sigs = [sum(hist_2d[i]) / L for i in range(K)]

    if strategy in ("L-MOM", "L-REV"):
        mean_sig = sum(sigs) / K
        sign = 1.0 if strategy == "L-MOM" else -1.0
        return [(1.0 / K) + sign * (lam / K) * (sigs[i] - mean_sig) for i in range(K)]

    if strategy in ("LO-MOM", "LO-REV", "LO-TOPQ"):
        m = max(1, int(math.floor(0.25 * K))) if strategy == "LO-TOPQ" else max(1, int(math.floor(0.50 * K)))
        m = min(m, K - 1) if K >= 2 else 1
        # Stable sort matching numpy mergesort: tie-break by original asset index ascending
        order = sorted(range(K), key=lambda i: (sigs[i], i))
        chosen = order[:m] if strategy == "LO-REV" else order[K - m :]
        w = [0.0] * K
        for idx in chosen:
            w[idx] = 1.0 / m
        return w

    if strategy == "POS-MOM":
        pos = [i for i in range(K) if sigs[i] > 0.0]
        if not pos:
            return [1.0 / K] * K
        w = [0.0] * K
        for idx in pos:
            w[idx] = 1.0 / len(pos)
        return w

    if strategy == "IVOL":
        if L < 2:
            raise ValueError("IVOL requires L >= 2")
        inv_vols = []
        for i in range(K):
            mu_i = sigs[i]
            var_i = sum((hist_2d[i][l] - mu_i) ** 2 for l in range(L)) / (L - 1.0)
            sd_i = math.sqrt(max(var_i, 0.0))
            inv_vols.append(1.0 / max(sd_i, vol_floor))
        tot = sum(inv_vols)
        return [v / tot for v in inv_vols]

    raise ValueError(f"Unknown strategy: {strategy}")


def slow_evaluate_single_pool(
    R_pool_2d: Sequence[Sequence[float]],
    strategy: str,
    L: int = 1,
    skip: int = 0,
    lam: float = 1.0,
    tc_bps: float = 0.0,
    vol_floor: float = 1e-6,
) -> Dict[str, object]:
    """
    Evaluate a single strategy AND same-pool EW benchmark on a single (K x T) pool matrix.
    Returns period-by-period weights, gross returns, net returns, turnover, gross leverage,
    mean_ret, mean_ew, G, and period_active.
    """
    K = len(R_pool_2d)
    T = len(R_pool_2d[0])
    t_start = L + skip
    assert t_start < T
    tc_rate = tc_bps / 1e4

    def _run_one(strat_name: str):
        weights_seq: List[List[float]] = []
        net_rets: List[float] = []
        turnovers: List[float] = []
        levs: List[float] = []
        prev_drifted: List[float] | None = None

        for t in range(t_start, T):
            hist = [list(R_pool_2d[i][t - skip - L : t - skip]) for i in range(K)]
            w_t = slow_weights_single_period(strat_name, hist, lam=lam, vol_floor=vol_floor)
            weights_seq.append(w_t)
            levs.append(sum(abs(x) for x in w_t))

            if prev_drifted is None:
                dw_l1 = sum(abs(w_t[i] - 1.0 / K) for i in range(K))
            else:
                dw_l1 = sum(abs(w_t[i] - prev_drifted[i]) for i in range(K))

            turnovers.append(0.5 * dw_l1)
            r_t = [float(R_pool_2d[i][t]) for i in range(K)]
            gross = sum(w_t[i] * r_t[i] for i in range(K))
            net = gross - tc_rate * dw_l1
            net_rets.append(net)

            denom = 1.0 + gross
            if abs(denom) > 0.05:
                prev_drifted = [w_t[i] * (1.0 + r_t[i]) / denom for i in range(K)]
            else:
                prev_drifted = list(w_t)

        return weights_seq, net_rets, turnovers, levs

    w_s, net_s, to_s, lev_s = _run_one(strategy)
    _, net_ew, _, _ = _run_one("EW")
    act = [net_s[j] - net_ew[j] for j in range(len(net_s))]
    return {
        "weights": w_s,
        "period_ret": net_s,
        "period_ew": net_ew,
        "period_active": act,
        "mean_ret": sum(net_s) / len(net_s),
        "mean_ew": sum(net_ew) / len(net_ew),
        "G": sum(act) / len(act),
        "mean_turnover": sum(to_s) / len(to_s),
        "mean_gross_lev": sum(lev_s) / len(lev_s),
    }


def slow_exact_enumerate_all_controls(
    R_2d: Sequence[Sequence[float]],
    K: int,
    strategy: str,
    L: int = 1,
    skip: int = 0,
    lam: float = 1.0,
    tc_bps: float = 0.0,
    sel_mode: str = "sum",
    vol_floor: float = 1e-6,
) -> Dict[str, float]:
    """
    Exact finite-population enumeration over ALL C(N, K) control subsets on a fixed (N x T) panel!
    Computes exact ex-post Top-K four-cell metrics vs exact population average over all C(N, K)
    subsets of size K without any Monte Carlo sampling noise in the control pool.
    """
    N = len(R_2d)
    ep_idx = slow_select_topk(R_2d, K=K, mode=sel_mode)
    R_ep = [R_2d[i] for i in ep_idx]
    res_ep = slow_evaluate_single_pool(R_ep, strategy, L=L, skip=skip, lam=lam, tc_bps=tc_bps, vol_floor=vol_floor)

    ctrl_Gs: List[float] = []
    ctrl_As: List[float] = []
    ctrl_Bs: List[float] = []
    n_subsets = 0
    for comb in itertools.combinations(range(N), K):
        R_sub = [R_2d[i] for i in comb]
        r_c = slow_evaluate_single_pool(R_sub, strategy, L=L, skip=skip, lam=lam, tc_bps=tc_bps, vol_floor=vol_floor)
        ctrl_Gs.append(float(r_c["G"]))
        ctrl_As.append(float(r_c["mean_ret"]))
        ctrl_Bs.append(float(r_c["mean_ew"]))
        n_subsets += 1

    g_ep = float(res_ep["G"])
    g_ctrl_exact = sum(ctrl_Gs) / n_subsets
    pct_rank = sum(1 for g in ctrl_Gs if g <= g_ep) / n_subsets
    return {
        "n_subsets": n_subsets,
        "A_ep": float(res_ep["mean_ret"]),
        "B_ep": float(res_ep["mean_ew"]),
        "G_ep": g_ep,
        "C_ctrl_exact": sum(ctrl_As) / n_subsets,
        "D_ctrl_exact": sum(ctrl_Bs) / n_subsets,
        "G_ctrl_exact": g_ctrl_exact,
        "D_exact": g_ep - g_ctrl_exact,
        "ep_exact_pct_rank": pct_rank,
    }


def slow_strict_rank_reversal(
    g1_ep: Sequence[float],
    g2_ep: Sequence[float],
    g1_ctrl: Sequence[float],
    g2_ctrl: Sequence[float],
    tie_tol: float = 1e-12,
) -> Dict[str, float | bool]:
    """Independent pure-Python strict rank reversal & tie counter."""
    n = len(g1_ep)
    rev = 0
    tie = 0
    d_ep_sum = 0.0
    d_ct_sum = 0.0
    for i in range(n):
        de = float(g1_ep[i]) - float(g2_ep[i])
        dc = float(g1_ctrl[i]) - float(g2_ctrl[i])
        d_ep_sum += de
        d_ct_sum += dc
        if abs(de) <= tie_tol or abs(dc) <= tie_tol:
            tie += 1
        elif de * dc < 0.0:
            rev += 1
    m_ep = d_ep_sum / n
    m_ct = d_ct_sum / n
    pop_tie = abs(m_ep) <= tie_tol or abs(m_ct) <= tie_tol
    pop_rev = (m_ep * m_ct < 0.0) and (not pop_tie)
    return {
        "diff_ep_mean": m_ep,
        "diff_ctrl_mean": m_ct,
        "pop_strict_reversal": pop_rev,
        "pop_tie": pop_tie,
        "sample_strict_rev_rate": rev / n,
        "sample_tie_rate": tie / n,
    }
