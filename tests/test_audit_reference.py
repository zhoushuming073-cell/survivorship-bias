"""
Work Package A.2: Differential, Micro-Example, Exact C(N,K) Enumeration, and Edge-Case Audit Tests.

Verifies the vectorized production code (src/strategies.py, src/selection.py, src/metrics.py)
against the completely independent pure-Python reference (src/reference_slow.py) and exact
hand-calculable analytical examples.
"""

from __future__ import annotations

import itertools
import math
import numpy as np
import pytest

from src.selection import select_expost_topk, select_control_random, compute_full_period_score
from src.strategies import ALL_STRATEGIES, compute_rolling_signals, evaluate_strategies_on_pool
from src.metrics import summarize_rank_reversal
from src.reference_slow import (
    slow_select_topk,
    slow_evaluate_single_pool,
    slow_exact_enumerate_all_controls,
    slow_strict_rank_reversal,
)


def test_hand_calculable_micro_example_exact():
    """
    Hand-calculable 3-asset, 3-period micro example (K=3, T=3, L=2, skip=0, tc_bps=100 -> tc_rate=0.01).
    Asset 0: [0.10, 0.10, 0.20] -> hist mean=0.10, sample std=0.0 (hits vol_floor=1e-6!)
    Asset 1: [-0.10, 0.10, 0.00] -> hist mean=0.00, sample std=sqrt(0.02)
    Asset 2: [-0.20, -0.10, -0.10] -> hist mean=-0.15, sample std=sqrt(0.005)
    Only t=2 is evaluated (n_eval=1).
    """
    R = np.array([[[0.10, 0.10, 0.20], [-0.10, 0.10, 0.00], [-0.20, -0.10, -0.10]]], dtype=float)
    r2 = np.array([0.20, 0.00, -0.10])
    ew_gross = r2.mean()  # (0.20 + 0.00 - 0.10)/3 = 1/30
    assert math.isclose(ew_gross, 1.0 / 30.0, abs_tol=1e-15)

    # 1) LO-MOM: K=3 -> m = floor(0.5*3) = 1 -> picks Asset 0 (w = [1, 0, 0])
    # Initial dw_l1 from EW [1/3,1/3,1/3] = |1-1/3| + |0-1/3| + |0-1/3| = 4/3
    # Net ret = 0.20 - 0.01 * (4/3) = 0.20 - 0.0133333333...
    # EW net ret = 1/30 - 0.01 * 0 = 1/30
    res = evaluate_strategies_on_pool(R, ALL_STRATEGIES, L=2, tc_bps=100.0, return_weights=True)
    expected_lo_mom_net = 0.20 - 0.01 * (4.0 / 3.0)
    assert np.allclose(res["LO-MOM"]["weights"][0, 0], [1.0, 0.0, 0.0], atol=1e-15)
    assert math.isclose(float(res["LO-MOM"]["mean_ret"][0]), expected_lo_mom_net, abs_tol=1e-14)
    assert math.isclose(float(res["LO-MOM"]["G"][0]), expected_lo_mom_net - 1.0 / 30.0, abs_tol=1e-14)
    assert math.isclose(float(res["LO-MOM"]["mean_turnover"][0]), 2.0 / 3.0, abs_tol=1e-14)

    # 2) POS-MOM: only Asset 0 has sig > 0 (0.10 > 0; Asset 1 has sig=0.0 NOT > 0!) -> w = [1, 0, 0]
    assert np.allclose(res["POS-MOM"]["weights"][0, 0], [1.0, 0.0, 0.0], atol=1e-15)

    # 3) LO-REV: K=3 -> m=1 -> picks Asset 2 (w = [0, 0, 1]), NOT mirrored with LO-MOM since Asset 1 is excluded!
    assert np.allclose(res["LO-REV"]["weights"][0, 0], [0.0, 0.0, 1.0], atol=1e-15)
    assert not math.isclose(float(res["LO-MOM"]["G"][0]) + float(res["LO-REV"]["G"][0]), 0.0, abs_tol=1e-4)

    # 4) IVOL: Asset 0 hits vol_floor=1e-6 -> inv_vol_0 = 1e6 >> others -> weight ~ 1 on Asset 0
    inv0 = 1.0 / 1e-6
    inv1 = 1.0 / math.sqrt(0.02)
    inv2 = 1.0 / math.sqrt(0.005)
    w_iv_hand = np.array([inv0, inv1, inv2]) / (inv0 + inv1 + inv2)
    assert np.allclose(res["IVOL"]["weights"][0, 0], w_iv_hand, atol=1e-12)

    # 5) Check against slow reference on all strategies
    R_2d = R[0].tolist()
    for s in ALL_STRATEGIES:
        ref = slow_evaluate_single_pool(R_2d, s, L=2, tc_bps=100.0)
        assert math.isclose(float(res[s]["G"][0]), float(ref["G"]), abs_tol=1e-13), f"Mismatch {s}"
        assert math.isclose(float(res[s]["mean_turnover"][0]), float(ref["mean_turnover"]), abs_tol=1e-13)
        assert np.allclose(res[s]["weights"][0], np.array(ref["weights"]), atol=1e-14)


def test_exact_tie_and_all_negative_and_extreme_crash_edges():
    """Verify exact ties in signals, POS-MOM all-negative fallback, and |1+port_gross|<=0.05 drift guard."""
    # Exact tie in period 0 returns across all 4 assets (all -0.05), followed by extreme crash -0.98 at t=1
    R = np.array([[
        [-0.05, -0.98, 0.10],
        [-0.05, -0.98, -0.10],
        [-0.05, -0.98, 0.05],
        [-0.05, -0.98, 0.00],
    ]], dtype=float)
    res = evaluate_strategies_on_pool(R, ["EW", "L-MOM", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"], L=1, tc_bps=25.0, return_weights=True)
    # POS-MOM all negative at t=1 -> must fall back to EW [0.25, 0.25, 0.25, 0.25]
    assert np.allclose(res["POS-MOM"]["weights"][0, 0], [0.25, 0.25, 0.25, 0.25], atol=1e-15)
    # Compare every strategy (including drift guard at t=1 where 1 + gross = 0.02 <= 0.05!) with slow reference
    R_2d = R[0].tolist()
    for s in ["EW", "L-MOM", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"]:
        ref = slow_evaluate_single_pool(R_2d, s, L=1, tc_bps=25.0)
        assert np.allclose(res[s]["weights"][0], np.array(ref["weights"]), atol=1e-14), f"Tie/crash weights {s}"
        assert math.isclose(float(res[s]["G"][0]), float(ref["G"]), abs_tol=1e-13), f"Tie/crash G {s}"
        assert math.isclose(float(res[s]["mean_turnover"][0]), float(ref["mean_turnover"]), abs_tol=1e-13), f"Tie/crash TO {s}"


@pytest.mark.parametrize("K,L,skip,tc_bps", [(4, 1, 0, 0.0), (5, 2, 0, 15.0), (7, 3, 1, 50.0), (8, 3, 0, 0.0)])
def test_differential_fast_vs_slow_random_panels(K: int, L: int, skip: int, tc_bps: float):
    """Compare vectorized fast paths (with/without turnover & precomputed signals) vs independent slow reference."""
    rng = np.random.default_rng(2026 + K * 100 + L * 10 + skip)
    n_rep, T = 12, 11
    R = rng.normal(0.005, 0.08, size=(n_rep, K, T))
    strats = [s for s in ALL_STRATEGIES if not (s == "IVOL" and L < 2)]

    fast_full = evaluate_strategies_on_pool(R, strats, L=L, skip=skip, tc_bps=tc_bps, return_weights=True, compute_turnover=True)
    if tc_bps == 0.0:
        sig, vol = compute_rolling_signals(R, L=L, skip=skip, need_vol=(L >= 2))
        fast_no_to = evaluate_strategies_on_pool(
            R, strats, L=L, skip=skip, tc_bps=0.0, compute_turnover=False, precomputed_sig=sig, precomputed_vol=vol
        )

    for b in range(n_rep):
        R_2d = R[b].tolist()
        for s in strats:
            ref = slow_evaluate_single_pool(R_2d, s, L=L, skip=skip, tc_bps=tc_bps)
            assert math.isclose(float(fast_full[s]["G"][b]), float(ref["G"]), abs_tol=1e-12), f"G diff {s} rep={b}"
            assert math.isclose(float(fast_full[s]["mean_ret"][b]), float(ref["mean_ret"]), abs_tol=1e-12)
            assert math.isclose(float(fast_full[s]["mean_ew"][b]), float(ref["mean_ew"]), abs_tol=1e-12)
            assert math.isclose(float(fast_full[s]["mean_turnover"][b]), float(ref["mean_turnover"]), abs_tol=1e-12)
            assert math.isclose(float(fast_full[s]["mean_gross_lev"][b]), float(ref["mean_gross_lev"]), abs_tol=1e-12)
            assert np.allclose(fast_full[s]["weights"][b], np.array(ref["weights"]), atol=1e-12)
            # Portfolio constraints
            w_arr = fast_full[s]["weights"][b]
            assert np.allclose(w_arr.sum(axis=1), 1.0, atol=1e-13)
            if s in ("EW", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"):
                assert np.all(w_arr >= -1e-15), f"Negative weight in long-only {s}"
            if tc_bps == 0.0:
                assert math.isclose(float(fast_no_to[s]["G"][b]), float(ref["G"]), abs_tol=1e-12)

        # Check exact mirror properties on zero cost
        if tc_bps == 0.0:
            assert math.isclose(float(fast_full["L-MOM"]["G"][b] + fast_full["L-REV"]["G"][b]), 0.0, abs_tol=1e-13)
            if K % 2 == 0:
                assert math.isclose(float(fast_full["LO-MOM"]["G"][b] + fast_full["LO-REV"]["G"][b]), 0.0, abs_tol=1e-13)


@pytest.mark.parametrize("N,K,sel_mode", [(6, 2, "sum"), (6, 3, "compound"), (7, 3, "sum")])
def test_exact_all_subsets_enumeration_vs_fast_and_random_sampling(N: int, K: int, sel_mode: str):
    """
    For small N, enumerate ALL C(N, K) control subsets via independent slow reference and verify:
      1) Fast Top-K selection & evaluation match slow reference exactly;
      2) Fast evaluation over all C(N, K) subsets matches slow enumeration to < 1e-13;
      3) Random uniform control sampling converges to the exact C(N, K) population mean within 3.5 SE.
    """
    rng = np.random.default_rng(700 + N * 10 + K)
    T, L = 8, 2
    R_single = rng.normal(0.01, 0.06, size=(1, N, T))
    R_2d = R_single[0].tolist()

    # Verify selection agrees
    idx_fast = select_expost_topk(R_single, K=K, mode=sel_mode)[0].tolist()
    idx_slow = slow_select_topk(R_2d, K=K, mode=sel_mode)
    assert idx_fast == idx_slow

    combs = np.array(list(itertools.combinations(range(N), K)), dtype=int)
    R_all_combs = R_single[0][combs, :]  # (C(N,K), K, T)
    R_ep = R_single[0][idx_fast, :][None, :, :]

    strats = ["L-MOM", "LO-MOM", "LO-REV", "POS-MOM", "IVOL"]
    fast_ep = evaluate_strategies_on_pool(R_ep, strats, L=L, tc_bps=10.0)
    fast_all = evaluate_strategies_on_pool(R_all_combs, strats, L=L, tc_bps=10.0)

    # Also draw 3,000 random K-of-N pools to check MC convergence to exact C(N,K) mean
    n_draws = 3000
    idx_rand = select_control_random(rng, n_draws, N, K)
    fast_rand = evaluate_strategies_on_pool(R_single[0][idx_rand, :], strats, L=L, tc_bps=10.0)

    for s in strats:
        enum_ref = slow_exact_enumerate_all_controls(R_2d, K=K, strategy=s, L=L, tc_bps=10.0, sel_mode=sel_mode)
        assert enum_ref["n_subsets"] == math.comb(N, K)
        assert math.isclose(float(fast_ep[s]["G"][0]), enum_ref["G_ep"], abs_tol=1e-13)
        assert math.isclose(float(fast_all[s]["G"].mean()), enum_ref["G_ctrl_exact"], abs_tol=1e-13)
        assert math.isclose(float(fast_ep[s]["G"][0] - fast_all[s]["G"].mean()), enum_ref["D_exact"], abs_tol=1e-13)

        mc_mean = float(fast_rand[s]["G"].mean())
        mc_se = float(fast_rand[s]["G"].std(ddof=1) / math.sqrt(n_draws))
        assert abs(mc_mean - enum_ref["G_ctrl_exact"]) <= max(3.5 * mc_se, 1e-6), (
            f"Random sampling diverged from exact C({N},{K}) enum for {s}: {mc_mean} vs {enum_ref['G_ctrl_exact']}"
        )


def test_differential_rank_reversal_fast_vs_slow():
    """Verify strict rank reversal & tie counting agree identically with independent slow reference."""
    rng = np.random.default_rng(909)
    n = 500
    g1_ep = rng.normal(0.0, 0.01, size=n)
    g2_ep = rng.normal(0.0, 0.01, size=n)
    g1_ct = rng.normal(0.0, 0.01, size=n)
    g2_ct = rng.normal(0.0, 0.01, size=n)
    # Inject exact ties
    g1_ep[:15] = g2_ep[:15]
    g1_ct[15:30] = g2_ct[15:30]

    fast = summarize_rank_reversal(
        "S1", "S2",
        {"S1": {"G": g1_ep}, "S2": {"G": g2_ep}},
        {"S1": {"G": g1_ct}, "S2": {"G": g2_ct}},
    )
    slow = slow_strict_rank_reversal(g1_ep.tolist(), g2_ep.tolist(), g1_ct.tolist(), g2_ct.tolist())
    assert fast["pop_strict_reversal"] == slow["pop_strict_reversal"]
    assert fast["pop_tie"] == slow["pop_tie"]
    assert math.isclose(float(fast["sample_strict_rev_rate"]), float(slow["sample_strict_rev_rate"]), abs_tol=1e-15)
    assert math.isclose(float(fast["sample_tie_rate"]), float(slow["sample_tie_rate"]), abs_tol=1e-15)
