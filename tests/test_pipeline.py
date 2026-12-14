"""Pipeline unit tests: ties, rank reversal logic, transaction costs, Holm-Bonferroni, and HAC."""

from __future__ import annotations

import numpy as np
from src.metrics import summarize_rank_reversal, holm_bonferroni, newey_west_se
from src.strategies import evaluate_strategies_on_pool
from src.selection import compute_full_period_score


def test_strict_rank_reversal_and_ties_separated():
    """严格翻转要求乘积 < 0，打平单独计数，不计入严格翻转。"""
    # 4 replications:
    # rep 0: ctrl=+0.02, ep=-0.01 -> strict reversal
    # rep 1: ctrl=+0.02, ep=+0.01 -> no reversal
    # rep 2: ctrl=0.00,  ep=-0.01 -> tie! NOT strict reversal
    # rep 3: ctrl=-0.03, ep=+0.04 -> strict reversal
    ep = {"S1": {"G": np.array([-0.01, 0.01, -0.01, 0.04])}, "S2": {"G": np.zeros(4)}}
    ct = {"S1": {"G": np.array([0.02, 0.02, 0.0, -0.03])}, "S2": {"G": np.zeros(4)}}
    out = summarize_rank_reversal("S1", "S2", ep, ct)
    assert np.isclose(out["sample_strict_rev_rate"], 0.5)
    assert np.isclose(out["sample_tie_rate"], 0.25)
    assert out["is_mechanical_mirror"] is False


def test_transaction_costs_reduce_returns_and_preserve_ew_zero():
    """交易成本正确扣减组合收益，且同池 EW 自身基准主动收益仍恒为 0。"""
    rng = np.random.default_rng(202)
    R_pool = rng.normal(0.01, 0.05, size=(100, 6, 12))
    r0 = evaluate_strategies_on_pool(R_pool, ["EW", "LO-MOM", "IVOL"], L=3, tc_bps=0.0)
    r50 = evaluate_strategies_on_pool(R_pool, ["EW", "LO-MOM", "IVOL"], L=3, tc_bps=50.0)
    assert np.all(r50["LO-MOM"]["mean_ret"] < r0["LO-MOM"]["mean_ret"])
    assert np.all(r50["EW"]["mean_ret"] <= r0["EW"]["mean_ret"])
    assert np.max(np.abs(r50["EW"]["G"])) < 1e-15


def test_compound_vs_sum_selection_difference():
    """验证加总筛选与复利筛选在高波动极端路径下可给出不同排序。"""
    # Asset 0: +0.5, -0.5 -> sum = 0.0, compound = (1.5)*(0.5) - 1 = -0.25
    # Asset 1: -0.05, -0.05 -> sum = -0.10, compound = 0.9025 - 1 = -0.0975
    R = np.array([[[0.5, -0.5], [-0.05, -0.05]]])
    s_sum = compute_full_period_score(R, mode="sum")[0]
    s_cmp = compute_full_period_score(R, mode="compound")[0]
    assert s_sum[0] > s_sum[1]   # Asset 0 wins by sum
    assert s_cmp[1] > s_cmp[0]   # Asset 1 wins by compound!


def test_holm_bonferroni_and_newey_west():
    adj = holm_bonferroni([0.001, 0.04, 0.20, 0.01])
    assert np.allclose(adj, [0.004, 0.08, 0.20, 0.03])
    rng = np.random.default_rng(203)
    x = rng.normal(0.01, 0.05, size=500)
    mean, se, t = newey_west_se(x, max_lag=6)
    assert se > 0 and np.isfinite(t)
