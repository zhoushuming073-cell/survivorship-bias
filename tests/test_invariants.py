"""Mandatory invariant, zero-look-ahead, selection-leakage, and theory-consistency tests (WP-C.3)."""

from __future__ import annotations

import numpy as np
import pytest

from src.dgp import generate_panel
from src.selection import select_expost_topk, select_control_random, select_fixed_threshold
from src.strategies import ALL_STRATEGIES, evaluate_strategies_on_pool, evaluate_masked_variable_pool
from src.metrics import summarize_four_cell, summarize_rank_reversal
from src.theory_exact import (
    theory_gaussian_linear_mom,
    theory_fixed_threshold_gaussian,
    theory_heteroskedastic_stein_threshold,
    theory_lo_mom_k2_gaussian,
)


def test_k_equals_n_exact_zero_difference():
    """必做校验 1: K = N 时事后池与对照池完全相同，所有策略 D_s 严格为 0。"""
    rng = np.random.default_rng(101)
    R, _, _ = generate_panel(rng, n_rep=200, N=12, T=10, dgp_type="gaussian_re", params={"sigma_mu": 0.02, "sigma": 0.05})
    idx_ep = select_expost_topk(R, K=12, mode="sum")
    idx_ct = select_control_random(rng, n_rep=200, N=12, K=12)
    assert np.array_equal(idx_ep, idx_ct)

    res_ep = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ep[:, :, None], axis=1), ALL_STRATEGIES, L=3, tc_bps=10.0)
    res_ct = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ct[:, :, None], axis=1), ALL_STRATEGIES, L=3, tc_bps=10.0)
    for s in ALL_STRATEGIES:
        diff = np.max(np.abs(res_ep[s]["G"] - res_ct[s]["G"]))
        assert diff < 1e-14, f"K=N failed for {s}: max diff={diff}"


def test_ew_active_return_identically_zero():
    """必做校验 2: 策略等于同池等权基准时，主动收益 G_EW 与 D_EW 严格为 0。"""
    rng = np.random.default_rng(102)
    R, _, _ = generate_panel(rng, n_rep=200, N=20, T=8, dgp_type="heteroskedastic_discrete", params={})
    idx_ep = select_expost_topk(R, K=6, mode="sum")
    idx_ct = select_control_random(rng, n_rep=200, N=20, K=6)
    res_ep = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ep[:, :, None], axis=1), ["EW"], L=2, tc_bps=25.0)
    res_ct = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ct[:, :, None], axis=1), ["EW"], L=2, tc_bps=25.0)
    assert np.max(np.abs(res_ep["EW"]["G"])) < 1e-15
    assert np.max(np.abs(res_ct["EW"]["G"])) < 1e-15
    assert np.max(np.abs(res_ep["EW"]["G"] - res_ct["EW"]["G"])) < 1e-15


def test_two_random_pools_zero_expected_diff():
    """必做校验 3: 两个独立事前随机池的配对差值期望与 0 无统计差异。"""
    rng = np.random.default_rng(103)
    R, _, _ = generate_panel(rng, n_rep=6000, N=30, T=8, dgp_type="gaussian_re", params={"sigma_mu": 0.02, "sigma": 0.05})
    idx_c1 = select_control_random(rng, n_rep=6000, N=30, K=8)
    idx_c2 = select_control_random(rng, n_rep=6000, N=30, K=8)
    res1 = evaluate_strategies_on_pool(np.take_along_axis(R, idx_c1[:, :, None], axis=1), ALL_STRATEGIES, L=3)
    res2 = evaluate_strategies_on_pool(np.take_along_axis(R, idx_c2[:, :, None], axis=1), ALL_STRATEGIES, L=3)
    for s in ALL_STRATEGIES:
        if s == "EW":
            continue
        stat = summarize_four_cell(res1[s], res2[s])
        assert abs(stat["D_tstat"]) < 3.5, f"Two random pools non-zero diff for {s}: t={stat['D_tstat']}"


def test_fixed_pool_zero_strategy_lookahead():
    """必做校验 4: 保持资产池成员固定时，剧烈篡改 t 及之后未来收益不得影响时刻 t 及之前已生成权重。"""
    rng = np.random.default_rng(104)
    R_pool = rng.normal(0.01, 0.06, size=(50, 8, 12))
    R_pool_perturbed = R_pool.copy()
    # Perturb everything from period t_cut = 6 onwards dramatically!
    t_cut = 6
    R_pool_perturbed[:, :, t_cut:] += rng.normal(5.0, 20.0, size=(50, 8, 12 - t_cut))

    L = 3
    res_orig = evaluate_strategies_on_pool(R_pool, ALL_STRATEGIES, L=L, return_weights=True)
    res_pert = evaluate_strategies_on_pool(R_pool_perturbed, ALL_STRATEGIES, L=L, return_weights=True)

    # Period index in weights array for period t is idx_t = t - L; period t_cut uses R[:, :, :t_cut] ONLY!
    n_check = t_cut - L + 1  # includes period t_cut itself!
    for s in ALL_STRATEGIES:
        w_orig = res_orig[s]["weights"][:, :n_check, :]
        w_pert = res_pert[s]["weights"][:, :n_check, :]
        assert np.array_equal(w_orig, w_pert), f"Strategy {s} leaked future returns on fixed pool!"


def test_expost_pool_selection_itself_leaks_future_info():
    """必做校验 5: 单独检验“规则无前视，但事后选池本身构成未来信息泄漏通道”。"""
    rng = np.random.default_rng(105)
    R1 = rng.normal(0.005, 0.05, size=(100, 20, 6))
    R2 = R1.copy()
    # Keep periods 0..2 identical; dramatically flip future periods 3..5
    R2[:, :, 3:] = -R1[:, :, 3:] + rng.normal(0.0, 0.25, size=(100, 20, 3))

    idx1 = select_expost_topk(R1, K=5, mode="sum")
    idx2 = select_expost_topk(R2, K=5, mode="sum")
    # Membership MUST change on almost every replication
    changed_rate = np.mean(np.any(idx1 != idx2, axis=1))
    assert changed_rate > 0.90, f"Ex-post membership failed to reflect future perturbation: {changed_rate}"

    # Consequently, period-3 weights (even though period 0..2 returns are IDENTICAL!) differ via pool composition
    res1 = evaluate_strategies_on_pool(np.take_along_axis(R1, idx1[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=2, return_weights=True)
    res2 = evaluate_strategies_on_pool(np.take_along_axis(R2, idx2[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=2, return_weights=True)
    # Period t=2 (index 0 in weights) uses ONLY periods 0..1, which are identical in R1 & R2, yet selected pool changed!
    assert np.mean(np.max(np.abs(res1["L-MOM"]["weights"][:, 0, :] - res2["L-MOM"]["weights"][:, 0, :]), axis=1) > 1e-8) > 0.90


def test_theory_vs_mc_exact_agreement():
    """必做校验 6: 核心定理 1/2A/2B/4/6A 解析/数值积分公式与蒙特卡洛在 3.5*SE 内精确吻合。"""
    rng = np.random.default_rng(106)
    n_rep = 15000

    # (a) Theorem 1 & 2A: multi-period T=6, L=2 Gaussian RE
    N, K, T, L = 20, 5, 6, 2
    sigma_mu, sigma = 0.025, 0.05
    th = theory_gaussian_linear_mom(N=N, K=K, T=T, sigma_mu=sigma_mu, sigma=sigma, lam=1.0)
    R, _, _ = generate_panel(rng, n_rep, N, T, "gaussian_re", {"sigma_mu": sigma_mu, "sigma": sigma})
    idx_ep = select_expost_topk(R, K=K, mode="sum")
    idx_ct = select_control_random(rng, n_rep, N, K)
    res_ep = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ep[:, :, None], axis=1), ["L-MOM"], L=L)
    res_ct = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ct[:, :, None], axis=1), ["L-MOM"], L=L)
    st = summarize_four_cell(res_ep["L-MOM"], res_ct["L-MOM"])
    assert abs(st["D_mean"] - th["D_mom"]) <= max(3.5 * st["D_se"], 1e-5)
    assert abs(st["G_ctrl_mean"] - th["G_ctrl"]) <= max(3.5 * st["G_ctrl_se"], 1e-5)
    assert abs(st["G_ep_mean"] - th["G_ep"]) <= max(3.5 * st["G_ep_se"], 1e-5)

    # (b) Theorem 4A & 4B: Fixed threshold with degenerate pool accounting
    th_c = theory_fixed_threshold_gaussian(N=15, T=2, c=0.08, mu0=0.0, sigma_mu=0.02, sigma=0.05, lam=1.0)
    R2, _, _ = generate_panel(rng, n_rep, 15, 2, "gaussian_re", {"mu0": 0.0, "sigma_mu": 0.02, "sigma": 0.05})
    R2_indep, _, _ = generate_panel(rng, n_rep, 15, 2, "gaussian_re", {"mu0": 0.0, "sigma_mu": 0.02, "sigma": 0.05})
    sel = select_fixed_threshold(R2, c=0.08, rng=rng, mode="sum")
    assert abs(sel["p_valid"] - th_c["p_valid"]) < 0.015
    ev_ep = evaluate_masked_variable_pool(R2, sel["ep_mask"], ["L-MOM"], L=1)
    ev_ct_same = evaluate_masked_variable_pool(R2, sel["ctrl_mask"], ["L-MOM"], L=1)
    ev_ct_indep = evaluate_masked_variable_pool(R2_indep, sel["ctrl_mask"], ["L-MOM"], L=1)
    st_same = summarize_four_cell(ev_ep["L-MOM"], ev_ct_same["L-MOM"], valid_mask=sel["valid_mask"])
    st_indep = summarize_four_cell(ev_ep["L-MOM"], ev_ct_indep["L-MOM"], valid_mask=sel["valid_mask"])
    assert abs(st_indep["D_mean"] - th_c["D_mom_cond_valid"]) <= max(3.5 * st_indep["D_se"], 2e-5)
    assert abs(st_same["D_mean"] - th_c["D_mom_cond_same_panel"]) <= max(3.5 * st_same["D_se"], 2e-5)

    # (c) Theorem 2B Stein exact algebraic identity check
    stein = theory_heteroskedastic_stein_threshold(T=4, c=0.15, mu0=0.01, sigmas=[0.02, 0.15, 0.40], probs=[0.7, 0.25, 0.05])
    assert stein["identity_gap"] < 1e-13
    assert stein["var_minus_noise_direct"] < 0.0

    # (d) Proposition 6A K=2 LO-MOM closed-form h(x)
    th_lo = theory_lo_mom_k2_gaussian(N=15, sigma_mu=0.03, sigma=0.05)
    R3, _, _ = generate_panel(rng, n_rep, 15, 2, "gaussian_re", {"sigma_mu": 0.03, "sigma": 0.05})
    idx_ep3 = select_expost_topk(R3, K=2, mode="sum")
    idx_ct3 = select_control_random(rng, n_rep, 15, 2)
    ep3 = evaluate_strategies_on_pool(np.take_along_axis(R3, idx_ep3[:, :, None], axis=1), ["LO-MOM"], L=1)
    ct3 = evaluate_strategies_on_pool(np.take_along_axis(R3, idx_ct3[:, :, None], axis=1), ["LO-MOM"], L=1)
    st3 = summarize_four_cell(ep3["LO-MOM"], ct3["LO-MOM"])
    assert abs(st3["D_mean"] - th_lo["D_lo_mom"]) <= max(3.5 * st3["D_se"], 1e-4)
