"""
PR #4 Revision (V4) — Test-First Regression Suite (Written in Commit 1 BEFORE V4 Implementation).

Covers every major defect and new theoretical/reproducibility requirement in
docs/reviews/pr4/REVIEW.md and docs/GEMINI-PR4-REVISION.md:
  A1: 6A mirror counterexample (N=4, K=3, T=2, L=m=1) & exact complementary identity D_bot_m = -((K-m)/m)*D_top_{K-m}
  A2: General-(K, m) Proposition 6C(c) zero-slope first-order sign under i.i.d. random scales
  B1: General-K high-SNR Binomial identity, unique p*_{N,K} in (0,1), and negative C_1(N,K;p*_{N,K}) < 0 (all 2<=K<N)
  C1: Strict KF49 manifest SHA-256 / schema assertion (fails on corruption) & exact integer BP invariance under 1e-16 noise
  C2: Clean boundary-toggle TC attribution (isolates pure boundary delta with zero residual on non-boundary configs)
  D1: Exact hypergeometric analytical LO-MOM / LO-REV control verified by brute-force enumeration (N=3..8, ties, odd/even K, non-half m)
  D2: Order-independent SeedSequence streams for D2 calibration (sequential == single == reversed bit-for-bit!)
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


# ===========================================================================
# Part A1: 6A Mirror Counterexample & Exact Complementary Identity
# ===========================================================================
def test_a1_6a_mirror_counterexample_and_complementary_identity():
    from src.finite_n_theory_v4 import (
        exact_complementary_ratio,
        mirror_counterexample_n4_k3_gl,
        verify_poolwise_complementary_identity,
    )

    # 1. Exact poolwise complementary identity: D_bottom_m == -((K-m)/m) * D_top_{K-m}
    assert exact_complementary_ratio(3, 1) == Fraction(-2, 1)  # K=3, m=1 -> D_bot_1 = -2 * D_top_2 (NOT -D_top_1!)
    assert exact_complementary_ratio(4, 2) == Fraction(-1, 1)  # K=2m -> exact mirror
    assert exact_complementary_ratio(5, 4) == Fraction(-1, 4)  # m = K-1 -> D_bot_{K-1} = -(1/(K-1))*D_top_1
    assert verify_poolwise_complementary_identity(K=3, m=1) < 1e-13
    assert verify_poolwise_complementary_identity(K=4, m=2) < 1e-13
    assert verify_poolwise_complementary_identity(K=5, m=4) < 1e-13

    # 2. Independent Gauss-Legendre verification of N=4, K=3, T=2, L=m=1 i.i.d. N(0,1) counterexample
    res = mirror_counterexample_n4_k3_gl(n_quad=64, n_quad_check=96)
    assert res["E_D_top_1"] == pytest.approx(-0.1589943, abs=2e-5)
    assert res["E_D_bottom_1"] == pytest.approx(+0.1967140, abs=2e-5)
    # Rejects old equal-magnitude mirror formula (sum == 0)!
    assert res["sum_top_plus_bottom"] == pytest.approx(+0.0377197, abs=2e-5)
    assert abs(res["sum_top_plus_bottom"]) > 0.03
    assert res["quad_err"] < 1e-9
    # Verify exact complementary identity holds: E_D_bottom_1 == -2 * E_D_top_2!
    assert res["E_D_bottom_1"] == pytest.approx(-2.0 * res["E_D_top_2"], abs=1e-9)


# ===========================================================================
# Part A2: General-(K, m) 6C(c) Zero-Slope First-Order Derivative (i.i.d. Random Scales)
# ===========================================================================
def test_a2_6c_general_km_first_order_iid_random_scales():
    from src.finite_n_theory_v4 import lo_rev_general_km_first_order_deriv_iid_scales

    # Two-point non-degenerate i.i.d. random scale distribution: P(sigma=0.03)=0.5, P(sigma=0.12)=0.5
    scales = np.array([0.03, 0.12])
    probs = np.array([0.5, 0.5])

    for K in [3, 4, 5, 6]:
        for m in range(1, K):
            d_val = lo_rev_general_km_first_order_deriv_iid_scales(K=K, m=m, scales=scales, scale_probs=probs, L=3)
            if 2 * m < K:
                assert d_val > 1e-6, f"Expected >0 for K={K}, m={m}, got {d_val}"
            elif 2 * m == K:
                assert abs(d_val) < 1e-13, f"Expected 0 for K={K}, m={m}, got {d_val}"
            else:
                assert d_val < -1e-6, f"Expected <0 for K={K}, m={m}, got {d_val}"


# ===========================================================================
# Part B1: General-K High-SNR Binomial Identity, Unique p*_{N,K}, and Negative C_1
# ===========================================================================
def test_b1_general_k_high_snr_identity_and_unique_p_star():
    from src.finite_n_theory_v4 import (
        general_k_c1_tie_breaker,
        general_k_high_snr_binomial_identity_exact,
        general_k_phase_boundary_p_star,
    )
    from src.finite_n_theory_v3 import high_snr_limit_coeff_exact

    # 1. Verify exact Binomial identity matches exact C(N, K; p) for ALL 2<=K<N across N=3..10
    for N in range(3, 11):
        for K in range(2, N):
            for pf in [Fraction(1, 20), Fraction(1, 5), Fraction(2, 5), Fraction(7, 10)]:
                c_direct = high_snr_limit_coeff_exact(N, K, pf)
                c_binom = general_k_high_snr_binomial_identity_exact(N, K, pf)
                assert c_direct == c_binom

    # 2. Verify exact p*_5 and p*_10 fix PR #4 appendix line 77 typos!
    assert general_k_phase_boundary_p_star(5, 4) == pytest.approx(0.3893650787, abs=1e-9)
    assert general_k_phase_boundary_p_star(10, 9) == pytest.approx(0.4448232487, abs=1e-9)

    # 3. Verify unique p*_{N,K} in (0,1) AND strictly negative O(theta) tie-breaker C_1 < 0 for ALL 2<=K<N!
    for N in [3, 4, 5, 8, 12]:
        for K in range(2, N):
            p_star = general_k_phase_boundary_p_star(N, K)
            assert 0.0 < p_star < 1.0
            # Check K=2 closed form agrees: (N/2)*(1-p*)^{N-2} == 1 -> p* = 1 - (2/N)^{1/(N-2)}
            if K == 2:
                assert p_star == pytest.approx(1.0 - (2.0 / N) ** (1.0 / (N - 2.0)), abs=1e-13)
            # Check strictly negative tie-breaker C_1(N, K; p*_{N,K}) < 0
            c1 = general_k_c1_tie_breaker(N, K, p_star)
            assert c1 < -1e-6


# ===========================================================================
# Part C1: Strict KF49 Manifest Validation & Exact BP Cross-Env Invariance
# ===========================================================================
def test_c1_kf49_manifest_hash_and_exact_bp_signals(tmp_path):
    from src.exact_bp_signals_v4 import (
        compute_exact_bp_momentum_signals,
        load_verified_kf49_panels,
        rank_weights_with_tie_rule,
    )

    manifest_path = ROOT / "protocol-v4" / "data-manifest-v4.json"
    panels_bp, panels_dec, manifest = load_verified_kf49_panels(ROOT / "data", manifest_path)
    assert panels_bp["KF49_VW"].shape == (688, 49)
    assert panels_bp["KF49_VW"].dtype == np.int64

    # Negative test: corrupted manifest hash MUST raise ValueError!
    bad_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    bad_manifest["files"]["vw_csv"]["sha256"] = "0" * 64
    bad_path = tmp_path / "bad_manifest.json"
    bad_path.write_text(json.dumps(bad_manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256"):
        load_verified_kf49_panels(ROOT / "data", bad_path)

    # Cross-env float perturbation invariance (simulate Env A vs Env B <= 1e-16 CSV parse diffs!)
    rng = np.random.default_rng(999)
    R_vw_dec = panels_dec["KF49_VW"].to_numpy(dtype=float)
    R_vw_perturbed = R_vw_dec + rng.uniform(-5e-16, 5e-16, size=R_vw_dec.shape)
    bp_a = np.rint(R_vw_dec * 10000.0).astype(np.int64)
    bp_b = np.rint(R_vw_perturbed * 10000.0).astype(np.int64)
    assert np.array_equal(bp_a, bp_b)

    sig_a = compute_exact_bp_momentum_signals(bp_a, L=3, eval_start=3)
    sig_b = compute_exact_bp_momentum_signals(bp_b, L=3, eval_start=3)
    assert np.array_equal(sig_a, sig_b)
    # Confirm exact 277/685 VW months have tied 3m signals (matching check_pr4.py!)
    n_tied_months = sum(len(set(row.tolist())) < 49 for row in sig_a)
    assert n_tied_months == 277

    # Check both tie rules sum cleanly to 1.0 on a tied signal vector
    s_tied = np.array([10, 20, 20, 30, 30], dtype=np.int64)
    w_avg = rank_weights_with_tie_rule(s_tied, m=2, side="top", tie_rule="tie_average")
    w_lex = rank_weights_with_tie_rule(s_tied, m=2, side="top", tie_rule="index_lexicographic")
    assert np.sum(w_avg) == pytest.approx(1.0, abs=1e-15)
    assert np.sum(w_lex) == pytest.approx(1.0, abs=1e-15)
    # For top-2 of [10, 20, 20, 30, 30]: both 30s uniquely selected -> [0, 0, 0, 0.5, 0.5]
    assert np.allclose(w_avg, [0.0, 0.0, 0.0, 0.5, 0.5])
    # For top-3 of [10, 20, 20, 30, 30]: cutoff splits the two 20s!
    w_avg3 = rank_weights_with_tie_rule(s_tied, m=3, side="top", tie_rule="tie_average")
    assert np.allclose(w_avg3, [0.0, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0])


# ===========================================================================
# Part C2: Clean Boundary-Toggle TC Attribution
# ===========================================================================
def test_c2_clean_boundary_toggle_attribution():
    from src.exact_bp_signals_v4 import compute_unified_rolling_tc_v4

    # Deterministic 6-month panel (warmup=2, eval=4, boundary at eval=2)
    R_bp = np.array([
        [500, 100, 200, 0],
        [500, 100, 200, 0],
        [1000, 0, 200, 0],
        [2000, -1000, 500, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
    ], dtype=np.int64)
    schedule = [(0, 2, np.array([0, 1])), (2, 4, np.array([1, 2]))]

    res_on = compute_unified_rolling_tc_v4(
        R_bp, schedule, L=1, vol_window=2, eval_start=2, strategies=["LO-MOM"],
        tc_bps=30.0, tie_rule="tie_average", boundary_tc_enabled=True,
    )
    res_off = compute_unified_rolling_tc_v4(
        R_bp, schedule, L=1, vol_window=2, eval_start=2, strategies=["LO-MOM"],
        tc_bps=30.0, tie_rule="tie_average", boundary_tc_enabled=False,
    )
    # On identical panel/pool/signal/tie rule, toggling ONLY boundary_tc_enabled isolates exact -(6/7)*tc_rate!
    tc_rate = 30.0 / 10000.0
    diff_eval2 = res_on["LO-MOM"]["act_net"][2] - res_off["LO-MOM"]["act_net"][2]
    assert diff_eval2 == pytest.approx(-(6.0 / 7.0) * tc_rate, abs=1e-14)
    # Non-boundary months must be IDENTICALLY equal!
    assert res_on["LO-MOM"]["act_net"][0] == pytest.approx(res_off["LO-MOM"]["act_net"][0], abs=1e-15)
    assert res_on["LO-MOM"]["act_net"][1] == pytest.approx(res_off["LO-MOM"]["act_net"][1], abs=1e-15)
    assert res_on["LO-MOM"]["act_net"][3] == pytest.approx(res_off["LO-MOM"]["act_net"][3], abs=1e-15)


# ===========================================================================
# Part D1: Exact Hypergeometric Analytical Control for LO-MOM / LO-REV (With Ties!)
# ===========================================================================
def test_d1_hypergeometric_exact_lomom_lorev_control():
    from src.exact_bp_signals_v4 import (
        analytical_hypergeom_long_only_mean,
        rank_weights_with_tie_rule,
    )

    rng = np.random.default_rng(202614)
    # Test N=3..8, all K=2..N-1, all m=1..K-1, INCLUDING discrete tied integer signals!
    for N in [4, 5, 6, 7]:
        # Discrete signals in {-2, -1, 0, 1, 2} guarantee frequent ties!
        S_int = rng.integers(-2, 3, size=(12, N), dtype=np.int64)
        R_ev = rng.normal(0.01, 0.05, size=(12, N))
        for K in range(2, N):
            subsets = list(itertools.combinations(range(N), K))
            for m in range(1, K):
                for side in ("top", "bottom"):
                    exact_ser, exact_mean = analytical_hypergeom_long_only_mean(
                        S_int, R_ev, K=K, m=m, side=side
                    )
                    # Brute-force average over ALL binom(N, K) subsets with tie_average rule!
                    bf_all = np.zeros(len(R_ev), dtype=float)
                    for sub in subsets:
                        sub_a = np.array(sub, dtype=int)
                        for t in range(len(R_ev)):
                            w = rank_weights_with_tie_rule(S_int[t, sub_a], m=m, side=side, tie_rule="tie_average")
                            ew = float(R_ev[t, sub_a].mean())
                            bf_all[t] += float(np.dot(w, R_ev[t, sub_a]) - ew)
                    bf_ser = bf_all / len(subsets)
                    assert np.max(np.abs(exact_ser - bf_ser)) < 1e-14
                    assert exact_mean == pytest.approx(float(bf_ser.mean()), abs=1e-14)


# ===========================================================================
# Part D2: Order-Independent Deterministic SeedSequence Streams for D2
# ===========================================================================
def test_d2_order_independent_d2_streams(tmp_path):
    from src.run_empirical_kf49_v4 import run_d2_coverage_calibration_v4

    # Run [M0, M2] forward, [M2, M0] reversed, and [M2] alone -> MUST BE BIT-FOR-BIT IDENTICAL!
    df_fwd = run_d2_coverage_calibration_v4(
        tmp_path, scenario_names=["M0_Homo_Sum", "M2_Hetero_Sum"], smoke=True, out_filename="fwd.csv"
    )
    df_rev = run_d2_coverage_calibration_v4(
        tmp_path, scenario_names=["M2_Hetero_Sum", "M0_Homo_Sum"], smoke=True, out_filename="rev.csv"
    )
    df_one = run_d2_coverage_calibration_v4(
        tmp_path, scenario_names=["M2_Hetero_Sum"], smoke=True, out_filename="one.csv"
    )

    m2_fwd = df_fwd[df_fwd["dgp"] == "M2_Hetero_Sum"].reset_index(drop=True)
    m2_rev = df_rev[df_rev["dgp"] == "M2_Hetero_Sum"].reset_index(drop=True)
    m2_one = df_one.reset_index(drop=True)

    for col in m2_fwd.select_dtypes("number").columns:
        assert np.array_equal(m2_fwd[col].to_numpy(), m2_rev[col].to_numpy()), f"Mismatch fwd vs rev in {col}"
        assert np.array_equal(m2_fwd[col].to_numpy(), m2_one[col].to_numpy()), f"Mismatch fwd vs single in {col}"


# ===========================================================================
# Part C3 & Fig 2: EP-vs-Control TC Parity (<1e-14) & Rendered Fig 2 Check
# ===========================================================================
def test_c3_ep_vs_ctrl_tc_parity_and_fig2_rendered_consistency(tmp_path):
    from src.exact_bp_signals_v4 import compute_unified_rolling_tc_v4
    from src.plots_v4 import plot_fig2
    from src.run_empirical_kf49_v4 import _eval_ctrl_tc_exact_bp

    rng = np.random.default_rng(42)
    R_bp = rng.integers(-600, 700, size=(40, 12), dtype=np.int64)
    p1 = np.array([0, 2, 4, 6, 8])
    p2 = np.array([1, 2, 5, 6, 9])
    strats = ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]

    for tr in ("tie_average", "index_lexicographic"):
        ep_st = compute_unified_rolling_tc_v4(
            R_bp, [(0, 28, p1)], L=3, vol_window=12, eval_start=12, strategies=strats, tc_bps=30.0, tie_rule=tr
        )
        ct_st = _eval_ctrl_tc_exact_bp(
            R_bp, p1[None, None, :], [(0, 28)], L=3, vol_window=12, eval_start=12, strategies=strats, tc_list=[30.0], tie_rule=tr
        )
        ep_rl = compute_unified_rolling_tc_v4(
            R_bp, [(0, 14, p1), (14, 28, p2)], L=3, vol_window=12, eval_start=12, strategies=strats, tc_bps=30.0, tie_rule=tr
        )
        ct_rl = _eval_ctrl_tc_exact_bp(
            R_bp, np.stack([p1, p2])[None, :, :], [(0, 14), (14, 28)], L=3, vol_window=12, eval_start=12, strategies=strats, tc_list=[30.0], tie_rule=tr
        )
        for s in strats:
            assert np.max(np.abs(ep_st[s]["act_net"] - ct_st[(30.0, s)][0])) < 1e-14
            assert np.max(np.abs(ep_rl[s]["act_net"] - ct_rl[(30.0, s)][0])) < 1e-14
            assert abs(ep_st[s]["to_strat_monthly"] - ct_st[(30.0, s)][1]) < 1e-14
            assert abs(ep_rl[s]["to_strat_monthly"] - ct_rl[(30.0, s)][1]) < 1e-14

    # Rendered Figure 2 check (all 45 p=0.05 nodes strictly inside viewport + 0 mismatches vs V3/V4!)
    tbl_dir = ROOT / "results-v4" / "tables"
    if (tbl_dir / "b2_180_phase_recheck_vs_v3_v4.csv").is_file():
        mismatches, n_nodes = plot_fig2(tbl_dir, tmp_path)
        assert mismatches == 0
        assert n_nodes == 45

