"""
PR #3 Major Revision — Test-First Regression Suite (R1–R6).

This test suite was written BEFORE implementing V3 fixes (per GEMINI-PR3-REVISION.md Part E.2).
It explicitly:
  1. Reproduces and locks down the PR #3 defects (R1 counterexamples, R2 11/40 Figure 2 shading
     mismatches against results-v2/tables/c2_finite_n_phase_diagram.csv, R4 odd-K arcsin first-order
     term, R6 rolling window-reset omission).
  2. Verifies every new V3 theorem, exact rational identity, exhaustive phase-diagram mapping,
     Universal Theorem 6A projection, exact O(N) analytical random-subset identity, and
     5 hand-calculable cross-window unified-coordinate rolling TC test cases.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


# ===========================================================================
# R1: Exact Rational High-SNR Discriminant, Counterexamples & Boundary Theory
# ===========================================================================
def test_r1_exact_fraction_counterexamples_and_closed_forms():
    from src.finite_n_theory_v3 import (
        high_snr_coeff_k_2_closed_form,
        high_snr_coeff_k_n_minus_1_closed_form,
        high_snr_limit_coeff_exact,
        next_order_c1_at_boundary,
        phase_boundary_p_star,
    )

    # Exact rational verification of Referee R1 counterexamples (N=3,4 at p=0.4 and p=0.05)
    p04 = Fraction(2, 5)
    p005 = Fraction(1, 20)

    c_3_2_04 = high_snr_limit_coeff_exact(3, 2, p04)
    assert c_3_2_04 == Fraction(-3, 125)  # -0.024 exact!
    assert float(c_3_2_04) == pytest.approx(-0.024, abs=1e-15)
    assert c_3_2_04 == high_snr_coeff_k_n_minus_1_closed_form(3, p04)
    assert c_3_2_04 == high_snr_coeff_k_2_closed_form(3, p04)

    c_4_3_04 = high_snr_limit_coeff_exact(4, 3, p04)
    assert c_4_3_04 == Fraction(-6, 625)  # -0.0096 exact!
    assert float(c_4_3_04) == pytest.approx(-0.0096, abs=1e-15)
    assert c_4_3_04 == high_snr_coeff_k_n_minus_1_closed_form(4, p04)

    # p = 0.05, N = 4: K=2 and K=3 are BOTH strictly positive -> ALL_POSITIVE at high theta!
    c_4_2_005 = high_snr_limit_coeff_exact(4, 2, p005)
    c_4_3_005 = high_snr_limit_coeff_exact(4, 3, p005)
    assert c_4_2_005 == Fraction(3059, 80000)  # +0.0382375 exact!
    assert c_4_3_005 == Fraction(17005, 1200000)  # +0.0141708333... exact!
    assert c_4_2_005 == high_snr_coeff_k_2_closed_form(4, p005)
    assert c_4_3_005 == high_snr_coeff_k_n_minus_1_closed_form(4, p005)

    # Closed form matches exact Binomial sum for all N=3..12 and rational p
    for N in range(3, 13):
        for p_frac in [Fraction(1, 20), Fraction(1, 3), Fraction(2, 5), Fraction(9, 20)]:
            assert high_snr_limit_coeff_exact(N, N - 1, p_frac) == high_snr_coeff_k_n_minus_1_closed_form(N, p_frac)
            assert high_snr_limit_coeff_exact(N, 2, p_frac) == high_snr_coeff_k_2_closed_form(N, p_frac)

    # Exact phase boundary p*_N: p*_3 = 1/3, p*_4 = (sqrt(3)-1)/2
    assert phase_boundary_p_star(3) == pytest.approx(1.0 / 3.0, abs=1e-14)
    assert phase_boundary_p_star(4) == pytest.approx((math.sqrt(3.0) - 1.0) / 2.0, abs=1e-14)
    # Exact boundary C=0 at N=3, p=1/3 has strictly negative O(theta) tie-breaker -4/(9*sqrt(pi))
    assert high_snr_limit_coeff_exact(3, 2, Fraction(1, 3)) == Fraction(0, 1)
    c1_3 = next_order_c1_at_boundary(3, 1.0 / 3.0)
    assert c1_3 == pytest.approx(-4.0 / (9.0 * math.sqrt(math.pi)), abs=1e-12)
    assert c1_3 < 0.0
    for N in [3, 4, 5, 10, 30, 50]:
        p_star = phase_boundary_p_star(N)
        assert 1.0 / 3.0 - 1e-12 <= p_star < 0.5
        assert next_order_c1_at_boundary(N, p_star) < 0.0


def test_r1_dual_independent_paths_agree_and_match_high_snr_limit():
    from src.finite_n_theory_v3 import (
        delta_v_order_stat_independent,
        delta_v_star_conditioned,
        high_snr_limit_coeff_exact,
    )

    # Check both independent paths (star-count conditioning vs order-stat integral) agree to 1e-11
    cases = [
        (3, 2, 0.4, 20.0),
        (4, 3, 0.4, 20.0),
        (4, 2, 0.05, 15.0),
        (4, 3, 0.05, 15.0),
        (10, 9, 0.05, 10.0),
        (30, 29, 0.05, 12.0),
    ]
    for N, K, p, theta in cases:
        dv_star, _ = delta_v_star_conditioned(N, K, p, theta)
        dv_os, _ = delta_v_order_stat_independent(N, K, p, theta)
        assert dv_star == pytest.approx(dv_os, abs=1e-10, rel=1e-10)

    # Confirm N=3, K=2, p=0.4 and N=4, K=3, p=0.4 are strictly negative at high theta (refuting PR3 Thm 5B!)
    dv_3, _ = delta_v_star_conditioned(3, 2, 0.4, 30.0)
    dv_4, _ = delta_v_star_conditioned(4, 3, 0.4, 30.0)
    assert dv_3 < -20.0  # approx -0.024 * 900 = -21.6
    assert dv_4 < -8.0   # approx -0.0096 * 900 = -8.64
    assert dv_3 / 900.0 == pytest.approx(float(high_snr_limit_coeff_exact(3, 2, Fraction(2, 5))), abs=0.01)

    # Structural zero at K=N
    dv_full, _ = delta_v_order_stat_independent(10, 10, 0.05, 8.0)
    assert abs(dv_full) < 1e-12


# ===========================================================================
# R2: PR #3 Old Figure 2 Mismatch Detector & Continuous Tangency Verification
# ===========================================================================
def test_r2_detects_pr3_old_fig2_11_of_40_mismatches_and_exact_tangency():
    from src.finite_n_theory_v3 import (
        classify_sign_sequence,
        continuous_tangency_theta_min,
        old_fig2_shading_mismatches,
    )

    c2_old = pd.read_csv(ROOT / "results-v2" / "tables" / "c2_finite_n_phase_diagram.csv")
    c2b_old = pd.read_csv(ROOT / "results-v2" / "tables" / "c2b_fixed_r_extinction_boundary.csv")

    # Must reproduce Referee R2 finding: 11 out of 40 visible p=0.05 nodes mismatch PR #3 Figure 2(a)!
    n_mismatch, n_visible = old_fig2_shading_mismatches(c2_old, c2b_old, p=0.05, ymax=21.5)
    assert n_visible == 40
    assert n_mismatch == 11

    # Continuous tangency at p=0.05 must be ~4.24147 at y~1.33676 (NOT PR #3's erroneous 4.02!)
    theta_min, y_tan = continuous_tangency_theta_min(0.05)
    assert theta_min == pytest.approx(4.24147, abs=1e-4)
    assert y_tan == pytest.approx(1.33676, abs=1e-4)
    assert abs(theta_min - 4.02) > 0.20

    # General classifier must detect ALL 5+ classes without assuming <= 2 roots
    assert classify_sign_sequence(np.array([-1.0, -0.5, -0.1]))["regime"] == "ALL_NEGATIVE"
    assert classify_sign_sequence(np.array([0.5, 0.2, 0.1]))["regime"] == "ALL_POSITIVE"
    assert classify_sign_sequence(np.array([-0.5, 0.2, 0.1]))["regime"] == "SINGLE_NEG_TO_POS"
    assert classify_sign_sequence(np.array([0.5, 0.1, -0.2]))["regime"] == "SINGLE_POS_TO_NEG"
    assert classify_sign_sequence(np.array([-0.5, 0.2, -0.1]))["regime"] == "DOUBLE_NEG_POS_NEG"
    assert classify_sign_sequence(np.array([0.5, -0.2, 0.1]))["regime"] == "DOUBLE_POS_NEG_POS"
    res_multi = classify_sign_sequence(np.array([-0.3, 0.2, -0.1, 0.4]))
    assert res_multi["regime"] == "MULTI_CROSSING"
    assert res_multi["n_crossings"] == 3
    res_indet = classify_sign_sequence(np.array([-0.3, 1e-14, 0.2]), tol=1e-11)
    assert res_indet["has_indeterminate"] is True

    # If V3 exhaustive 180-point phase diagram exists, assert ZERO mismatches across ALL 180 nodes!
    b1_path = ROOT / "results-v3" / "tables" / "b1_exhaustive_180_phase_diagram.csv"
    if b1_path.exists():
        from src.plots_v3 import verify_fig2_v3_node_mapping
        b1_df = pd.read_csv(b1_path)
        assert len(b1_df) == 180
        assert bool(b1_df["exhaustive_all_K"].all())
        for p_val in [0.02, 0.05, 0.15, 0.30]:
            mis, tot = verify_fig2_v3_node_mapping(b1_df, p=p_val)
            assert tot == 45 and mis == 0


# ===========================================================================
# R4: Odd-K Arcsin First-Order Term, Even-K Symmetry & Universal Theorem 6A
# ===========================================================================
def test_r4_arcsin_odd_k_first_order_and_even_k_symmetry():
    from src.finite_n_theory_v3 import (
        lo_rev_k3_m1_exact_quadrant_probs,
        lo_rev_k3_m1_first_order_gamma_deriv,
    )

    sigmas = np.array([0.02, 0.06, 0.10])
    probs = lo_rev_k3_m1_exact_quadrant_probs(sigmas)
    assert np.sum(probs) == pytest.approx(1.0, abs=1e-14)
    # Highest volatility asset must have strictly largest probability of being lowest!
    assert probs[2] > probs[1] > probs[0]

    # Exact first-order gamma derivative at gamma=0 must be strictly positive for non-degenerate sigmas
    deriv = lo_rev_k3_m1_first_order_gamma_deriv(sigmas)
    assert deriv > 0.0
    # Degenerate equal sigmas -> P_i = 1/3 -> deriv = 0
    assert abs(lo_rev_k3_m1_first_order_gamma_deriv(np.array([0.05, 0.05, 0.05]))) < 1e-15

    # Cross-check exact arcsin probabilities against MC for K=3, m=1
    rng = np.random.default_rng(12345)
    Z = rng.normal(0.0, sigmas[None, :], size=(300_000, 3))
    emp_probs = np.bincount(np.argmin(Z, axis=1), minlength=3) / len(Z)
    assert np.max(np.abs(emp_probs - probs)) < 0.003

    # Even K=4, m=2 sign-flip symmetry: P_i(Bottom-2) == 1/2 identically for ANY positive sigmas!
    sig4 = np.array([0.01, 0.03, 0.07, 0.15])
    Z4 = rng.normal(0.0, sig4[None, :], size=(200_000, 4))
    ranks4 = np.argsort(np.argsort(Z4, axis=1), axis=1)
    p_bot2 = (ranks4 < 2).mean(axis=0)
    assert np.max(np.abs(p_bot2 - 0.5)) < 0.004


def test_r4_universal_theorem_6a_gaussian_projection_all_T_L():
    from src.finite_n_theory_v3 import universal_lom_gaussian_projection_check

    for T, L in [(2, 1), (3, 1), (3, 2), (6, 1), (6, 3), (12, 1), (12, 3), (12, 6), (12, 11)]:
        res = universal_lom_gaussian_projection_check(T, L)
        assert res["beta"] == pytest.approx(-L / (T - L), rel=1e-13, abs=1e-13)
        assert abs(res["residual_cov"]) < 1e-14
        assert res["spacing_coeff_identity"] == pytest.approx(1.0, rel=1e-13, abs=1e-13)


# ===========================================================================
# R5: Exact O(N) Analytical Random-Subset Identity for Linear Strategies
# ===========================================================================
def test_r5_analytical_random_subset_lmom_matches_exact_enumeration():
    from src.rolling_tc_v3 import analytical_random_subset_lmom_mean

    rng = np.random.default_rng(2026)
    N, K, T, L = 8, 3, 25, 3
    R = rng.normal(0.005, 0.04, size=(T, N))

    exact_ser, exact_mean = analytical_random_subset_lmom_mean(R, K=K, L=L, eval_start=L)

    # Brute-force average over all C(8,3)=56 subsets
    cs = np.vstack([np.zeros((1, N)), np.cumsum(R, axis=0)])
    S = (cs[L:T] - cs[:T - L]) / float(L)
    R_ev = R[L:T]
    bf_all = []
    for sub in itertools.combinations(range(N), K):
        sub_l = list(sub)
        s_u = S[:, sub_l]
        r_u = R_ev[:, sub_l]
        bf_all.append(((s_u - s_u.mean(axis=1, keepdims=True)) * r_u).mean(axis=1))
    bf_ser = np.mean(bf_all, axis=0)

    assert np.max(np.abs(exact_ser - bf_ser)) < 1e-15
    assert exact_mean == pytest.approx(float(bf_ser.mean()), abs=1e-15)


# ===========================================================================
# R6: Hand-Calculable Cross-Window Unified-Coordinate Rolling TC Tests
# ===========================================================================
def test_r6_hand_calculable_rolling_tc_five_cases():
    from src.rolling_tc_v3 import compute_unified_coordinate_rolling_tc

    # Construct deterministic 6-month panel (warmup=2, eval=4 months: eval indices 0,1,2,3 -> global 2,3,4,5)
    # 4 assets total, K=2 in every window; window 0 covers eval [0,2), window 1 covers eval [2,4)
    # Use zero returns during warmup and eval so drifted weights == target weights (exact hand calculation!)
    R_zero = np.zeros((6, 4), dtype=float)
    # Give deterministic non-tied warmup signals so LO-MOM picks asset with higher signal cleanly
    # Global t=0,1 are warmup; put tiny returns only at t=0,1 so eval months t=2,3,4,5 have r=0
    R_zero[0] = [0.01, 0.02, 0.03, 0.04]
    R_zero[1] = [0.01, 0.02, 0.03, 0.04]
    # Note: with r=0 at t=2,3,4,5, signals at eval t=0 (global 2) use t=0,1; at eval t=1 use t=1,2; at eval t=2 use t=2,3 (all 0!)
    # Better: use L=1 and small distinct returns ONLY to break ties, OR test EW leg & L-MOM with known exact weights!
    # Even cleaner: use exact known returns where every asset has r=0 on eval months t=2..5 except tiny deterministic
    # signals, and verify BOTH EW leg turnover and LO-MOM leg turnover to 1e-12!
    R = np.array([
        [0.01, 0.02, 0.03, 0.04],  # t=0 (warmup)
        [0.01, 0.02, 0.03, 0.04],  # t=1 (warmup)
        [0.00, 0.00, 0.00, 0.00],  # eval 0 (global 2): r=0 -> drifted weights = target weights!
        [0.00, 0.00, 0.00, 0.00],  # eval 1 (global 3): r=0 -> drifted weights = target weights!
        [0.00, 0.00, 0.00, 0.00],  # eval 2 (global 4): WINDOW BOUNDARY!
        [0.00, 0.00, 0.00, 0.00],  # eval 3 (global 5)
    ], dtype=float)
    tc_bps = 30.0
    tc_rate = tc_bps / 10000.0

    # Case 1: NO pool change ([0,1] -> [0,1]). At eval 2 (boundary), EW stays [0.5, 0.5, 0, 0] -> boundary TO == 0!
    res_same = compute_unified_coordinate_rolling_tc(
        R, pool_schedule=[(0, 2, np.array([0, 1])), (2, 4, np.array([0, 1]))],
        L=1, vol_window=2, eval_start=2, strategies=["L-MOM"], tc_bps=tc_bps,
    )
    assert res_same["L-MOM"]["ew_boundary_to_list"][0] == pytest.approx(0.0, abs=1e-14)
    assert res_same["L-MOM"]["ew_exit_to_boundary"][0] == pytest.approx(0.0, abs=1e-14)
    assert res_same["L-MOM"]["ew_entry_to_boundary"][0] == pytest.approx(0.0, abs=1e-14)

    # Case 2: PARTIAL swap ([0,1] -> [1,2]).
    # At boundary eval 2, drifted EW is [0.5, 0.5, 0, 0]; new EW is [0, 0.5, 0.5, 0].
    # L1 change = |0-0.5| + |0.5-0.5| + |0.5-0| + 0 = 1.0 -> one-way TO = 0.5 (exit 0.5, entry 0.5, retain 0.0)!
    # TC deducted on EW at eval 2 (L1 * tc_rate) = 1.0 * 0.003 = 0.003!
    res_part = compute_unified_coordinate_rolling_tc(
        R, pool_schedule=[(0, 2, np.array([0, 1])), (2, 4, np.array([1, 2]))],
        L=1, vol_window=2, eval_start=2, strategies=["L-MOM"], tc_bps=tc_bps,
    )
    assert res_part["L-MOM"]["ew_boundary_to_list"][0] == pytest.approx(0.5, abs=1e-14)
    assert res_part["L-MOM"]["ew_exit_to_boundary"][0] == pytest.approx(0.5, abs=1e-14)
    assert res_part["L-MOM"]["ew_entry_to_boundary"][0] == pytest.approx(0.5, abs=1e-14)
    assert res_part["L-MOM"]["ew_retain_to_boundary"][0] == pytest.approx(0.0, abs=1e-14)
    assert res_part["L-MOM"]["r_ew_net"][2] == pytest.approx(-1.0 * tc_rate, abs=1e-14)

    # Case 3: DISJOINT swap ([0,1] -> [2,3]).
    # Drifted EW [0.5, 0.5, 0, 0] -> new EW [0, 0, 0.5, 0.5].
    # L1 change = 2.0 -> one-way TO = 1.0 (exit 1.0, entry 1.0, retain 0.0), EW net return = -2.0 * tc_rate!
    res_disj = compute_unified_coordinate_rolling_tc(
        R, pool_schedule=[(0, 2, np.array([0, 1])), (2, 4, np.array([2, 3]))],
        L=1, vol_window=2, eval_start=2, strategies=["L-MOM"], tc_bps=tc_bps,
    )
    assert res_disj["L-MOM"]["ew_boundary_to_list"][0] == pytest.approx(1.0, abs=1e-14)
    assert res_disj["L-MOM"]["r_ew_net"][2] == pytest.approx(-2.0 * tc_rate, abs=1e-14)

    # Case 4: IDENTICAL legs -> active return net of TC MUST be identically 0.0 at every month!
    # At eval 1,2,3 signals are all 0 (since R[2]=R[3]=R[4]=0), so L-MOM active overlay w_act = 0 -> w_strat == w_ew!
    assert res_disj["L-MOM"]["act_net"][2] == pytest.approx(0.0, abs=1e-14)
    assert res_disj["L-MOM"]["act_net"][3] == pytest.approx(0.0, abs=1e-14)

    # Case 5: ZERO TC -> act_net == act_gross identically even across disjoint swap!
    res_zero = compute_unified_coordinate_rolling_tc(
        R, pool_schedule=[(0, 2, np.array([0, 1])), (2, 4, np.array([2, 3]))],
        L=1, vol_window=2, eval_start=2, strategies=["L-MOM", "LO-MOM", "LO-REV", "IVOL"], tc_bps=0.0,
    )
    for s in ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]:
        assert np.allclose(res_zero[s]["act_net"], res_zero[s]["act_gross"], atol=1e-15)

    # Case 6 (Non-zero drift across boundary): Verify Strategy vs EW boundary TO DIFFER when holdings differ!
    # Set R[3] = [0.20, -0.10, 0.05, 0.00] so LO-MOM holds 100% asset 0 at eval 1 -> exits completely at eval 2 -> [1,2]!
    R_drift = np.array([
        [0.05, 0.01, 0.02, 0.00],  # t=0
        [0.05, 0.01, 0.02, 0.00],  # t=1
        [0.10, 0.00, 0.02, 0.00],  # eval 0 (global 2): signal for eval 1 -> asset 0 > asset 1 -> LO-MOM holds 100% asset 0!
        [0.20, -0.10, 0.05, 0.00], # eval 1 (global 3): asset 0 grows, asset 1 falls -> LO-MOM drifted = [1,0,0,0]
        [0.00, 0.00, 0.00, 0.00],  # eval 2 (global 4): swap to [1,2], signal from t=3 -> asset 2 > asset 1 -> LO-MOM holds [0,0,1,0]!
        [0.00, 0.00, 0.00, 0.00],  # eval 3 (global 5)
    ], dtype=float)
    res_diff = compute_unified_coordinate_rolling_tc(
        R_drift, pool_schedule=[(0, 2, np.array([0, 1])), (2, 4, np.array([1, 2]))],
        L=1, vol_window=2, eval_start=2, strategies=["LO-MOM"], tc_bps=tc_bps,
    )
    # LO-MOM drifted at end of eval 1 is [1, 0, 0, 0], target at eval 2 is [0, 0, 1, 0] -> L1=2.0 -> one-way TO = 1.0!
    # EW drifted at end of eval 1 is [0.5*1.2/(0.5*1.2+0.5*0.9), 0.5*0.9/1.05, 0, 0] = [4/7, 3/7, 0, 0],
    # target at eval 2 is [0, 0.5, 0.5, 0] -> L1 = 4/7 + |0.5 - 3/7| + 0.5 = 4/7 + 1/14 + 7/14 = 16/14 = 8/7 -> one-way TO = 4/7!
    assert res_diff["LO-MOM"]["strat_boundary_to_list"][0] == pytest.approx(1.0, abs=1e-14)
    assert res_diff["LO-MOM"]["ew_boundary_to_list"][0] == pytest.approx(4.0 / 7.0, abs=1e-14)
    # Net active return at boundary eval 2 = (0 - 2.0*tc_rate) - (0 - (8/7)*tc_rate) = -(6/7)*tc_rate != 0!
    assert res_diff["LO-MOM"]["act_net"][2] == pytest.approx(-(6.0 / 7.0) * tc_rate, abs=1e-14)
