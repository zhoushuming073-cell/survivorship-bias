"""
V4 Part A & Part B Exhaustive Verification Runner (Committed in Commit 2).

Produces:
  - results-v4/tables/a1_mirror_counterexample_v4.csv       (Independent GL64/96 + Fixed B=2,000,000 MC)
  - results-v4/tables/a2_universal_6a_extended_v4.csv       (Asymmetric Exp/Gamma, zero drift, L=T-1, T=2..12)
  - results-v4/tables/a3_prop_6c_general_km_v4.csv          (Exact general-(K,m) i.i.d. random-scale 1st-order deriv + MC)
  - results-v4/tables/b1_general_k_phase_boundaries_v4.csv  (Exact p*_{N,K} & C_1 < 0 across general K, large-theta check)
  - results-v4/tables/b2_180_phase_recheck_vs_v3_v4.csv     (Full 180-point / 31,320-point comparison against V3)
"""

from __future__ import annotations

import argparse
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

from src.finite_n_theory_v3 import (
    delta_v_order_stat_all_k,
    delta_v_order_stat_independent,
    classify_sign_sequence,
)
from src.finite_n_theory_v4 import (
    general_k_c1_tie_breaker,
    general_k_high_snr_binomial_identity_exact,
    general_k_phase_boundary_p_star,
    lo_rev_general_km_first_order_deriv_iid_scales,
    mirror_counterexample_n4_k3_gl,
)


def run_a1_mirror_counterexample(out_dir: Path, seed: int = 20261401, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    gl = mirror_counterexample_n4_k3_gl(n_quad=48 if smoke else 64, n_quad_check=64 if smoke else 96)

    # Independent fixed-B paired Monte Carlo (NO quadrature at all!)
    B = 200_000 if smoke else 2_000_000
    rng = np.random.default_rng(seed)
    chunk = 100_000
    s_top1, s_bot1, s_top2, s_sum = [], [], [], []
    done = 0
    while done < B:
        cb = min(chunk, B - done)
        X = rng.normal(0.0, 1.0, size=(cb, 4))
        Y = rng.normal(0.0, 1.0, size=(cb, 4))
        S = X + Y
        # Select top 3 by S = X + Y
        idx_ep = np.argpartition(S, 1, axis=1)[:, 1:]  # (cb, 3)
        b_i = np.arange(cb)[:, None]
        X_ep, Y_ep = X[b_i, idx_ep], Y[b_i, idx_ep]
        # Rank within K=3 pool by X
        ord_ep = np.argsort(X_ep, axis=1)
        Y_ord = np.take_along_axis(Y_ep, ord_ep, axis=1)
        ew_ep = Y_ep.mean(axis=1)
        g_top1 = Y_ord[:, 2] - ew_ep
        g_bot1 = Y_ord[:, 0] - ew_ep
        g_top2 = Y_ord[:, 1:].mean(axis=1) - ew_ep
        # Note: exact control expectation is identically 0 by i.i.d. symmetry;
        # also subtract paired random-3 pool (first 3 assets) for zero-mean paired variance control!
        X_c, Y_c = X[:, :3], Y[:, :3]
        ord_c = np.argsort(X_c, axis=1)
        Yc_ord = np.take_along_axis(Y_c, ord_c, axis=1)
        ew_c = Y_c.mean(axis=1)
        d_top1 = g_top1 - (Yc_ord[:, 2] - ew_c)
        d_bot1 = g_bot1 - (Yc_ord[:, 0] - ew_c)
        d_top2 = g_top2 - (Yc_ord[:, 1:].mean(axis=1) - ew_c)
        s_top1.append(d_top1)
        s_bot1.append(d_bot1)
        s_top2.append(d_top2)
        s_sum.append(d_top1 + d_bot1)
        done += cb

    a_t1, a_b1, a_t2, a_sm = map(np.concatenate, (s_top1, s_bot1, s_top2, s_sum))
    rows = []
    for name, gl_v, arr in [
        ("E[D_top_1]", gl["E_D_top_1"], a_t1),
        ("E[D_bottom_1]", gl["E_D_bottom_1"], a_b1),
        ("E[D_top_2]", gl["E_D_top_2"], a_t2),
        ("E[D_top_1 + D_bottom_1] (mirror_residual)", gl["sum_top_plus_bottom"], a_sm),
        ("E[D_bottom_1 + 2*D_top_2] (exact_comp_check)", gl["E_D_bottom_1"] + 2.0 * gl["E_D_top_2"], a_b1 + 2.0 * a_t2),
    ]:
        m_mc = float(arr.mean())
        se_mc = float(arr.std(ddof=1) / math.sqrt(B))
        rows.append({
            "quantity": name,
            "N": 4, "K": 3, "T": 2, "L": 1, "m": 1,
            "gl_exact": gl_v, "gl_quad_err": gl["quad_err"],
            "mc_B": B, "mc_mean": m_mc, "mc_paired_se": se_mc,
            "z_mc_vs_gl": (m_mc - gl_v) / se_mc if se_mc > 0 else 0.0,
        })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "a1_mirror_counterexample_v4.csv", index=False)
    print(f"[A1-V4] Mirror counterexample (GL err={gl['quad_err']:.2e}, B={B:,}): sum GL={gl['sum_top_plus_bottom']:+.7f}, MC={a_sm.mean():+.7f}±{a_sm.std(ddof=1)/math.sqrt(B):.7f} ({time.time()-t0:.1f}s)")
    return df


def run_a2_universal_6a_extended(out_dir: Path, seed: int = 20261402, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    B = 10_000 if smoke else 50_000
    configs = [
        ("Asym_ShiftedExp", 12, 5, 2, 6, 3, 0.01, 0.05),
        ("Asym_GammaShape2", 12, 5, 2, 12, 3, 0.01, 0.05),
        ("Degenerate_Zero", 12, 5, 1, 6, 5, 0.00, 0.05),      # L = T - 1!
        ("Gaussian_L_eq_Tm1", 12, 6, 2, 12, 11, 0.01, 0.05),  # L = T - 1!
        ("Asym_ShiftedExp_K3m1", 4, 3, 1, 2, 1, 0.01, 0.05),
        ("Gaussian_m_eq_Km1", 12, 5, 4, 6, 2, 0.01, 0.05),    # m = K - 1!
    ]
    rows = []
    for dtype, N, K, m, T, L, sig_mu, sigma in configs:
        d_top, d_bot_m, d_top_km = [], [], []
        chunk = 5000
        for st in range(0, B, chunk):
            cb = min(chunk, B - st)
            if dtype.startswith("Asym_ShiftedExp"):
                mu = rng.exponential(scale=sig_mu, size=(cb, N)) - sig_mu
            elif dtype == "Asym_GammaShape2":
                # Gamma(shape=2, scale=sig_mu/sqrt(2)) centered -> log-concave asymmetric!
                mu = rng.gamma(shape=2.0, scale=sig_mu / math.sqrt(2.0), size=(cb, N)) - math.sqrt(2.0) * sig_mu
            elif dtype == "Degenerate_Zero":
                mu = np.zeros((cb, N))
            else:
                mu = rng.normal(0.0, sig_mu, size=(cb, N))
            R = mu[:, :, None] + rng.normal(0.0, sigma, size=(cb, N, T))
            S = R.sum(axis=2)
            idx_ep = np.argpartition(S, N - K, axis=1)[:, N - K:]
            b_i = np.arange(cb)[:, None]
            for tag, R_s in [("ep", R[b_i, idx_ep, :]), ("ctrl", R[:, :K, :])]:
                cs = np.concatenate([np.zeros((cb, K, 1)), np.cumsum(R_s, axis=2)], axis=2)
                sig_m = (cs[:, :, L:T] - cs[:, :, :T - L]) / float(L)
                nxt = R_s[:, :, L:T]
                ew = nxt.mean(axis=1)
                o = np.argsort(sig_m, axis=1)
                r_ord = np.take_along_axis(nxt, o, axis=1)
                gt = (r_ord[:, K - m:, :].mean(axis=1) - ew).mean(axis=1)
                gb = (r_ord[:, :m, :].mean(axis=1) - ew).mean(axis=1)
                gt_km = (r_ord[:, m:, :].mean(axis=1) - ew).mean(axis=1)
                if tag == "ep":
                    ep_t, ep_b, ep_km = gt, gb, gt_km
                else:
                    d_top.append((ep_t - gt) * 1e4)
                    d_bot_m.append((ep_b - gb) * 1e4)
                    d_top_km.append((ep_km - gt_km) * 1e4)

        at, ab, akm = map(np.concatenate, (d_top, d_bot_m, d_top_km))
        comp_diff = float(np.max(np.abs(ab + ((K - m) / float(m)) * akm)))
        rows.append({
            "drift_spec": dtype, "N": N, "K": K, "m": m, "T": T, "L": L, "B": B,
            "E_D_top_m_bp": float(at.mean()), "se_top_m_bp": float(at.std(ddof=1) / math.sqrt(B)),
            "E_D_bot_m_bp": float(ab.mean()), "se_bot_m_bp": float(ab.std(ddof=1) / math.sqrt(B)),
            "sum_top_plus_bot_bp": float((at + ab).mean()),
            "exact_comp_identity_max_err": comp_diff,
            "top_strictly_neg": float(at.mean()) < 0.0,
            "bot_strictly_pos": float(ab.mean()) > 0.0,
        })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "a2_universal_6a_extended_v4.csv", index=False)
    print(f"[A2-V4] Extended Universal 6A ({len(df)} specs, all top<0 & bot>0: {(df['top_strictly_neg'] & df['bot_strictly_pos']).all()}) in {time.time()-t0:.1f}s")
    return df


def run_a3_prop_6c_general_km(out_dir: Path, seed: int = 20261403, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    scales = np.array([0.03, 0.12])
    probs = np.array([0.5, 0.5])
    L = 3
    rows = []
    for K in [3, 4, 5, 6]:
        for m in range(1, K):
            deriv = lo_rev_general_km_first_order_deriv_iid_scales(K=K, m=m, scales=scales, scale_probs=probs, L=L)
            exp_sign = ">" if 2 * m < K else ("0" if 2 * m == K else "<")
            ok = (deriv > 1e-6) if exp_sign == ">" else ((abs(deriv) < 1e-13) if exp_sign == "0" else (deriv < -1e-6))
            rows.append({
                "K": K, "m": m, "K_minus_2m": K - 2 * m, "L": L,
                "scale_dist": "0.5*delta(0.03)+0.5*delta(0.12)",
                "exact_dE_G_LOREV_ctrl_dgamma_at_0": deriv,
                "deriv_bp_per_unit_gamma": deriv * 1e4,
                "theory_sign": exp_sign,
                "matches_theory": ok,
            })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "a3_prop_6c_general_km_v4.csv", index=False)
    print(f"[A3-V4] General-(K,m) 6C(c) random-scale 1st-order deriv ({len(df)} rows, all match={df['matches_theory'].all()}) in {time.time()-t0:.1f}s")
    return df


def run_b1_general_k_phase_boundaries(out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    Ns = [3, 4, 5, 10, 30, 50, 100]
    rows = []
    for N in Ns:
        k_targets = sorted(set([2, max(2, N // 2), N - 1]))
        for K in k_targets:
            p_star = general_k_phase_boundary_p_star(N, K)
            c1_star = general_k_c1_tie_breaker(N, K, p_star)
            # Cross-check exact high-SNR numerical value at theta=40 when p = p_star (C=0): dv(40)/40 ~ C_1!
            dv_40, _ = delta_v_order_stat_independent(N, K, p_star, 40.0, n_quad=64) if N <= 30 else (float("nan"), float("nan"))
            c05 = float(general_k_high_snr_binomial_identity_exact(N, K, Fraction(1, 20)))
            c40 = float(general_k_high_snr_binomial_identity_exact(N, K, Fraction(2, 5)))
            rows.append({
                "N": N, "K": K,
                "p_star_N_K": p_star,
                "C1_at_p_star": c1_star,
                "C1_strictly_neg": c1_star < 0.0,
                "dv_at_p_star_theta40": dv_40,
                "dv_theta40_div_40": dv_40 / 40.0 if not math.isnan(dv_40) else float("nan"),
                "C_at_p005": c05, "C_at_p040": c40,
            })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "b1_general_k_phase_boundaries_v4.csv", index=False)
    print(f"[B1-V4] General-K phase boundaries ({len(df)} rows, all C1<0={df['C1_strictly_neg'].all()}) in {time.time()-t0:.1f}s")
    return df


def run_b2_180_phase_recheck_vs_v3(out_dir: Path, v3_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    v3_b1 = pd.read_csv(v3_dir / "b1_exhaustive_180_phase_diagram.csv")
    v3_b1c = pd.read_csv(v3_dir / "b1c_all_180_pointwise.csv.gz")

    rows = []
    max_point_diff = 0.0
    n_points_checked = 0
    sub_b1 = v3_b1[v3_b1["p"] == 0.05].head(15) if smoke else v3_b1
    for _, r in sub_b1.iterrows():
        N, p, th = int(r["N"]), float(r["p"]), float(r["theta"])
        K_arr, dv_arr, err_arr = delta_v_order_stat_all_k(N, p, th, n_quad=64, n_quad_check=96)
        K_int, dv_int = K_arr[:-1], dv_arr[:-1]
        tol = max(1e-10, 10.0 * float(np.max(err_arr[:-1])))
        cls = classify_sign_sequence(dv_int, K_values=K_int, tol=tol)
        # Compare pointwise against saved V3 B1c
        old_pw = v3_b1c[(v3_b1c["N"] == N) & (v3_b1c["p"] == p) & (np.isclose(v3_b1c["theta"], th))].sort_values("K")
        assert np.array_equal(old_pw["K"].to_numpy(), K_int)
        diff = float(np.max(np.abs(dv_int - old_pw["delta_v"].to_numpy())))
        max_point_diff = max(max_point_diff, diff)
        n_points_checked += len(K_int)
        rows.append({
            "N": N, "p": p, "theta": th, "n_K": len(K_int),
            "regime_v4": cls["regime"], "sign_pattern_v4": cls["sign_pattern"],
            "regime_v3": r["regime"], "sign_pattern_v3": r["sign_pattern"],
            "exact_match_v3": (cls["regime"] == r["regime"]) and (cls["sign_pattern"] == r["sign_pattern"]),
            "max_abs_diff_vs_v3": diff,
            "max_quad_err": float(np.max(err_arr[:-1])),
        })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "b2_180_phase_recheck_vs_v3_v4.csv", index=False)
    print(f"[B2-V4] Rechecked {len(df)} configs / {n_points_checked:,} (N,K) points vs V3: all match={df['exact_match_v3'].all()}, max_diff={max_point_diff:.2e} ({time.time()-t0:.1f}s)")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Run V4 Part A & Part B verification suite.")
    parser.add_argument("--out-dir", type=str, default="results-v4/tables")
    parser.add_argument("--v3-dir", type=str, default="results-v3/tables")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t_all = time.time()

    run_a1_mirror_counterexample(out_dir, smoke=args.smoke)
    run_a2_universal_6a_extended(out_dir, smoke=args.smoke)
    run_a3_prop_6c_general_km(out_dir, smoke=args.smoke)
    run_b1_general_k_phase_boundaries(out_dir, smoke=args.smoke)
    run_b2_180_phase_recheck_vs_v3(out_dir, Path(args.v3_dir), smoke=args.smoke)
    print(f"=== V4 PART A & PART B COMPLETE in {time.time()-t_all:.1f}s ===")


if __name__ == "__main__":
    main()
