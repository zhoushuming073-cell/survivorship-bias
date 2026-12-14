# V3 Protocol-to-Execution Deviation Audit & D2 Table 5 Forensics

This document provides a complete, transparent audit of every discrepancy between PR #4's `protocol-v3/experiment-protocol-v3.0.md` and actual V3 code/results, plus the exact root cause of why 6 rows (`M2_Hetero_Sum` and `M3_Hetero_Compound`) in `results-v3/tables/d2_coverage_calibration_v3.csv` did not match a single-process sequential rerun.

## 1. Complete V3 Protocol-vs-Execution Deviation Table

| Component | Parameter | `protocol-v3` Stated Value | Actual V3 Code & Results | Impact & V4 Remediation |
|---|---|---|---|---|
| **D1** | `M_sub_boot` (nonlinear) | `100` (prose) | `60` (`src/run_empirical_kf49_v3.py` L138) | Replaced in V4 by **exact hypergeometric analytical control** for `LO-MOM`/`LO-REV` (0 noise) and `M_sub=100` + multi-seed convergence (`10..500`) for `IVOL`. |
| **D2** | `R_cal` | `150` | `100` | Frozen in `protocol-v4.0.json` at `R_cal = 100` and executed identically. |
| **D2** | `B_truth` | `12,000` | `10,000` | Frozen at `B_truth = 10,000` and executed identically. |
| **D2** | `B_boot` | `150` | `100` | Frozen at `B_boot = 100` and executed identically. |
| **D2** | `M_ctrl_boot` | `40` | `16` | Exact analytical (0 noise) for `L-MOM`/`LO-MOM`/`LO-REV`; frozen at `25` for `IVOL` and executed identically. |
| **D2** | Scenario grid | Promised full Homo/Hetero $\times$ Sum/Compound & IVOL | 4 scenarios; no `Homo_Compound`, no `IVOL` under homoskedasticity | V4 expands to **6 scenarios** including `M1c_Homo_Compound` and exploratory `M4_Exploratory_FactorAR1_Compound`. |
| **D3** | `K_list` | Listed `[10, 15]` in protocol text | Actually ran `[10, 15, 25]` (192 pairs = 576 rows) | Frozen at `[10, 15, 25]` in `protocol-v4.0.json`. |
| **Loader** | Data hash check | Logged "hashes verified" | Printed SHA-256 without comparing against expected manifest | V4 enforces hard `ValueError` assertion against `protocol-v4/data-manifest-v4.json`, tested via negative unit test. |
| **Git history** | Protocol freeze evidence | Single PR #4 commit | Protocol & results committed together | V4 commits `protocol-v4/`, `RESPONSE-V4.md` inventory, and red tests in **Commit 1 BEFORE running any V4 main experiment**. |

## 2. Exact Root Cause Forensics of D2 Table 5 M2 & M3 Non-Reproducibility

During PR #4 execution, running all four D2 scenarios in a single process exceeded the 600-second background task timeout, so D2 was executed in **two parallel Python invocations** with distinct seeds and merged:
1. Part 1 (`M0_Homo_Sum`, `M1_Homo_Sum`): invoked with `seed=20261321` -> `_d2_part1.csv`.
2. Part 2 (`M2_Hetero_Sum`, `M3_Hetero_Compound`): invoked with **`seed=20261322`** -> `_d2_part2.csv`.
3. Concatenated `_d2_part1.csv` + `_d2_part2.csv` -> `results-v3/tables/d2_coverage_calibration_v3.csv`.

Because `src/run_empirical_kf49_v3.py` initialized a single mutable `rng = np.random.default_rng(seed)` **outside** the scenario loop (default `seed=20261321`):
- Running `M0..M3` sequentially reproduced `M0` and `M1` identically (4/10 rows matched!), because Part 1 started from `seed=20261321`.
- `M2` and `M3` diverged in both sequential rerun (where `rng` had been advanced by `M0, M1`) AND single-batch filtered rerun with default `seed=20261321` (instead of `seed=20261322`)!

**V4 Permanent Architectural Fix**: In `src/run_empirical_kf49_v4.py`, every scenario `sid` and sub-role (`truth`, `outer_paths`, `bootstrap`) receives its own immutable deterministic `np.random.SeedSequence([BASE_SEED, sid, role_id])`. Running all scenarios sequentially, in parallel, in reverse order, or any single scenario in isolation is guaranteed (and pytest-asserted!) to yield **bit-for-bit identical** outputs (`max_abs_diff == 0.0`).
