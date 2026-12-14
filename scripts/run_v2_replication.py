"""
Work Package A.1: Independent Full Replication of PR #2 (commit 94f69da) into results-v2/replication/
and table-by-table numerical diff audit -> audit/replication-diff.csv.

Never modifies original results/ or original configs/.
Checks whether live Kenneth French 49-Industry ZIP SHA-256 matches PR #2 snapshot.
"""

from __future__ import annotations

import hashlib
import json
import ssl
import subprocess
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


def check_kf49_live_sha256(url: str, cached_sha: str) -> dict:
    """Download Kenneth French ZIP fresh into memory to check if upstream changed since PR #2."""
    t0 = time.time()
    try:
        ctx = ssl.create_default_context()
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Academic Audit Pipeline)"})
        with urllib.request.urlopen(req, timeout=30, context=ctx) as resp:
            data = resp.read()
        live_sha = hashlib.sha256(data).hexdigest()
        return {
            "status": "fetched_ok",
            "live_size_bytes": len(data),
            "live_sha256": live_sha,
            "pr2_snapshot_sha256": cached_sha,
            "matches_pr2_exact": live_sha == cached_sha,
            "elapsed_s": round(time.time() - t0, 2),
        }
    except Exception as exc:
        return {
            "status": f"fetch_error: {exc}",
            "pr2_snapshot_sha256": cached_sha,
            "matches_pr2_exact": None,
            "elapsed_s": round(time.time() - t0, 2),
        }


def diff_tables(orig_dir: Path, rep_dir: Path) -> pd.DataFrame:
    """Compare every CSV table in orig_dir/tables against rep_dir/tables cell-by-cell."""
    rows = []
    for orig_csv in sorted((orig_dir / "tables").glob("*.csv")):
        name = orig_csv.name
        rep_csv = rep_dir / "tables" / name
        if not rep_csv.exists():
            rows.append({
                "table_name": name,
                "orig_rows": len(pd.read_csv(orig_csv)),
                "rep_rows": 0,
                "shape_match": False,
                "cols_match": False,
                "numeric_cols_compared": 0,
                "max_abs_diff": np.nan,
                "median_abs_diff": np.nan,
                "max_rel_diff": np.nan,
                "n_diff_gt_1e12": -1,
                "n_diff_gt_1e6": -1,
                "na_mask_mismatches": -1,
                "non_numeric_mismatches": -1,
                "tolerance_rule": "max_abs_diff <= 1e-12 (deterministic same-seed)",
                "verdict": "MISSING_IN_REP",
                "notes": "Table missing from replication run",
            })
            continue

        df_o = pd.read_csv(orig_csv)
        df_r = pd.read_csv(rep_csv)
        shape_match = df_o.shape == df_r.shape
        cols_match = list(df_o.columns) == list(df_r.columns)

        max_abs = 0.0
        med_abs = 0.0
        max_rel = 0.0
        n_gt_1e12 = 0
        n_gt_1e6 = 0
        na_mismatch = 0
        str_mismatch = 0
        num_cols = 0
        diff_cols_detail = []

        if shape_match and cols_match:
            all_abs_diffs = []
            for col in df_o.columns:
                so, sr = df_o[col], df_r[col]
                if pd.api.types.is_numeric_dtype(so) and pd.api.types.is_numeric_dtype(sr):
                    num_cols += 1
                    vo = so.to_numpy(dtype=float)
                    vr = sr.to_numpy(dtype=float)
                    na_o = np.isnan(vo)
                    na_r = np.isnan(vr)
                    nm = int(np.sum(na_o != na_r))
                    na_mismatch += nm
                    both_fin = (~na_o) & (~na_r)
                    if both_fin.any():
                        ad = np.abs(vo[both_fin] - vr[both_fin])
                        rd = ad / np.maximum(np.abs(vo[both_fin]), 1e-15)
                        c_max = float(ad.max())
                        if c_max > 1e-12:
                            diff_cols_detail.append(f"{col}:{c_max:.2e}")
                        max_abs = max(max_abs, c_max)
                        max_rel = max(max_rel, float(rd.max()))
                        n_gt_1e12 += int(np.sum(ad > 1e-12))
                        n_gt_1e6 += int(np.sum(ad > 1e-6))
                        all_abs_diffs.append(ad)
                else:
                    sm = int(np.sum(so.fillna("__NA__").astype(str) != sr.fillna("__NA__").astype(str)))
                    str_mismatch += sm
                    if sm > 0:
                        diff_cols_detail.append(f"{col}:str_diff={sm}")
            if all_abs_diffs:
                med_abs = float(np.median(np.concatenate(all_abs_diffs)))

        if shape_match and cols_match and na_mismatch == 0 and str_mismatch == 0 and max_abs <= 1e-12:
            verdict = "EXACT_BITWISE_MATCH"
        elif shape_match and cols_match and str_mismatch == 0 and max_abs <= 1e-12 and na_mismatch > 0:
            verdict = "VALUES_MATCH_NA_SCHEMA_DIFF"
        elif shape_match and cols_match and str_mismatch == 0 and max_abs <= 1e-4:
            verdict = "NUMERIC_CLOSE_DIFFERENCE"
        else:
            verdict = "DISCREPANCY_DETECTED"

        notes = "; ".join(diff_cols_detail[:8]) if diff_cols_detail else "Exact match across all columns"
        if na_mismatch > 0:
            notes = f"na_mismatch={na_mismatch} (e.g. compute_turnover NaN vs computed); " + notes

        rows.append({
            "table_name": name,
            "orig_rows": len(df_o),
            "rep_rows": len(df_r),
            "shape_match": shape_match,
            "cols_match": cols_match,
            "numeric_cols_compared": num_cols,
            "max_abs_diff": max_abs,
            "median_abs_diff": med_abs,
            "max_rel_diff": max_rel,
            "n_diff_gt_1e12": n_gt_1e12,
            "n_diff_gt_1e6": n_gt_1e6,
            "na_mask_mismatches": na_mismatch,
            "non_numeric_mismatches": str_mismatch,
            "tolerance_rule": "max_abs_diff <= 1e-12 (same seed) / <= 1e-4 (if implementation path changed)",
            "verdict": verdict,
            "notes": notes,
        })
    return pd.DataFrame(rows)


def main() -> None:
    rep_root = Path("results-v2/replication")
    rep_root.mkdir(parents=True, exist_ok=True)
    log = {"started_utc": datetime.now(timezone.utc).isoformat(), "steps": {}}

    # 1. Run original pytest suite
    t0 = time.time()
    p_pytest = subprocess.run([sys.executable, "-m", "pytest", "-v"], capture_output=True, text=True)
    log["steps"]["orig_pytest"] = {
        "returncode": p_pytest.returncode,
        "elapsed_s": round(time.time() - t0, 2),
        "tail": p_pytest.stdout.splitlines()[-5:],
    }
    print(f"[REP 1/4] Original pytest rc={p_pytest.returncode} in {log['steps']['orig_pytest']['elapsed_s']}s")

    # 2. Check live KF49 SHA-256 vs PR #2 manifest
    orig_manifest = json.loads(Path("results/data_manifest.json").read_text(encoding="utf-8"))
    kf_check = check_kf49_live_sha256(orig_manifest["source_url"], orig_manifest["archive_sha256"])
    log["steps"]["kf49_live_check"] = kf_check
    print(f"[REP 2/4] Live KF49 check: matches_pr2_exact={kf_check['matches_pr2_exact']}")

    # 3. Re-run FULL original main MC config (all stages!) into results-v2/replication
    mc_cfg = yaml.safe_load(Path("configs/exp_main_v1.yaml").read_text(encoding="utf-8"))
    mc_cfg["output_dir"] = str(rep_root)
    mc_cfg_path = rep_root / "exp_main_v1_rep.yaml"
    mc_cfg_path.write_text(yaml.safe_dump(mc_cfg, sort_keys=False), encoding="utf-8")

    t1 = time.time()
    p_mc = subprocess.run(
        [sys.executable, "-u", "-m", "src.run_mc", "--config", str(mc_cfg_path), "--stages", "all"],
        capture_output=True, text=True,
    )
    log["steps"]["orig_mc_full"] = {
        "returncode": p_mc.returncode,
        "elapsed_s": round(time.time() - t1, 2),
        "stdout": p_mc.stdout.splitlines(),
        "stderr": p_mc.stderr.splitlines()[-10:],
    }
    print(f"[REP 3/4] Full MC replication rc={p_mc.returncode} in {log['steps']['orig_mc_full']['elapsed_s']}s")

    # 4. Re-run FULL original KF49 empirical config into results-v2/replication
    kf_cfg = yaml.safe_load(Path("configs/exp_empirical_kf49.yaml").read_text(encoding="utf-8"))
    kf_cfg["output_dir"] = str(rep_root)
    kf_cfg_path = rep_root / "exp_empirical_kf49_rep.yaml"
    kf_cfg_path.write_text(yaml.safe_dump(kf_cfg, sort_keys=False), encoding="utf-8")

    t2 = time.time()
    p_kf = subprocess.run(
        [sys.executable, "-u", "-m", "src.run_empirical_kf49", "--config", str(kf_cfg_path)],
        capture_output=True, text=True,
    )
    log["steps"]["orig_kf49_full"] = {
        "returncode": p_kf.returncode,
        "elapsed_s": round(time.time() - t2, 2),
        "stdout": p_kf.stdout.splitlines(),
        "stderr": p_kf.stderr.splitlines()[-10:],
    }
    print(f"[REP 4/4] Full KF49 replication rc={p_kf.returncode} in {log['steps']['orig_kf49_full']['elapsed_s']}s")

    # 5. Diff all 14 tables
    df_diff = diff_tables(Path("results"), rep_root)
    Path("audit").mkdir(exist_ok=True)
    df_diff.to_csv("audit/replication-diff.csv", index=False)
    log["finished_utc"] = datetime.now(timezone.utc).isoformat()
    log["diff_summary"] = df_diff[["table_name", "verdict", "max_abs_diff", "na_mask_mismatches"]].to_dict(orient="records")
    Path("results-v2/logs/replication_audit_run.json").write_text(
        json.dumps(log, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\n=== Replication Diff Summary ===")
    print(df_diff[["table_name", "orig_rows", "rep_rows", "max_abs_diff", "na_mask_mismatches", "verdict"]].to_string(index=False))


if __name__ == "__main__":
    main()
