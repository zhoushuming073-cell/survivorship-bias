"""
Download, verify (SHA-256), parse, and audit Kenneth French 49 Industry Portfolios (Monthly).

Usage:
    PYTHONPATH=. python3 -m src.fetch_kf49 --config configs/exp_empirical_kf49.yaml
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import ssl
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd
import yaml


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_kf49_csv(raw_text: str) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, str]]:
    """
    Parse official Kenneth French 49_Industry_Portfolios.CSV into two DataFrames:
      - vw_monthly: Average Value Weighted Returns -- Monthly (decimal simple returns)
      - ew_monthly: Average Equal Weighted Returns -- Monthly (decimal simple returns)
    Missing codes (-99.99, -999, -99.990, etc. <= -99.0 in percent units) converted to NaN.
    """
    lines = raw_text.splitlines()
    header_notes = "\n".join(lines[:10]).strip()

    def _extract_table(anchor_regex: str) -> pd.DataFrame:
        start_idx = None
        for i, line in enumerate(lines):
            if re.search(anchor_regex, line, flags=re.IGNORECASE):
                start_idx = i
                break
        if start_idx is None:
            raise RuntimeError(f"Could not find table matching {anchor_regex}")

        # Find column header line (first line after anchor containing commas & non-empty names)
        hdr_idx = start_idx + 1
        while hdr_idx < len(lines) and "," not in lines[hdr_idx]:
            hdr_idx += 1
        col_names = [c.strip() for c in lines[hdr_idx].split(",")]
        # First column is YYYYMM date (often blank header)
        col_names[0] = "YYYYMM"

        data_rows = []
        for line in lines[hdr_idx + 1 :]:
            s = line.strip()
            if not s:
                if data_rows:
                    break
                continue
            parts = [p.strip() for p in s.split(",")]
            if not re.fullmatch(r"\d{6}", parts[0]):
                if data_rows:
                    break
                continue
            data_rows.append(parts[: len(col_names)])

        df = pd.DataFrame(data_rows, columns=col_names)
        df["YYYYMM"] = df["YYYYMM"].astype(str)
        df.index = pd.to_datetime(df["YYYYMM"], format="%Y%m")
        df = df.drop(columns=["YYYYMM"]).apply(pd.to_numeric, errors="coerce")
        # Official Kenneth French missing-data indicators are -99.99 and -999
        df = df.where(df > -99.0, np.nan)
        # Convert from percentage points to decimal simple returns
        df = df / 100.0
        return df

    vw = _extract_table(r"Average Value Weighted Returns\s*--\s*Monthly")
    ew = _extract_table(r"Average Equal Weighted Returns\s*--\s*Monthly")
    return vw, ew, {"header_preview": header_notes}


def fetch_and_prepare_kf49(cfg: Dict) -> Dict:
    url = cfg["kf49_url"]
    raw_dir = Path(cfg["raw_dir"])
    proc_dir = Path(cfg["processed_dir"])
    out_dir = Path(cfg["output_dir"])
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    zip_path = raw_dir / "49_Industry_Portfolios_CSV.zip"
    dl_time = datetime.now(timezone.utc).isoformat()

    if zip_path.exists():
        zip_bytes = zip_path.read_bytes()
        dl_source = "cached_local_raw"
    else:
        ctx = ssl.create_default_context()
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Academic Research Pipeline)"})
        with urllib.request.urlopen(req, timeout=30, context=ctx) as resp:
            zip_bytes = resp.read()
        zip_path.write_bytes(zip_bytes)
        dl_source = "fresh_download"

    zip_sha256 = _sha256_bytes(zip_bytes)

    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        csv_names = [n for n in zf.namelist() if n.lower().endswith(".csv")]
        if not csv_names:
            raise RuntimeError("No CSV found inside Kenneth French ZIP")
        csv_name = csv_names[0]
        csv_bytes = zf.read(csv_name)

    csv_sha256 = _sha256_bytes(csv_bytes)
    raw_text = csv_bytes.decode("latin-1")
    vw, ew, meta = parse_kf49_csv(raw_text)

    # Audit missing values and find earliest month from which ALL 49 industries are non-missing continuously
    def _balanced_start(df: pd.DataFrame) -> Tuple[str, int, Dict[str, str]]:
        # For each industry, find last NaN date (if any)
        last_nan = {}
        for col in df.columns:
            nans = df.index[df[col].isna()]
            if len(nans) > 0:
                last_nan[col] = nans.max().strftime("%Y-%m")
        all_valid = df.notna().all(axis=1)
        # Find earliest index i such that all_valid[i:] are all True
        valid_vals = all_valid.to_numpy()
        first_cont_idx = None
        for i in range(len(valid_vals)):
            if valid_vals[i:].all():
                first_cont_idx = i
                break
        if first_cont_idx is None:
            raise RuntimeError("No continuous balanced window found")
        start_str = df.index[first_cont_idx].strftime("%Y-%m")
        n_months = len(df) - first_cont_idx
        return start_str, n_months, last_nan

    vw_bal_start, vw_bal_n, vw_nans = _balanced_start(vw)
    ew_bal_start, ew_bal_n, ew_nans = _balanced_start(ew)

    # Save cleaned CSVs locally in data/processed/ (gitignored)
    vw.to_csv(proc_dir / "kf49_vw_monthly.csv", index_label="date")
    ew.to_csv(proc_dir / "kf49_ew_monthly.csv", index_label="date")

    manifest = {
        "dataset": "Kenneth French Data Library — 49 Industry Portfolios (Monthly)",
        "source_url": url,
        "download_mode": dl_source,
        "recorded_at_utc": dl_time,
        "archive_filename": zip_path.name,
        "archive_size_bytes": len(zip_bytes),
        "archive_sha256": zip_sha256,
        "inner_csv_filename": csv_name,
        "inner_csv_sha256": csv_sha256,
        "units_raw": "percent per month (e.g., 1.23 means +1.23%)",
        "units_cleaned": "decimal simple return per month (raw / 100.0)",
        "missing_codes_rule": "Values <= -99.0 in raw percent units (-99.99, -999) recoded as NaN",
        "license_and_redistribution": (
            "Freely downloadable for academic research from Kenneth R. French Data Library (Dartmouth Tuck). "
            "Raw archives are kept in gitignored data/raw/ and not redistributed in the repository; "
            "re-run `python3 -m src.fetch_kf49 --config configs/exp_empirical_kf49.yaml` to reproduce."
        ),
        "vw_monthly": {
            "n_industries": int(vw.shape[1]),
            "raw_start": vw.index.min().strftime("%Y-%m"),
            "raw_end": vw.index.max().strftime("%Y-%m"),
            "raw_months": int(len(vw)),
            "continuous_balanced_start": vw_bal_start,
            "continuous_balanced_months": int(vw_bal_n),
            "industries_with_early_missing": len(vw_nans),
            "latest_missing_dates_sample": dict(sorted(vw_nans.items(), key=lambda kv: kv[1], reverse=True)[:10]),
        },
        "ew_monthly": {
            "n_industries": int(ew.shape[1]),
            "raw_start": ew.index.min().strftime("%Y-%m"),
            "raw_end": ew.index.max().strftime("%Y-%m"),
            "raw_months": int(len(ew)),
            "continuous_balanced_start": ew_bal_start,
            "continuous_balanced_months": int(ew_bal_n),
            "industries_with_early_missing": len(ew_nans),
        },
        "header_preview": meta["header_preview"],
    }

    manifest_path = out_dir / "data_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[KF49] Manifest written to {manifest_path}")
    print(f"  VW: {vw.index.min().strftime('%Y-%m')}..{vw.index.max().strftime('%Y-%m')} | balanced from {vw_bal_start} ({vw_bal_n} mos)")
    print(f"  EW: {ew.index.min().strftime('%Y-%m')}..{ew.index.max().strftime('%Y-%m')} | balanced from {ew_bal_start} ({ew_bal_n} mos)")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, default="configs/exp_empirical_kf49.yaml")
    args = parser.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    fetch_and_prepare_kf49(cfg)


if __name__ == "__main__":
    main()
