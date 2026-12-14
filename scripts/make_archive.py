"""
Create a clean, distributable research archive (.tar.gz) containing ONLY authorized,
reproducible project materials (excludes raw downloaded archives, third-party PDFs,
caches, and .git metadata).

Usage:
    python3 scripts/make_archive.py --output /path/to/survivorship-bias-p0-p3-archive.tar.gz
"""

from __future__ import annotations

import argparse
import tarfile
from pathlib import Path


INCLUDE_PATHS = [
    "README.md",
    "DECISION.md",
    "REPORT.md",
    "STATUS.md",
    "requirements.txt",
    ".gitignore",
    "docs",
    "review",
    "theory",
    "protocol",
    "configs",
    "src",
    "tests",
    "scripts",
    "results",
]

EXCLUDE_SUFFIXES = {".pyc", ".pdf", ".zip"}
EXCLUDE_DIRS = {"__pycache__", ".pytest_cache", ".git", "data"}


def _should_exclude(path: Path) -> bool:
    if any(part in EXCLUDE_DIRS for part in path.parts):
        return True
    if path.suffix.lower() in EXCLUDE_SUFFIXES:
        return True
    return False


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=str, required=True)
    args = parser.parse_args()

    repo = Path(".").resolve()
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    with tarfile.open(out_path, "w:gz") as tf:
        for item in INCLUDE_PATHS:
            p = repo / item
            if not p.exists():
                continue
            if p.is_file():
                if not _should_exclude(p.relative_to(repo)):
                    tf.add(p, arcname=str(Path("survivorship-bias-p0-p3") / p.relative_to(repo)))
                    count += 1
            else:
                for sub in sorted(p.rglob("*")):
                    if sub.is_file() and not _should_exclude(sub.relative_to(repo)):
                        tf.add(sub, arcname=str(Path("survivorship-bias-p0-p3") / sub.relative_to(repo)))
                        count += 1

    print(f"[archive] Packed {count} authorized files -> {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
