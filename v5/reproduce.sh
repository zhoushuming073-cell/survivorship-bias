#!/usr/bin/env bash
# Usage: bash v5/reproduce.sh NEW_DIRECTORY [/path/to/original/KF49.zip]
set -eu -o pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/.." && pwd)
dest=${1:?Pass a new empty output location outside the source tree}
archive=${2:-}
mkdir "$dest"
dest=$(cd "$dest" && pwd)
if [ -n "$archive" ]; then
  archive=$(cd "$(dirname "$archive")" && pwd)/$(basename "$archive")
fi
mkdir "$dest/ref" "$dest/out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
cd "$here"
python test_v5.py -v
python review/oracle.py --output "$dest/ref/truth.csv" --fresh "$dest/ref/fresh.csv"
python simulate.py --scratch "$dest/draws" --workers "${WORKERS:-2}"
python summarize.py --scratch "$dest/draws" --out "$dest/out" --ref "$dest/ref"
if [ -n "$archive" ]; then
  python empirical.py --archive "$archive" --repo "$repo" --out "$dest/out"
  python review/crosscheck.py --archive "$archive" --scratch "$dest/draws" --out "$dest/out"
else
  echo "NO ARCHIVE: historical checks and archive-dependent crosscheck not run."
  python -c 'import sys; from pathlib import Path; from review.crosscheck import rerun; rerun(Path(sys.argv[1]))' "$dest/draws"
fi
python verify.py "$dest"
