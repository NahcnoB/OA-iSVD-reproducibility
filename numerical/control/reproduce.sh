#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 HOMEBREW_NO_AUTO_UPDATE=1
base="${1:?}"
ref="${2:?}"
repo="${3:?}"
wake="${4:?}"
x="${5:?}"
bash run.sh "$base" "$ref"
"$PYTHON" -Bu permute.py "$base" "$ref" "$repo" "$wake"
"$PYTHON" -Bu summarize.py
"$PYTHON" -Bu projection.py "$base" "$ref"
bash trace.sh "$repo/reproduction/work/experiments/cross" "$x" "$base"
"$PYTHON" -Bu pathway.py "$base" "$ref"
