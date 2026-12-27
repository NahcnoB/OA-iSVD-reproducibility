#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../../env.sh
export PYTHONDONTWRITEBYTECODE=1
if [[ "${1:-}" != "--reuse" ]]; then bash build.sh; fi
python3 -B measure.py 2>python_core.csv > results.log
cat results.log
