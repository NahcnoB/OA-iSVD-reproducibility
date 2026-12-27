#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source ../../env.sh
python3 -B precision/make.py
sed -e 's@tests/run.cpp@precision/gram.cpp@' tests/build.sh >precision/build.sh
bash precision/build.sh -DFAIR -o precision/replay
precision/replay
python3 -B precision/report.py |tee precision/results.log
