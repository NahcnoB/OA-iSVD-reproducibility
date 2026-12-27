#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source ../../env.sh
shasum -a 256 sign/{design.md,check.cpp,build.sh,report.py} >sign/pre.sha256
bash sign/build.sh -DFAIR -o sign/check >sign/compile.log 2>&1
sign/check >sign/run.log 2>&1
python3 -B sign/report.py |tee sign/results.log
