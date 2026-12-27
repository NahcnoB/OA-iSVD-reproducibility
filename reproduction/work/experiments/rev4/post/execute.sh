#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../env.sh
mkdir -p verification
date -u >verification/start.log
shasum -a 256 tests/{run.cpp,protocol.md,precheck.py,build.sh} ../../rev3/data/{P,V}.bin ../../cross/{perf_scope.hpp,build/*.hpp} > verification/pre.sha256
bash tests/build.sh -DFAIR -o tests/run >verification/compile.log 2>&1
tests/run audit >verification/audit.log 2>verification/audit_counters.log
python3 -B tests/precheck.py >verification/precheck.log
date -u >>verification/start.log
shasum -a 256 tests/{order.txt,run} verification/{check.csv,expected.txt} >verification/pretime.sha256
tests/run time >verification/time.log 2>verification/time_counters.log
date -u >>verification/start.log
python3 -B tests/report.py >verification/report.log
cat verification/report.log
