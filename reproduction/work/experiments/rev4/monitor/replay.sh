#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../../env.sh
mkdir -p tmp
omp=$(brew --prefix libomp)
inc=${MONITOR_INCLUDE:-../../cross}
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I"$inc" -I"$inc/build" monitor.cpp -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o tmp/monitor
echo 'case,attempt,status,pid,qos,user,user_p,system,system_p,instructions,instructions_p,cycles,cycles_p' > counters.csv
for caseId in P1 P2 P3 P4 V1 V2 V3 V4 C1 C2 C3 C4 CA; do
 for attempt in {1..30}; do
  rc=0
  tmp/monitor "$caseId" 2>tmp/counters || rc=$?
  echo "$caseId,$attempt,$rc,$(cat tmp/counters)" | tee -a counters.csv
  if [[ $rc == 0 ]]; then break; fi
  if [[ $rc != 76 ]]; then exit "$rc"; fi
 done
 [[ $rc == 0 ]] || exit "$rc"
done
