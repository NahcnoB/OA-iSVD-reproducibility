#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../../env.sh
omp=$(brew --prefix libomp)
mkdir -p tmp
export TMPDIR="$PWD/tmp" CLANG_MODULE_CACHE_PATH="$PWD/tmp/clang"
cc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -I../../rev2/isolated)
clang++ "${cc[@]}" -dynamiclib monitor.cpp -o tmp/monitor.dylib
clang++ "${cc[@]}" -Xpreprocessor -fopenmp -I"$omp/include" -DFAIR -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation entry.cpp -L"$omp/lib" -lomp -framework Accelerate -o tmp/entry
for rep in 1 2 3 4 5 6 7 8 9 10; do
 if ./tmp/entry > states.csv 2>entry_core.csv; then exit 0; else code=$?; fi
 [[ "$code" == 5 ]] || exit "$code"
done
echo "Failed to verify the P-core counters" >&2
exit 5
