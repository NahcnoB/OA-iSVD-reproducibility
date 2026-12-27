#!/bin/bash
set -eu
out=$(cd "$(dirname "$0")" && pwd)
cd "$out/../../rev3"
source ../env.sh
omp=$(brew --prefix libomp)
mkdir -p "$out/raw"
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I../cross -I../cross/build -I"$out" -Itests "$out/read.cpp" -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o "$out/read"
cd "$out"
"$out/read" "$out/raw" > "$out/probe.csv"
