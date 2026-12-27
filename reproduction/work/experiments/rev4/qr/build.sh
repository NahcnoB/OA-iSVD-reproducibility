#!/bin/bash
set -eu
cd "$(dirname "$0")"
. ../../env.sh
omp=$(brew --prefix libomp)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I../../cross -I../../cross/build bench.cpp -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o bench
