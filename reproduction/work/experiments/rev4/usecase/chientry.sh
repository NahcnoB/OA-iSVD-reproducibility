#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../env.sh
omp=$(brew --prefix libomp)
mkdir -p tmp
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I../../rev2/isolated chientry.cpp -L"$omp/lib" -lomp -framework Accelerate -o chientry
./chientry > probes.csv
