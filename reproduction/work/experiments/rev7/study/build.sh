#!/bin/bash
set -eu
inc=${1:-../../cross}
omp=$(brew --prefix libomp)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DFAIR -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I"$inc" -I"$inc/build" main.cpp -L"$omp/lib" -lomp -framework Accelerate -o trial
