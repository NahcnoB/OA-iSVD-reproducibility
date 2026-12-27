#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../../env.sh
omp=$(brew --prefix libomp)
inc=../../cross
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I"$inc" -I"$inc/build" extract.cpp -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o extract
./extract ../../cross/inputs/C.bin >probe.log
cat probe.log
