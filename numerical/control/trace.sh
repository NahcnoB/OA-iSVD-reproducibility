#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
omp=$(brew --prefix libomp)
inc=${1:?}
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I"$inc" -I"$inc/build" trace.cc -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o trace
./trace "${2:?}"
cmp OA_check.bin "${3:?}/oa.bin"
cmp H_check.bin "${3:?}/explicit.bin"
