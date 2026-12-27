#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/../.."
source ../env.sh
omp=$(brew --prefix libomp)
mkdir -p "$here/dumps"
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -I../cross -I../cross/build -Itests "$here/dump.cpp" -L"$omp/lib" -lomp -framework Accelerate -DFAIR -o "$here/dump"
"$here/dump" "$here/dumps" >"$here/outputs.csv"
cd "$here"
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 dd.cpp -o dd
./dd > entry.csv
python3 -B verify.py > check.log
cat check.log
