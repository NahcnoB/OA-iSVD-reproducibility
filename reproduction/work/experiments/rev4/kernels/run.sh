#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../env.sh
python3 -B prepare.py
omp=$(brew --prefix libomp)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -Iinc counter.cpp -L"$omp/lib" -lomp -framework Accelerate -o counter
unset REPLAY_DENSE UNCOMPRESSED
for mode in structured uncompressed dense;do
 unset UNCOMPRESSED
 if [ "$mode" = uncompressed ];then export UNCOMPRESSED=1;fi
 if [ "$mode" = dense ];then export REPLAY_DENSE=1;fi
 ./counter >trace.csv
 python3 -B replay.py >"$mode.log"
 for f in ledger.csv sources.csv trace.csv last.npz state.bin;do mv "$f" "${mode}_$f";done
done
python3 -B maps.py >maps.log
python3 -B observables.py
