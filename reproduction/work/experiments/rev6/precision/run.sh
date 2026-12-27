#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../env.sh
export REPLAY_DENSE=1
unset UNCOMPRESSED
mkdir -p build
export TMPDIR="$PWD/build" CLANG_MODULE_CACHE_PATH="$PWD/build/cache"
python3 -B - <<'PY'
from pathlib import Path
src=Path('../../rev4/kernels/inc')
Path('build/paired.hpp').write_bytes((src/'pared.hpp').read_bytes())
c=(src/'core.hpp').read_text()
mark='directload::compressed(l.P,old.C,r,next.C,m,n,nt,true);'
assert c.count(mark)==1
c=c.replace(mark,'if (precision_mode) apply_dd_rotation(l.P[0].X,l.P[1].X,next.C,n); else '+mark)
Path('build/core.hpp').write_text(c)
# Take the numerical definitions and probe from the recorded diagnostic source.
d=Path('../../rev2/diagnose.cpp').read_text().split('void test(string name')[0]
d=d.replace('#include "pared.hpp"','#include "paired.hpp"')
assert '#include "paired.hpp"' in d
Path('build/numeric.hpp').write_text(d+'\n}\n')
PY
omp=$(brew --prefix libomp)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -ffp-contract=off -std=c++17 -Wno-deprecated-declarations -Wno-return-type -Xpreprocessor -fopenmp -I"$omp/include" -DWITH_GPU -x objective-c++ -fobjc-arc -framework Metal -framework MetalPerformanceShaders -framework Foundation -Ibuild -I../../rev4/kernels/inc intervention.cpp -L"$omp/lib" -lomp -framework Accelerate -o build/control
./build/control 2>counters.log
python3 -B assess.py
