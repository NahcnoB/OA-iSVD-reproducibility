#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../env.sh
mkdir -p isolated
cp ../cross/build/*.hpp ../cross/perf_scope.hpp isolated/
sed 's/const Vec\&p=a;/const Vec\&p=a;seen_p=p;/' ../cross/build/core.hpp > isolated/core.hpp
sed 's/ trial.cpp / -Iisolated verify.cpp /' ../cross/compile.sh >isolated/c.sh
bash isolated/c.sh -DFAIR -o isolated/calc
cd ../cross
../paper/isolated/calc "$@" > ../paper/verification/running.csv
if [[ $# == 0 ]]; then mv ../paper/verification/{running,replay}.csv; fi
