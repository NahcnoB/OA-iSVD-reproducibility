#!/bin/bash
# Run only in a fresh copy. This regenerates the numerical diagnostic tables.
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
test -f ../paper/extension.bin
test -f ../cross/refs/P/96.bin
test -f ../cross/refs/V/96.bin
mkdir -p isolated analysis
cp ../cross/build/*.hpp ../cross/perf_scope.hpp isolated/
sed 's/const Vec\&p=a;/const Vec\&p=a;seen_p=p;/' ../cross/build/core.hpp > isolated/core.hpp
bash diag.sh -DFAIR -o isolated/audit
bash physical.sh -DFAIR -o isolated/physical
bash polar.sh -DFAIR -o isolated/polar
bash sham.sh -DFAIR -o isolated/sham
(cd ../cross && ../rev2/isolated/audit) > analysis/local.csv
./isolated/physical > analysis/switch.csv
./isolated/polar > analysis/polar.csv
./isolated/sham > analysis/sham.csv 2> analysis/immediate.csv
python3 -B budget.py
python3 -B tracking.py > analysis/angle.csv
python3 -B readfields.py
python3 -B sham_test.py
