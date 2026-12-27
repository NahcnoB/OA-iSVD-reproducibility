#!/bin/bash
# Run in the copy prepared by native.sh. Timings remain outside this script.
set -euo pipefail
cd "$(dirname "$0")"
test -s "$WAKE"
export WAKE
source work/experiments/env.sh
cd work/experiments/rev4
test -s ../rev2/isolated/core.hpp && test -s usecase/tmp/P1R_sv.bin
echo 'Dense and structured core solvers'
(cd paired && bash run.sh && python3 -B effect.py)
echo 'Simulated wake pressure response at seven prefixes'
(cd pressure && bash run.sh && python3 -B independent.py 2>independent_core.csv)
echo 'Propagation of the temporal Gram defect'
(cd ledger && bash run.sh && python3 -B wake.py >wake.log)
echo 'Stored spectra and energy rank'
(cd monitor && bash replay.sh && python3 -B verify.py --native)
# Populate all the input-prefix references for the supplementary PIV QR control.
mkdir -p ../cross/refs/P
for n in {33..512}; do
  if [[ ! -s ../cross/refs/P/$n.bin ]];then cp monitor/tmp/P/$n.bin ../cross/refs/P/;fi
done
echo 'Checking the additional QR drivers'
(cd qr && bash build.sh && mkdir -p tmp &&
 for q in 4 60; do for k in plain qr monitor; do
   PERIOD=$q ./bench "$k" audit >tmp/"$q$k.csv" 2>tmp/"$q$k.log"
 done; done &&
 python3 -B - <<'END_PY'
import csv
from pathlib import Path
def read(p):
 with open(p) as fp:return list(csv.DictReader(fp))
cols='key j n q emit path probe x u v s top'.split()
def rows(r):return [tuple(x[k]for k in cols)for x in r]
a=read('audit.csv')
for period in ['4','60']:
 for method in ['plain','qr','monitor']:
  old=rows(r for r in a if r['q']==period and r['key']==method)
  assert len(old)==480 and old==rows(read(f'tmp/{period}{method}.csv')),(period,method)
END_PY
)
echo 'Additional diagnostic replay completed.'
