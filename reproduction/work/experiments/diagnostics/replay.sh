#!/bin/bash
# Run from a separate, populated copy of the archive as described in README.md.
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
bash field/run.sh
(
 cd field
 for name in gram gram_all; do
  clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -std=c++17 -O3 -ffp-contract=off "$name.cpp" -o "$name"
  ./"$name"
 done
)
python3 -B field/analysis.py >field/results.log
python3 -B projector.py >projector.log
mkdir -p cross/data
python3 -B - <<'PY'
import numpy as np
for c in 'PV':
 a=np.fromfile('../rev3/data/'+c+'.bin','<f8').reshape(512,-1)
 a[:,:a.shape[1]//2].tofile('cross/data/'+c+'.bin')
PY
bash cross/extract.sh 2>cross/extract.log
python3 -B cross/metrics.py >cross/metrics.log
python3 -B cross/driver.py >cross/driver.log
(cd cfd && bash run.sh && python3 -B diagnostics.py >full.log && python3 -B check.py >check.log)
python3 -B independent/retained.py >independent/retained.log
python3 -B prepare_plots.py >plate_data.log
python3 -B phasecheck.py >phase.log
cp plate_data/*.npz ../rev4/plots/
