#!/bin/bash
# Work in a fresh extracted copy. Files are generated and audited in place.
set -euo pipefail
cd "$(dirname "$0")"
test -s "$PIV" && test -s "$WAKE"
case "$PIV:$WAKE" in /*:/*) ;; *) echo 'Use absolute paths' >&2; exit 2;; esac
export PIV WAKE
source work/experiments/env.sh
base=work/experiments
echo 'Preparing public data'
(cd "$base/paper" && python3 -B prepare_inputs.py "$PIV" "$WAKE" ../../vortex/recorded/vortex_261222.bin)
(cd "$base/rev3" && python3 -B data/prepare.py "$PIV" && cp ../../vortex/recorded/vortex_261227.bin data/V.bin)
(cd "$base/rev4/post" && grep -E 'data/(P|V)\.bin$' verification/pre.sha256 | shasum -a 256 -c -)
echo 'Checking the conversion at 320 and the earlier conversion experiments'
(cd "$base/rev3" && bash independent/entry320/reproduce.sh)
(cd "$base/rev2" && mkdir -p isolated && cp ../cross/build/*.hpp ../cross/perf_scope.hpp isolated/ &&
 sed 's/const Vec\&p=a;/const Vec\&p=a;seen_p=p;/' ../cross/build/core.hpp > isolated/core.hpp)
(cd "$base/rev4/usecase" && bash chientry.sh && python3 -B chientry.py)
echo 'Reconstructing velocity factors and downstream diagnostics'
(cd "$base/diagnostics" && bash replay.sh)
(cd "$base/rev4" && python3 -B margin.py)
(cd "$base/rev4/usecase" && for f in downstream mapcheck sharp prefixes; do python3 -B "$f.py"; done)
echo 'Post-output correction, accuracy only'
(cd "$base/rev4/post" && bash tests/build.sh -DFAIR -o tests/run && tests/run audit 2>verification/audit_counters.log && python3 -B tests/precheck.py && python3 -B tests/accuracy.py && bash sign/run.sh && bash precision/run.sh)
echo 'Additional native replay completed. Use compare_native.py to compare with a clean copy.'

