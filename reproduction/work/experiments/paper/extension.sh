#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../env.sh
python3 - <<'PY'
import numpy as np
from pathlib import Path
Path('extension.bin').write_bytes(Path('../cross/inputs/extended.bin').read_bytes())
s=Path('../cross/build/trial.cpp').read_text()
s=s.replace('#include "../perf_scope.hpp"','#include "perf_scope.hpp"')
Path('extended.cpp').write_text(s+Path('extend.cpp').read_text())
PY
sed 's/ trial.cpp / -I.. -I..\/cross\/build extended.cpp /' ../cross/compile.sh |sed 's/-I.. -I../-I..\/cross -I../' >ext_compile.sh
bash ext_compile.sh -DFAIR -o xtest
./xtest > verification/extension.csv
