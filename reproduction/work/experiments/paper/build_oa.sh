#!/bin/bash
set -eu
cd "$(dirname "$0")"
sed 's/ trial.cpp / -I..\/cross -I..\/cross\/build oa.cpp /' ../cross/compile.sh > oa_compile.sh
bash oa_compile.sh -DFAIR -o oa
