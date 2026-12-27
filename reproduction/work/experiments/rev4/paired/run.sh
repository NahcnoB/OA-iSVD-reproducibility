#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../env.sh
mkdir -p tmp inc
cp ../../rev2/isolated/*.hpp inc/
sed '/inline bool inactive_or_repeated(.*{/a\
    return true;
' ../../rev2/isolated/dense_core.hpp >inc/dense_core.hpp
grep 'return true;' inc/dense_core.hpp | head
sed -e '/string b=.*entry320/i\
  continue;
' -e 's/if(n==start+60)break;/break;/' ../usecase/chientry.cpp >counter.cpp
sed -e '/^cd /d' -e '/^source/d' -e 's@-I../../rev2/isolated@-Iinc@' -e 's@chientry.cpp@counter.cpp@' -e 's/ -o chientry/ -o counter/' -e 's@./chientry > probes.csv@./counter > dummy.log@' ../usecase/chientry.sh >compile.sh
bash compile.sh
