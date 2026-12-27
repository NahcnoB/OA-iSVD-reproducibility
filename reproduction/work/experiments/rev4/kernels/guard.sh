#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../../env.sh
python3 -B guard.py
cat >safe/test.cpp <<'CPP'
#include "checked.hpp"
int main(){
 if(finite_sample(0.,3.)!=3.)return 2;
 for(double v:{NAN,INFINITY,-INFINITY})for(bool flip:{true,false}){
  try{finite_sample(flip?v:0.,flip?0.:v);return 1;}catch(const std::runtime_error&){}
 }
}
CPP
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -std=c++17 safe/test.cpp -o safe/test && safe/test || exit 1
echo 'Six nonfinite injection checks passed'
MONITOR_INCLUDE=safe bash replay.sh
python3 -B verify.py --native
cmp prefixes.csv ../monitor/prefixes.csv
cmp summary.csv ../monitor/summary.csv
echo 'All monitored spectra, output probes and thresholds matched'
