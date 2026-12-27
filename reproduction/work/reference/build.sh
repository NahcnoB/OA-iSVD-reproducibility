#!/bin/bash
set -eu
printf '%s  %s\n' '9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179' '../cyl/flow.bin' | shasum -a 256 -c -
gmp=$(brew --prefix gmp)
mpfr=$(brew --prefix mpfr)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -std=c++17 -ffp-contract=off -Wall -Wno-deprecated-declarations -I"$gmp/include" -I"$mpfr/include" -L"$gmp/lib" -L"$mpfr/lib" reference.cpp -framework Accelerate -lmpfr -lgmp -o reference
nice -n 8 ./reference
