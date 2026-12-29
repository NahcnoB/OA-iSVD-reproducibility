#!/bin/bash
set -eu
export HOMEBREW_NO_AUTO_UPDATE=1
gmp=$(brew --prefix gmp)
mpfr=$(brew --prefix mpfr)
clang++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -std=c++17 -ffp-contract=off -Wall -I"$gmp/include" -I"$mpfr/include" -L"$gmp/lib" -L"$mpfr/lib" "$(dirname "$0")/spectrum.cpp" -lmpfr -lgmp -o "$1"
