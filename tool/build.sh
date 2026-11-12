#!/bin/bash
# Builds the HapSieve binary inside this directory (C++17, no external dependencies).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
CXX="${CXX:-g++}"
# libstdc++/libgcc are linked statically so the binary does not depend on the compiler's runtime path
if ! "$CXX" -O3 -std=c++17 -pthread -static-libstdc++ -static-libgcc -o bin/hapsieve src/hapsieve.cpp 2>/dev/null; then
  "$CXX" -O3 -std=c++17 -pthread -o bin/hapsieve src/hapsieve.cpp
fi
