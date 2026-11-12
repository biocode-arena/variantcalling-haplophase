#!/usr/bin/env bash
# Compile the variant caller. Output: bin/vc (inside this directory).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++17 -pthread -Wall -Wno-unused-function -o bin/vc.tmp src/main.cpp
mv -f bin/vc.tmp bin/vc
echo "built $(pwd)/bin/vc"
