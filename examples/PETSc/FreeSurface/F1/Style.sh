#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
mkdir -p format18 "$STORE/formatted"
cp /hoyt/keckj/splash-suction/format18/* format18/
ln -sf libLLVM-18.so.1 format18/libLLVM-18.so.18.1
export LD_LIBRARY_PATH="$Q1/format18"
cd "$Q1/src"
files=(examples/PETSc/FreeSurface/F1/*.cpp)
python3 -B dev/format_cpp.py --binary "$Q1/format18/clang-format" -i "${files[@]}"
cp "${files[@]}" "$STORE/formatted/"
python3 -B dev/style_lint.py --no-color "${files[@]}"
