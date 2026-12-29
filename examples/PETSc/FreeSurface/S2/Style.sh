#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eu
mkdir -p format18 "$STORE/formatted"/{L1,S1,S2}
cp /hoyt/keckj/splash-suction/format18/* format18/
ln -sf libLLVM-18.so.1 format18/libLLVM-18.so.18.1
export LD_LIBRARY_PATH="$Q1/format18"
cd "$Q1/src/examples/PETSc/FreeSurface"
files=(L1/Water.h S1/SoftEntry.cpp S2/*.cpp S2/*.h)
python3 -B "$Q1/src/dev/format_cpp.py" --binary "$Q1/format18/clang-format" -i "${files[@]}"
cp S1/SoftEntry.cpp "$STORE/formatted/S1/"
cp L1/Water.h "$STORE/formatted/L1/"
cp S2/*.{cpp,h} "$STORE/formatted/S2/"
python3 -B "$Q1/src/dev/style_lint.py" --no-color "${files[@]}"
