#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eu
mkdir -p format18 formatted
cp /hoyt/keckj/splash-suction/format18/* format18/
ln -sf libLLVM-18.so.1 format18/libLLVM-18.so.18.1
source_dir="$Q1/src/examples/PETSc/FreeSurface/L1"
cp *.h *.cpp "$source_dir/"
export LD_LIBRARY_PATH="$Q1/format18"
cd "$source_dir"
python3 -B "$Q1/src/dev/format_cpp.py" --binary "$Q1/format18/clang-format" -i *.cpp *.h
python3 -B "$Q1/src/dev/style_lint.py" --no-color *.cpp *.h
cp *.h *.cpp "$Q1/formatted/"
cp -r "$Q1/formatted" "$STORE"
