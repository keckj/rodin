#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
export MPLCONFIGDIR=$PWD/cache MPLBACKEND=Agg
export PYTHONPATH=$PWD/packages:$PWD/style/examples:$PYTHONPATH
if [[ ! -e packages/ready ]]; then
  cp -r "$STORE/style" .
  mkdir -p packages
  for path in style/wheels/*.whl; do
    python3 -m zipfile -e "$path" packages
  done
  python3 -c 'from plot_style import apply_style; apply_style()'
  touch packages/ready
fi
python3 code/AnglePlot.py
sed -i "s/[[:blank:]]*$//" out/z5-force.svg
