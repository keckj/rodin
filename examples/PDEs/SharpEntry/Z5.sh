#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c10 &&
   $PWD == /hoyt/keckj/splash-axis/z5 ]] || exit 1
export Q1=/tmp/$USER-splash-axis-z5-$OAR_JOB_ID STORE=$PWD
export PYTHONPATH=$Q1:$Q1/code PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
if [[ $1 == init ]]; then
  mkdir "$Q1" inputs logs out
  S=/hoyt/keckj/splash-soft/s4
  cp ../z2/inputs/{Reference.txt,Element.txt,placement.py,V*_rigid_R2223.csv} ../z2/deps/triangle*.whl inputs/
  cp "$S"/inputs/stack.tar.gz "$S"/Loads "$S"/report/s4-table.csv "$S"/src/examples/PETSc/FreeSurface/S4/Steady.py inputs/
  cp "$S/runs/A/A-off-fine/input" inputs/s4-input
  cp inputs/* "$Q1/"
  mkdir "$Q1"/{out,runs,code}
fi
cp code/*.py code/Z5*.sh code/z3-records.csv code/z3-table.csv "$Q1/code/"
cd "$Q1"
case "$1" in
  init)
    cmp Reference.txt Element.txt
    ./placement.py python3 -m zipfile -e triangle*.whl .
    python3 -c 'import placement;print(placement.slots())' | tee "$STORE/logs/topology"
    ./placement.py tar -xzf stack.tar.gz
    ;;
  batch)
    shift
    echo "$$" > "$STORE/logs/$1.pid"
    python3 -Bu code/AngleBatch.py "$@" > "$STORE/logs/$1" 2>&1
    tail -3 "$STORE/logs/$1"
    ;;
  *) ./placement.py "$@" ;;
esac
