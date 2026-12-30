#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Invoke through on.sh on the assigned full node.
set -eo pipefail
[[ -n $OAR_JOB_ID && $(hostname -s) == kraken-[cf][0-9]* && $PWD == /hoyt/keckj/splash-combine ]]
export R1_CAMPAIGN=y1 RODIN_ENTRY_BUDGET=1
export Q1=/tmp/$USER-splash-combine-$OAR_JOB_ID D1_STORE=$PWD/y1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
P=src/examples/PETSc/FreeSurface
case "$1" in
  build|rebuild|reference|check) exec bash "$P/R1/Run.sh" "$@" ;;
esac
source ./env.sh
cp "$P/Y1/"*.py "$Q1/"
cd "$Q1"
case "$1" in
  first|omit|match|refine|free|geometry|shape|recoil|quarter-refine|quarter-free)
    python3 -Bu Matrix.py "$1" 2>&1 | tee "$D1_STORE/logs/$1.txt" ;;
  *) exec ./placement.py env -u LD_LIBRARY_PATH python3 -Bu "$@" ;;
esac
