#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c10 &&
   $PWD == /hoyt/keckj/splash-axis/z7 ]] || exit 1
export Q1=/tmp/$USER-splash-axis-z7-$OAR_JOB_ID STORE=$PWD
export PYTHONPATH=$Q1/code:$Q1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
if [[ $1 == init ]]; then
  mkdir "$Q1" inputs logs out
  cp ../z2/inputs/{Reference.txt,Element.txt,placement.py,Element.cpp} ../z2/deps/triangle*.whl inputs/
  cp ../z6/inputs/{cap,W2,W4}.{dat,csv} ../z6/out/z6-s2.csv inputs/
  cp -a ../z5/style .
  cp inputs/* "$Q1/"
  mkdir "$Q1"/{out,runs,code}
fi
cp code/*.{py,sh} "$Q1/code/"
cd "$Q1"
case "$1" in
  init)
    cmp Reference.txt Element.txt
    ./placement.py python3 -m zipfile -e triangle*.whl .
    python3 -c 'import placement;print(placement.slots())' | tee "$STORE/logs/topology"
    ./placement.py python3 -c 'import scipy,numpy,triangle; print(scipy.__version__,numpy.__version__,triangle.__version__)'
    head -3 cap.csv | cut -c1-300
    head -2 W2.csv | cut -c1-500
    ;;
  batch)
    shift
    echo "$$" > "$STORE/logs/$1.pid"
    python3 -Bu code/Batch.py "$@" > "$STORE/logs/$1" 2>&1 || { tail "$STORE/logs/$1"; exit 1; }
    tail -10 "$STORE/logs/$1" ;;
  *) exec ./placement.py "$@" ;;
esac
