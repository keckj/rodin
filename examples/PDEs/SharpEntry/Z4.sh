#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c10 &&
   $PWD == /hoyt/keckj/splash-axis/z4 ]] || exit 1
export Z4=$PWD Q1=/tmp/$USER-splash-axis-$OAR_JOB_ID
export Q4=$Q1/z4 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q4"/{runs,code,logs,out} runs
cp code/*.py code/*Cap.sh "$Q4/code/"
if [[ $1 == init ]]; then
  cp ../z2/inputs/{Element.txt,Reference.txt,placement.py} ../z2/deps/triangle*.whl inputs/
  cp inputs/* "$Q4/"
fi
cd "$Q4"
export PYTHONPATH=$Q4:$Q4/code
case "$1" in
  init)
    cmp Reference.txt Element.txt
    ./placement.py python3 -m zipfile -e triangle*.whl .
    ./placement.py python3 code/Check.py | tee logs/unit
    python3 -c "import placement;print(placement.slots())" | tee logs/topology ;;
  batch) shift; exec python3 -Bu code/Campaign.py "$@" ;;
  *) exec ./placement.py "$@" ;;
esac
