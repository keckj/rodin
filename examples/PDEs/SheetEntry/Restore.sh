#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Use from the archive root on an allocated compute node.
set -euo pipefail
[[ -n ${OAR_JOB_ID:-} && $(hostname -s) =~ ^kraken-c[0-9]+$ && -f inputs/placement.py ]] || exit 1
export STORE=$PWD
Q1=$(mktemp -d "/tmp/$USER-z7-check.XXXXXX")
export Q1
echo "Restoring in $Q1"
cp inputs/placement.py "$Q1/"
"$Q1/placement.py" bash -eu <<'RESTORE'
cd "$Q1"
export PYTHONPATH=$Q1/code:$Q1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cp "$STORE"/{histories.tar.gz,histories.sha256,inputs/*} .
cp -r "$STORE/style" .
sha256sum --quiet -c histories.sha256
tar -xzf histories.tar.gz
python3 -m zipfile -e triangle*.whl .
mv out original
mkdir out
bash code/Tables.sh
for f in original/z7-*.csv original/z7-force.svg; do
  cmp "$f" "out/${f##*/}"
  cmp "$f" "$STORE/out/${f##*/}"
done
mkdir -p runs/repeat/base
cd runs/repeat/base
read -r -a args < ../../opened/base/args
PYTHONPATH="$Q1/runs/opened/src:$Q1" python3 ../../opened/src/Sheet.py "${args[@]}" > history.csv
cmp history.csv ../../opened/base/history.csv
echo "The tables, figure and released E1 repeat agree byte for byte."
RESTORE
