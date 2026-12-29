#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Recompute the summaries on a second allocation from terminal files only.
set -euo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-window-$OAR_JOB_ID/recheck
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export D1_STORE=$Q1/check
P=src/examples/PETSc/FreeSurface
A=$PWD/r1
mkdir -p "$Q1"/{out,check,e2,runs,e1}
cp "$P"/D1/{Campaign,Compare,placement}.py "$P"/E1/{Soft,Reduce,Readings}.py "$P"/R1/*.py "$Q1/"
cp "$P"/R1/Miloh.csv "$Q1/"
cp -r "$A"/r1-ref "$Q1/"
cp "$A"/r1-replay.json "$Q1/out/"
cp "$A"/r1-replay.json "$D1_STORE/"
cd "$Q1"
chmod +x placement.py
hostname
grep allowed_list /proc/self/status
python3 placement.py
# The comparator reads original terminal codes and files through this link.
ln -sfn "$A/runs" "$D1_STORE/runs"
./placement.py rsync -a "$A/runs/" runs/
./placement.py rsync -a /hoyt/keckj/splash-braking/e2/runs/ e2/
for folder in N_W{1..4}-frozen-base-01 S_{V2,A,B}-100; do
  cp "/hoyt/keckj/splash-braking/e1/runs/$folder/history.csv" "e1/$folder.csv"
done
./placement.py python3 Reference.py > reference.txt
cp out/r1-reference.csv "$D1_STORE/"
./placement.py python3 Control.py --full --rescue --bits
./placement.py python3 Repeat.py
./placement.py python3 Results.py --final > reduction.txt
./placement.py python3 Score.py > scores.txt
./placement.py python3 Details.py
./placement.py python3 Figure.py
./placement.py python3 Verify.py
for path in out/r1-*; do
  ./placement.py cmp "$path" "$A/${path##*/}"
  echo "Identical $path"
done
