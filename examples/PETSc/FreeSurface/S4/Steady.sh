#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
export Q1=/tmp/$USER-splash-soft-s4-$OAR_JOB_ID STORE=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1/steady" "$STORE/steady"
cd "$Q1/steady"
mkdir "$1"
cd "$1"
cp "$STORE"/src/examples/PETSc/FreeSurface/S4/Steady.py .
cp "$Q1/Element.txt" .
export PYTHONPATH=$Q1
echo "$@" > args
export COMPILE_OFFSET=$(python3 -B - <<'PY'
from placement import slots
from pathlib import Path
import json
busy = set()
for path in Path('../../runs/sharp').glob('*/meta.json'):
    meta = json.loads(path.read_text())
    if (Path('/proc')/str(meta['pid'])/'cwd').resolve() == path.resolve().parent:
        busy.add(meta['cpu'])
print(max([0]+[i+1 for i,(_,cpu) in enumerate(slots()) if cpu in busy]))
PY
)
set +e
"$Q1/placement.py" python3 -Bu Steady.py "${@:2}" >trace.csv 2>log &
pid=$!
echo "$pid" > pid
while [[ -r /proc/$pid/status ]]; do
  if grep -q '^Name:.*python3' /proc/$pid/status; then
    cat /proc/$pid/stat >> samples
    grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/$pid/status >> samples
    grep 'anon=' /proc/$pid/numa_maps >> samples
    wc -l trace.csv >> samples
  fi
  sleep .2
done
wait "$pid"
echo $? > result
set -e
cp -a . "$STORE/steady/$1"
tail -4 trace.csv
tail -6 log
