#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Launch on a reserved Kraken CPU node from the archive root.
set -euo pipefail
[[ -n ${OAR_JOB_ID:-} && $(hostname -s) =~ ^kraken-c[0-9]+$ && -f inputs/placement.py ]] || exit 1
export STORE=$PWD
Q1=$(mktemp -d "/tmp/$USER-z6-replay.XXXXXX")
export Q1
echo "Restoring in $Q1"
cp inputs/placement.py "$Q1/"
"$Q1/placement.py" bash -eu <<'RESTORE'
cd "$Q1"
cp -r "$STORE/code" .
cp "$STORE"/{Water,Replay,histories.tar.gz,runtime.tar.gz,inputs/*.csv} .
for file in histories runtime; do
  cmp "$file.tar.gz" "$STORE/$file.tar.gz"
  tar -xzf "$file.tar.gz"
done
bash code/Archive.sh tests
OMP_PROC_BIND=true bash code/Archive.sh repeat
for f in out/z6-*.csv out/z6-force.svg; do cmp "$f" "$STORE/$f"; done
echo "All archived tables, the figure and both repeats match."
RESTORE
