#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && -e CapWater && -e tall ]] || exit 1
export OMP_PROC_BIND=true
mkdir -p replay
for pair in vertical/h0.125us25-off-6 vertical/h0.1us50-vent-4 tall/h0.125us25-bound-4; do
  run="$Q1/runs/$pair"
  cd "$Q1/replay"
  binary=$(cat "$run/command")
  [[ $binary == "$Q1/CapWater" || $binary == "$Q1/tall" ]] || exit 1
  "$binary" < "$run/input" > log 2>&1 &
  pid=$!
  echo "$pair $pid"
  wait "$pid"
  cmp trace.csv "$run/trace.csv"
  cmp log "$run/log"
  echo "$pair matched"
done
