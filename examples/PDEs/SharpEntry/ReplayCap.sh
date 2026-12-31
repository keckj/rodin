#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
python3 code/Check.py > unit.out
cmp logs/unit unit.out
echo 'Unit checks match'
for pair in capMain/4-base capMain/6-base capTail/6-finer capLongest/6-finer; do
  run="runs/$pair"
  read -ra args < <(cat "$run/args"; echo)
  status=0
  python3 -Bu "${run%/*}/src/Cap.py" "${args[@]}" > replay.csv 2> replay.log || status=$?
  test "$status" = "$(cat "$run/code")"
  cmp replay.csv "$run/history.csv"
  cmp replay.log "$run/log"
  echo "$pair matches, status $status"
done
