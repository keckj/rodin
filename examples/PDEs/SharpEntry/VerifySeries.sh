#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Use with Z3.sh or from a bound, separate scratch copy.
set -euo pipefail
python3 -B code/Check.py > logs/check-again
cmp logs/unit logs/check-again
for task in Records Optics Surface Compare; do
  python3 -B "code/$task.py" > "logs/recheck-$task"
done
python3 -B code/Compare.py inverse inverseSide inverseBound controls refine ramp focus witness projection >logs/recheck-inverse
python3 -B code/AuditSeries.py
for path in out/z3-*.csv; do
  [[ $path == out/z3-placement.csv ]] && continue
  cmp "$path" "$Z3/$path"
done
for name in main/4-base-A main/6-base-R focus/5-base-80.05-81.5 focus/6-base-75.85-78; do
  read -ra args < "runs/$name/args" || test "${#args[@]}" -ge 5
  python3 -B code/Series.py "${args[@]}" > logs/replay.csv
  cmp logs/replay.csv "runs/$name/history.csv"
  echo "Matched $name"
done
