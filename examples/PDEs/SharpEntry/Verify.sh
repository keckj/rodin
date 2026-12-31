#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ -n ${Q2:-} && $PWD == "$Q2" && $OAR_JOB_ID == 2137241 ]] || exit 1
cmp Reference.txt Element.txt
python3 -Bu code/Check.py >unit-again.txt
cmp "$Z2/logs/unit5.txt" unit-again.txt
for task in Reduce Score Diagnostics Audit Figures Published; do
  python3 -Bu code/"$task".py >"$Z2/logs/check-$task.txt"
done
for csv in "$Z2"/out/*.csv "$Z2"/out/*.svg; do
  diff --strip-trailing-cr "code/${csv##*/}" "$csv"
done
for id in radiusA-61-0.025-cylinder retryA-61-0.025-released radiusA-60-0.025-sphere; do
  run=runs/${id%%-*}/$id
  read -ra args < <(cat "$run/args"; echo)
  token=${id#*-}
  RESUME="runs/prefix/prefix-${token%-*}/state-end" python3 -Bu code/Flow.py "${args[@]}" >replay.csv
  cmp "$run/history.csv" replay.csv
  echo "Reproduced $id"
done
