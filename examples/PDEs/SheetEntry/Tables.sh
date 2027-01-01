#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && -e Element.txt && -d runs && -d out ]]
phases=(trial vertical early weighted match attached pocket recover gate2 linear moving graded opened lip onset gravity retry verify projection)
for phase in "${phases[@]}"; do
  for args in runs/"$phase"/*/args; do
    [[ -s ${args%/*}/code && -s ${args%/*}/seconds ]]
  done
done
cmp Reference.txt Element.txt
python3 code/Check.py > harmonic.log
python3 code/Reduce.py "${phases[@]}" > reduction
python3 code/Start.py > tangent.log
python3 code/Energy.py > audit
python3 code/Cut.py
python3 code/Report.py
bash code/Plot.sh
