#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" ]] || exit 1
[[ $1 == tests || $STORE == /hoyt/keckj/splash-axis/z5 ]] || exit 1
case "$1" in
  tests)
    python3 code/CheckAngle.py > repeat
    cmp repeat "$STORE/logs/test"
    python3 code/WakeReport.py
    python3 code/AngleReport.py entry controls layer band finer tank bath gap confirm
    python3 code/PitchReport.py
    python3 code/VerifyAngle.py
    bash code/Z5Plot.sh
    ;;
  runs)
    [[ ! -e "$STORE/histories.tar.gz" ]]
    cmp runs/pitch/h0.06-0.0125/history.csv /hoyt/keckj/splash-soft/s4/runs/A/A-off-fine/trace.csv
    cmp runs/pitch/h0.06-0.0125/rings.csv /hoyt/keckj/splash-soft/s4/runs/A/A-off-fine/rings.csv
    tar -cf - runs | gzip -1 > histories.tar.gz
    tar -dzf histories.tar.gz
    cp histories.tar.gz "$STORE/"
    cmp histories.tar.gz "$STORE/histories.tar.gz"
    du -h histories.tar.gz
    ;;
  seal)
    [[ -s "$STORE/histories.tar.gz" && ! -e "$STORE/SHA256SUMS" ]]
    for path in out/z5-*.csv out/z5-force.svg; do
      cmp "$path" "$STORE/$path"
      cmp "$path" "$STORE/code/${path##*/}"
    done
    cd "$STORE"
    find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/SHA256SUMS"
    cp "$Q1/SHA256SUMS" .
    sha256sum --quiet -c SHA256SUMS
    wc -l SHA256SUMS
    sha256sum SHA256SUMS
    ;;
  *) exit 1 ;;
esac
