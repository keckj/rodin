#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q4" && $Z4 == /hoyt/keckj/splash-axis/z4 ]] || exit 1
case "$1" in
  verify)
    python3 code/VerifyCap.py | tee logs/verify
    mkdir -p independent
    cp out/z4-* independent/
    for action in CapRecords Ringing CapReport ConfirmCap WaterReport; do
      python3 "code/$action.py" > "logs/$action.log"
    done
    bash code/PlotCap.sh
    for f in independent/z4-*; do cmp "$f" "out/${f##*/}"; done
    python3 code/VerifyCap.py | cmp logs/verify -
    echo 'All tables, figure and verification log reproduced.'
    ;;
  runs)
    test ! -e "$Z4/runs/histories.tar.gz"
    test -s logs/verify
    test -s logs/replay
    for path in runs/cap*/*/args; do
      test -e "${path%args}code"
    done
    tar -cf - runs logs | gzip -1 >histories.tar.gz
    tar -dzf histories.tar.gz
    cp histories.tar.gz "$Z4/runs/"
    cmp histories.tar.gz "$Z4/runs/histories.tar.gz"
    du -h histories.tar.gz
    sha256sum histories.tar.gz ;;
  check|seal)
    for path in out/z4-*.csv out/z4-*.svg; do cmp "$path" "$Z4/$path"; done
    diff -qr water "$Z4/three/runs"
    cd "$Z4"
    for path in code/z4-*.md; do cp "$path" out/; done
    for path in code/z4-*; do cmp "$path" "out/${path##*/}"; done
    for path in out/z4-*; do cmp "$path" "code/${path##*/}"; done
    cmp inputs/on.sh code/Z4-on.sh
    cmp three/src/CapWater.cpp code/CapWater.cpp
    find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >"$Q4/SHA256SUMS"
    sha256sum --quiet -c "$Q4/SHA256SUMS"
    if [[ $1 == seal ]]; then
      test ! -e SHA256SUMS
      cp "$Q4/SHA256SUMS" .
      sha256sum --quiet -c SHA256SUMS
    fi
    wc -l "$Q4/SHA256SUMS"
    sha256sum "$Q4/SHA256SUMS" ;;
  *) exit 1 ;;
esac
