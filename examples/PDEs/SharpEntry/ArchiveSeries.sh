#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q3" && $Z3 == /hoyt/keckj/splash-axis/z3 ]] || exit 1
case "$1" in
  runs)
    [[ ! -e $Z3/runs/histories.tar.gz ]] || exit 1
    # Compare every archived regular file with its scratch original.
    tar -cf - runs logs | gzip -1 >histories.tar.gz
    tar -dzf histories.tar.gz
    cp histories.tar.gz "$Z3/runs/"
    cmp histories.tar.gz "$Z3/runs/histories.tar.gz"
    du -h histories.tar.gz
    ;;
  seal)
    for path in out/z3-*.csv out/z3-*.svg; do cmp "$path" "$Z3/$path"; done
    cd "$Z3"
    for path in code/z3-*; do cmp "$path" "out/${path##*/}"; done
    find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >"$Q3/SHA256SUMS"
    cp "$Q3/SHA256SUMS" .
    sha256sum --quiet -c SHA256SUMS
    wc -l SHA256SUMS
    sha256sum SHA256SUMS
    ;;
  *) exit 1 ;;
esac
