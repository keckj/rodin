#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && -d runs && -d code && "$STORE" == /hoyt/keckj/splash-axis/z7 ]] || exit 1
[[ ! -e "$STORE/SHA256SUMS" ]] || exit 1
case "$1" in
  checkpoint)
    tag=$2
    shift 2
    [[ ! -e "$STORE/$tag.tar.gz" ]]
    tar -cf - out code "$@" | gzip -1 > "$tag.tar.gz"
    tar -dzf "$tag.tar.gz"
    cp "$tag.tar.gz" "$STORE/"
    cmp "$tag.tar.gz" "$STORE/$tag.tar.gz"
    sha256sum "$tag.tar.gz" | tee "$STORE/$tag.sha256"
    ;;
  seal)
    for path in out/z7-*.csv out/z7-force.svg; do cmp "$path" "$STORE/code/${path##*/}"; done
    cd "$STORE"
    find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/SHA256SUMS"
    cp "$Q1/SHA256SUMS" .
    sha256sum --quiet -c SHA256SUMS
    wc -l SHA256SUMS
    sha256sum SHA256SUMS
    ;;
  *) exit 1 ;;
esac
