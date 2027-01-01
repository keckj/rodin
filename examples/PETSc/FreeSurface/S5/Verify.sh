#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
P=examples/PETSc/FreeSurface
case "$1" in
  compare)
    for n in 4 6 8; do
      cmp "ball${n}h.mesh" "$STORE/ball${n}h.mesh"
      cmp "ball${n}h.mesh" "N$n/ball4h.mesh"
    done
    cmp SoftEntry "$STORE/SoftEntry"
    for folder in N*/runs/*/*; do
      test -s "$folder/result"
      batch=$(basename "$(dirname "$folder")")
      last=runs
      if grep -q '^-15 ' "$folder/result"; then last=interrupted; fi
      diff -qr "$folder" "$STORE/$last/$batch/${folder##*/}"
      echo "$folder $last matches"
    done
    mkdir -p "$STORE/inputs/$OAR_JOB_ID"
    cp Batch-*.py placement.py "$STORE/inputs/$OAR_JOB_ID/"
    if [[ -d build/examples ]]; then
      cp src/$P/{L1/Water.h,S2/Power.h} "$STORE/inputs/$OAR_JOB_ID/"
    fi
    python3 - <<'PY'
import os, fcntl
from pathlib import Path
import json
root = Path.cwd()
cpu, = os.sched_getaffinity(0)
locks = [p for p in root.glob('slot-*') if p.name != f'slot-{cpu}']
for p in locks:
    with p.open() as stream:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
for meta in root.glob('N*/runs/*/*/meta.json'):
    data = json.loads(meta.read_text())
    assert (meta.parent/'result').exists()
    assert (Path('/proc')/str(data['pid'])/'exe').resolve() != root/'SoftEntry'
print('All',len(locks),'other slots free. No listed solver PID still runs the executable.')
PY
    ;;
  seal)
    cmp SoftEntry "$STORE/SoftEntry"
    diff -qr analysis/runs "$STORE/runs"
    if [[ -d interrupted ]]; then diff -qr analysis/interrupted "$STORE/interrupted"; fi
    cp stack.tar.gz "$STORE/"
    for f in analysis/report/*; do
      cmp "$f" "$STORE/report/${f##*/}"
      cmp "$f" "$STORE/src/$P/S5/${f##*/}"
    done
    cp "$STORE/src/$P/S5/"s5-*.md "$STORE/report/"
    # Read-only verification of the on-disk archive. Write the manifest in /tmp.
    cd "$STORE"
    test ! -f MANIFEST.sha256
    LC_ALL=C find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/manifest"
    cp "$Q1/manifest" MANIFEST.sha256
    sha256sum --quiet -c MANIFEST.sha256
    wc -l MANIFEST.sha256
    sha256sum MANIFEST.sha256
    du -sh . ;;
  *) exit 2 ;;
esac
