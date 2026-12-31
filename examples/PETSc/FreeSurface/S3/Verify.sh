#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
action=$1
shift
case "$action" in
  compare)
    for batch in "$@"; do
      base=runs
      if [[ $batch == mesh ]]; then
        base=N6/runs
        cmp N6/ball4h.mesh "$STORE/ball6h.mesh"
      fi
      diff -qr "$base/$batch" "$STORE/runs/$batch"
      for folder in "$base/$batch"/*; do test -s "$folder/result"; done
      cmp "Batch-$batch.py" "$STORE/src/examples/PETSc/FreeSurface/S3/Batch.py"
      echo "$batch matches"
    done
    for f in SoftEntry PowerEntry ball4h.mesh ball6h.mesh; do cmp "$f" "$STORE/$f"; done
    # Poll the same slot locks as the launcher, without signalling any process.
    python3 - <<'PY'
import fcntl
import os
from pathlib import Path
root = Path(os.environ["Q1"])
# The D1 launcher holds the monitor's own physical slot until this check exits.
cpu, = os.sched_getaffinity(0)
locks = [p for p in root.glob("slot-*") if p.name != f"slot-{cpu}"]
print("Verifier CPU", cpu)
for path in locks:
    with path.open() as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
own = []
for p in Path("/proc").glob("[0-9]*/exe"):
    try:
        if p.readlink() in (root/"SoftEntry",root/"PowerEntry"):
            own.append(str(p))
    except OSError:
        pass
print("Free locks checked",len(locks),"active solver executables",own)
assert not own
PY
    ;;
  seal)
    P=examples/PETSc/FreeSurface
    diff -qr analysis/runs "$STORE/runs"
    for f in L1/Water.h S2/Power.h S2/PowerEntry.cpp S1/{SoftEntry.cpp,Material.cpp,Shell.h} E1/SoftMesh.py D1/placement.py; do
      cmp "src/$P/$f" "$STORE/src/$P/$f"
    done
    for f in analysis/report/*; do
      cmp "$f" "$STORE/report/${f##*/}"
      cmp "$f" "$STORE/src/$P/S3/${f##*/}"
    done
    cp "$STORE/src/$P/S3/"s3-*.md "$STORE/report/"
    cp stack.tar.gz "$STORE/"
    cd "$STORE"
    test "$(find runs -name result | wc -l)" -eq 128
    LC_ALL=C find . -type f ! -path './MANIFEST.sha256' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > MANIFEST.sha256
    sha256sum --quiet -c MANIFEST.sha256
    wc -l MANIFEST.sha256
    sha256sum MANIFEST.sha256
    du -sh . ;;
  *) exit 2 ;;
esac
