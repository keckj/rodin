#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && $STORE == /hoyt/keckj/splash-fold/f1 && ! -e $STORE/MANIFEST.sha256 ]]
P=examples/PETSc/FreeSurface
F=$P/F1
diff -qr runs "$STORE/runs"
diff -qr "src/$F" "$STORE/src/$F"
for f in Forms.cpp Response.cpp; do cmp "src/$F/$f" "$STORE/formatted/$f"; done
for f in report/f1-*; do cmp "$f" "src/$F/${f##*/}"; done
cp "src/$F"/f1-* "$STORE/report/"
cp stack.tar.gz ball{4,6}h.mesh "$STORE/"
cp MANIFEST.sha256 "$STORE/S3.sha256"
cp "build/$P"/{CreaseCheck,FoldForms,FoldResponse} "$STORE/"
cp -r saved "$STORE/"
python3 - <<'PY'
import fcntl
import os
from pathlib import Path
cpu, = os.sched_getaffinity(0)
locks = [p for p in Path.cwd().glob("slot-*") if p.name!=f"slot-{cpu}"]
for path in locks:
    with path.open() as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
active = []
for p in Path("/proc").glob("[0-9]*/exe"):
    try:
        if p.readlink().is_relative_to(Path.cwd()):
            active.append(str(p))
    except OSError:
        pass
print("Other locks checked",len(locks),"active scratch executables",active)
assert not active
PY
cd "$STORE"
find . -type f ! -path ./MANIFEST.sha256 -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/f1-manifest"
cp "$Q1/f1-manifest" MANIFEST.sha256
sha256sum --quiet -c MANIFEST.sha256
wc -l MANIFEST.sha256
sha256sum MANIFEST.sha256
