#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && $STORE == /hoyt/keckj/splash-fold/f2 && ! -e $STORE/MANIFEST.sha256 ]]
P=examples/PETSc/FreeSurface
F=$P/F2
python3 - <<'PY'
import os,fcntl
from pathlib import Path
cpu, = os.sched_getaffinity(0)
locks = [p for p in Path.cwd().glob("slot-*") if p.name!=f"slot-{cpu}"]
for path in locks:
    with path.open() as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
active = []
own = {os.getpid(),os.getppid()}
for p in Path("/proc").glob("[0-9]*/cwd"):
    try:
        if int(p.parent.name) not in own and p.resolve(strict=True).is_relative_to(Path.cwd()):
            active.append(str(p))
    except OSError:
        pass
print("Other locks checked",len(locks),"active scratch workers",active)
assert not active
PY
cp report/f2-placement.csv "$STORE/report/"
diff -qr runs "$STORE/runs"
diff -qr "src/$F" "$STORE/src/$F"
for f in Step.cpp Approach.cpp; do cmp "src/$F/$f" "$STORE/formatted/$f"; done
for f in report/f2-*; do cmp "$f" "src/$F/${f##*/}"; done
cp "src/$F"/f2-* "$STORE/report/"
cp stack.tar.gz ball{4,6}h.mesh "$STORE/"
cp "build/$P"/{FoldForms,FoldApproach,FoldExtended,FoldStep} "$STORE/"
mkdir -p "$STORE/saved"
rsync -a saved/ "$STORE/saved/"
diff -qr saved "$STORE/saved"
cd "$STORE"
find . -type f ! -path ./MANIFEST.sha256 -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/f2-manifest"
sha256sum --quiet -c "$Q1/f2-manifest"
cp "$Q1/f2-manifest" MANIFEST.sha256
wc -l MANIFEST.sha256
sha256sum MANIFEST.sha256
