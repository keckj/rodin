#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && -e CapWater && -e tall ]] || exit 1
cmp CapWater "$STORE/CapWater"
cmp tall "$STORE/tall"
cmp soft.tar.gz "$STORE/soft.tar.gz"
diff -qr runs "$STORE/runs"
P=examples/PETSc/FreeSurface
cmp "src/$P/S2/Power.h" "$STORE/src/Power.h"
cmp "src/$P/S1/Shell.h" "$STORE/src/Shell.h"
cmp "src/$P/S2/PowerEntry.cpp" "$STORE/src/CapWater.cpp"
python3 - <<'PY'
from pathlib import Path
import os
for group, expected in (("vertical",64),("drops",64),("tall",32),("separate",16),("tallTransfer",8),("outer",16)):
    items=sorted(Path("runs",group).glob("*/result"))
    assert len(items)==expected
    for file in items:
        path=file.parent
        code=file.read_text().split()[0]
        if group=="drops":
            assert code=="-11"
        else:
            assert code=="0"
            assert (path/"trace.csv").stat().st_size>10000
        pid=int((path/"pid").read_text())
        assert not Path("/proc",str(pid)).exists(),pid
    print(group,len(items),"finished and copied, no worker PID remains")
for name in Path("replay.log").read_text().splitlines():
    arg=name.split()[-1]
    if arg.isdecimal():
        assert not Path("/proc",arg).exists()
print("Replay processes finished")
PY
sha256sum CapWater tall soft.tar.gz
