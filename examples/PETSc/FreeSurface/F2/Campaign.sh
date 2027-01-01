#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Replay the exact per-worker sources in a fresh allocation from a sealed copy.
set -euo pipefail
F=src/examples/PETSc/FreeSurface/F2
[[ $PWD == "$Q1" && -f $STORE/MANIFEST.sha256 && -n ${F2_INPUT:-} ]]
[[ ! -e runs/"$F2_INPUT" ]]
exec 9>.replay
flock -n 9
if [[ ! -e .inputs-ready ]]; then
    P=examples/PETSc/FreeSurface
    mkdir -p "build/$P"
    cp "$STORE"/{FoldApproach,FoldExtended,FoldForms,FoldStep} "build/$P/"
    cp "$STORE"/ball{4,6}h.mesh .
    rsync -a "$STORE/src/$P/F1/" "src/$P/F1/"
    ./placement.py tar -xzf "$STORE/stack.tar.gz"
    touch .inputs-ready
fi
python3 "$F/Replay.py" "$F2_INPUT"
