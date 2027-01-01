#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
F=src/examples/PETSc/FreeSurface/F1
./placement.py python3 "$F/Evidence.py" > "$STORE/logs/evidence"
./placement.py build/examples/PETSc/FreeSurface/CreaseCheck > "$STORE/logs/crease"
batch() {
  local name=$1
  echo "Starting $name"
  python3 "$F/Batch.py" "$@" > "$STORE/logs/$name" || {
    tail -40 "$STORE/logs/$name"
    exit 1
  }
  echo "Finished $name"
}
batch controls harmonic,{node,face},{3,6,9},1 piston,face,{3,5},{4,8,16,32} thin,face,3,{3,6,9} \
  fold,{node,face,remap},{1,2},{8,16,32} gate,face,{2,3,4,6},6 sphere,coupled,4,{2,4,6}
batch water dry,{face,remap},{2,4},{1,2,3,6,9} impact,{face,remap,event},{2,4},{1,2,3,6,9} \
  contact,remap,{2,4,6},{8,16,32} layers,{remap,fitted},{2,4,6},{0,1}
batch fitted openings,face,{1,2},{8,16,32,64} boundary,face,{1,2},{8,16,32,64,128} \
  split,{linear,pooled},{1,2},{16,32,64,128,256,512}
batch moving split,{refined,edgeforce,supported},{1,2},{16,32,64,128,256,512,1024} \
  substep,{substep,edgeforce,supported},{1,2},{2,4,8,16,64,256,1024}
