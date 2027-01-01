#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c10 &&
   $PWD == /hoyt/keckj/splash-axis/z6 ]] || exit 1
export Q1=/tmp/$USER-splash-axis-z6-$OAR_JOB_ID STORE=$PWD
export PYTHONPATH=$Q1:$Q1/code PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
p=examples/PETSc/FreeSurface
base=/tmp/$USER-splash-soft-s3-$OAR_JOB_ID
old=/tmp/$USER-splash-axis-$OAR_JOB_ID
if [[ $1 == init ]]; then
  mkdir "$Q1" inputs logs out
  cp ../z2/inputs/placement.py inputs/
  cp "$old"/z4/runs/capPrefix/6-base/history.csv inputs/cap.csv
  for s in W2 W4; do
    cp "../../splash-soft/s3/runs/refine/$s-off-0.0333333-0.005-4/trace.csv" "inputs/$s.csv"
  done
  cp inputs/* "$Q1/"
  mkdir "$Q1"/{out,runs,code}
  cp -a "$base"/{stack,build,src} "$Q1/"
  cp -a "$old"/z2/fmt "$Q1/"
  cp -r ../z5/style "$Q1/"
  cp -a "$Q1/src/$p"/{L1,S2} inputs/
  (cd inputs && sha256sum *.csv L1/{Line.h,Line.cpp,Water.h} S2/Power.h) > logs/inputs.sha256
fi
cp code/*.{py,sh} "$Q1/code/"
for f in code/*.cpp; do if test -f "$f"; then cp "$f" "$Q1/code/"; fi; done
cd "$Q1"
S=$Q1/stack
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$S/petsc-install/lib
case $1 in
  init)
    python3 -c 'import placement; print(placement.slots())' | tee "$STORE/logs/topology"
    ./placement.py python3 code/Paths.py
    cp *.dat "$STORE/inputs/"
    ;;
  build)
    shift
    cd "build/$p"
    flag=CMakeFiles/PowerEntry.dir
    opts=$(sed -n "s|$base|$Q1|g; s/^CXX_.* = //p" "$flag/flags.make")
    for name; do
      "$Q1/placement.py" g++ $opts -I"$Q1/src/$p" -c "$Q1/code/$name.cpp" -o "$Q1/$name.o"
      sed -e "s|$base|$Q1|g" -e "s|$flag/S2/PowerEntry.cpp.o|$Q1/$name.o|" \
          -e "s| -o PowerEntry | -o $Q1/$name.new |" -e "s|$flag/link.d|$Q1/$name.d|" "$flag/link.txt" >"$Q1/$name.link"
      "$Q1/placement.py" bash "$Q1/$name.link"
      mv "$Q1/$name.new" "$Q1/$name"
      ldd "$Q1/$name" >"$STORE/logs/$name.ldd"
      cp "$Q1/$name" "$STORE/"
    done ;;
  batch) shift; exec python3 -u code/Batch.py "$@" ;;
  *) exec ./placement.py "$@" ;;
esac
