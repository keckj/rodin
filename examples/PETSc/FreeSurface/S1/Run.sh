#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-soft-$OAR_JOB_ID STORE=$PWD/s1
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs}
cp src/$P/D1/placement.py "$Q1/"
cp src/$P/E1/SoftMesh.py src/$P/QuadraticBall.py src/$P/S1/*.sh "$Q1"/
if [ -e e1-frozen.csv ]; then cp e1-{frozen,accuracy-zones}.csv "$Q1"/; fi
if [ -e V4_rigid_R2223.csv ]; then cp V4_rigid_R2223.csv "$Q1"/; fi
. ./env.sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
case "$1" in
  build)
    hostname
    grep allowed_list /proc/self/status
    df -h /tmp
    rsync -a --exclude third-party src/ "$Q1/src/"
    rsync -a --exclude .git /hoyt/keckj/splash-contact/src/third-party/ "$Q1/src/third-party/"
    cd "$Q1"
    export SLOT_LIMIT=$(python3 -B - <<'PY'
from placement import slots
mem=int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()),max(1,mem//(4*1024**2))))
PY
)
    echo "Build concurrency $SLOT_LIMIT"
    trap 'cp -f configure.log compile.log "$STORE/logs/"' EXIT
    touch compile.log
    ./placement.py cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++ \
      -DCMAKE_CXX_FLAGS=-march=native -DRODIN_INSTALL_RESOURCES=OFF \
      -DRODIN_USE_MPI=ON -DRODIN_USE_OPENMP=ON -DRODIN_USE_KOKKOS=ON \
      -DRODIN_USE_PETSC=ON -DRODIN_BUILD_EXAMPLES=ON -DRODIN_BUILD_UNIT_TESTS=OFF \
      -DRODIN_BUILD_CONVERGENCE_TESTS=OFF -DRODIN_BUILD_MANUFACTURED_TESTS=OFF \
      -DRODIN_WITH_PY=OFF \
      -DCMAKE_PREFIX_PATH="$S/hdf5-install;$S/boost-install;$S/eigen-install;$S/kokkos-install;$PETSC_DIR" \
      -DBoost_ROOT="$S/boost-install" -DHDF5_ROOT="$S/hdf5-install" \
      -DKokkos_DIR="$S/kokkos-install/lib/cmake/Kokkos" \
      -DCMAKE_CXX_COMPILER_LAUNCHER="$Q1/placement.py" \
      -DCMAKE_C_COMPILER_LAUNCHER="$Q1/placement.py" > configure.log 2>&1 || { tail -45 configure.log; exit 1; }
    cmake --build build --target PhaseEntry PETSc_Ball -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    tail -4 compile.log ;;
  checkbuild)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    test -f Original || cp build/$P/PhaseEntry Original
    cp build/$P/PETSc_Ball Dry
    trap 'cp -f checkbuild.log "$STORE/logs/"' EXIT
    test -f ball4h.mesh || ./placement.py env -u LD_LIBRARY_PATH python3 SoftMesh.py
    ./placement.py env -u LD_LIBRARY_PATH python3 QuadraticBall.py a4 4
    ./placement.py cmake -S src -B build > checkbuild.log 2>&1
    cmake --build build --target ShellChecks PhaseEntry -j "$(./placement.py)" >> checkbuild.log 2>&1 || { tail -30 checkbuild.log; exit 1; }
    cp build/$P/{PhaseEntry,ShellChecks} .
    cp Original Dry PhaseEntry ShellChecks *.mesh *.hex "$STORE"
    tail -5 checkbuild.log ;;
  archive) rsync -a src/$P/ "$Q1/src/$P/"; cd "$Q1"; exec ./placement.py bash Archive.sh ;;
  style) rsync -a src/$P/ "$Q1/src/$P/"; cd "$Q1"; ./placement.py bash Style.sh ;;
  compare) cp src/$P/S1/Compare.py "$Q1/"; cd "$Q1"; shift; ./placement.py python3 Compare.py "$@" | tee "$STORE/logs/compare-$1" ;;
  report) cp src/$P/S1/Report.py "$Q1/"; cd "$Q1"; ./placement.py python3 -u Report.py | tee "$STORE/logs/report" ;;
  audit) cp src/$P/S1/Audit.py "$Q1/"; cd "$Q1"; ./placement.py python3 -u Audit.py "$2" | tee "$STORE/report/s1-audit.txt" ;;
  reduce) cp src/$P/S1/Reduce.py "$Q1/"; cd "$Q1"; shift; ./placement.py env -u LD_LIBRARY_PATH python3 -u Reduce.py "$@" | tee "$STORE/logs/reduction" ;;
  modes) cp src/$P/S1/Mode.py "$Q1/"; cd "$Q1"; ./placement.py env -u LD_LIBRARY_PATH python3 Mode.py "$2" | tee "$STORE/logs/mode-$2" ;;
  trace) export S1_TRACE=1; cp src/$P/S1/Batch.py "$Q1/"; cd "$Q1"; shift; exec python3 -Bu Batch.py "$@" ;;
  regrid) export S1_CONTINUE=1 S1_REGRID=1; cp src/$P/S1/Batch.py "$Q1/"; cd "$Q1"; shift; exec python3 -Bu Batch.py "$@" ;;
  continue) export S1_CONTINUE=1; cp src/$P/S1/Batch.py "$Q1/"; cd "$Q1"; shift; exec python3 -Bu Batch.py "$@" ;;
  batch) cp src/$P/S1/Batch.py "$Q1/"; cd "$Q1"; shift; exec python3 -Bu Batch.py "$@" ;;
  wetbuild)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    ./placement.py cmake -S src -B build > refresh.log 2>&1
    cmake --build build --target WetMode -j 1 > wetbuild.log 2>&1 || { tail -20 wetbuild.log; exit 1; }
    cp build/$P/WetMode .
    cp WetMode wetbuild.log "$STORE/" ;;
  rebuild)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    trap 'cp -f rebuild.log "$STORE/logs/rebuild-$2.log"' EXIT
    ./placement.py cmake -S src -B build > refresh.log 2>&1
    cmake --build build --target SoftEntry -j "$(./placement.py)" > rebuild.log 2>&1 || { grep -E 'error:|Error|undefined reference' rebuild.log | head -15 | cut -c1-260; exit 1; }
    if [ "$2" = M6 ]; then
      cmake --build build --target ShellChecks -j "$(./placement.py)" >> rebuild.log 2>&1 || { tail -18 rebuild.log; exit 1; }
      cp build/$P/ShellChecks Check6
      cp Check6 "$STORE/"
    fi
    cp build/$P/SoftEntry "$2"
    cp "$2" "$STORE/"
    tail -5 rebuild.log ;;
  *) cd "$Q1"; exec ./placement.py "$@" ;;
esac
