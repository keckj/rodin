#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-soft-s2-$OAR_JOB_ID STORE=$PWD/s2
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs}
cp src/$P/D1/placement.py "$Q1/"
cp src/$P/S2/*.sh "$Q1"/
for f in src/$P/S2/*.py; do if [ -e "$f" ]; then cp "$f" "$Q1/"; fi; done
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
    cmake --build build --target PhaseEntry -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    tail -4 compile.log ;;
  rebuild)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    trap 'cp -f rebuild.log "$STORE/logs/rebuild-$2.log"' EXIT
    ./placement.py cmake -S src -B build > refresh.log 2>&1
    cmake --build build --target PowerEntry -j "$(./placement.py)" > rebuild.log 2>&1 || { grep -E 'error:|Error|undefined reference' rebuild.log | head -15 | cut -c1-260; exit 1; }
    cp build/$P/PowerEntry "$2"
    cp "$2" "$STORE/"
    tail -5 rebuild.log ;;
  solid)
    rsync -a src/$P/ "$Q1/src/$P/"
    cp "$PWD/s1/ball4h.mesh" "$Q1/"
    cd "$Q1"
    trap 'cp -f solid.log "$STORE/logs/solid-$2.log"' EXIT
    ./placement.py cmake -S src -B build > refresh.log 2>&1
    free=$(python3 -B - <<'PY'
import fcntl
from placement import slots
free=0
for node,cpu in slots():
    with open(f"slot-{cpu}","a") as f:
        try:
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
            free+=1
        except BlockingIOError:
            pass
print(free)
PY
)
    echo "Free compiler slots $free"
    test "$free" -ge 1
    cmake --build build --target SoftEntry -j "$free" > solid.log 2>&1 || { tail -30 solid.log; exit 1; }
    cp build/$P/SoftEntry "$2"
    cp "$2" ball4h.mesh "$STORE/"
    tail -4 solid.log ;;
  style) rsync -a src/$P/ "$Q1/src/$P/"; cd "$Q1"; ./placement.py bash Style.sh | tee "$STORE/logs/style" ;;
  crease)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    ./placement.py cmake -S src -B build > refresh.log 2>&1
    cmake --build build --target CreaseCheck -j 1 > crease.log 2>&1 || { tail -30 crease.log; exit 1; }
    cp build/$P/CreaseCheck .
    cp CreaseCheck "$STORE/"
    mkdir -p "$STORE/report"
    ./placement.py ./CreaseCheck | tee "$STORE/report/s2-crease.csv" ;;
  stage) hostname; grep allowed_list /proc/self/status; cp "$STORE/$2" "$Q1/"; cd "$Q1"; ./placement.py python3 -c 'from placement import slots; print(slots())' ;;
  import)
    test ! -e "$Q1/runs/$2"
    cp -r "$STORE/runs/$2" "$Q1/runs/" ;;
  verify)
    cd "$Q1"
    shift
    for name in "$@"; do
      ./placement.py diff -qr "runs/$name" "$STORE/runs/$name"
      echo "Compared $name"
    done ;;
  archive)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    exec ./placement.py bash Archive.sh ;;
  review)
    cp "$STORE/../s1/runs/S6/V2-0.1-25/trace.csv" "$Q1/fold.csv"
    cd "$Q1"
    ./placement.py python3 -u Review.py | tee "$STORE/report/s2-review.txt" ;;
  batch) shift; cd "$Q1"; exec python3 -Bu Batch.py "$@" ;;
  audit) shift; cd "$Q1"; ./placement.py python3 -u Audit.py "$@" | tee "$STORE/report/s2-audit.txt" ;;
  reduce) shift; cd "$Q1"; ./placement.py env -u LD_LIBRARY_PATH python3 -u Reduce.py "$@" | tee "$STORE/logs/reduce-$1" ;;
  *) cd "$Q1"; exec ./placement.py "$@" ;;
esac
