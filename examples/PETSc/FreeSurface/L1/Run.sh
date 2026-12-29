#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-levelset-$OAR_JOB_ID STORE=$PWD/l1
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs}
cp src/$P/D1/placement.py "$Q1/"
cp src/$P/L1/*.{cpp,h,py,sh} "$Q1"/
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
    cmake --build build --target PhaseEntry -j "$(./placement.py)" > rebuild.log 2>&1 || { grep -E 'error:|Error|undefined reference' rebuild.log | head -15 | cut -c1-260; exit 1; }
    cp build/$P/PhaseEntry "$2"
    cp "$2" "$STORE/"
    tail -5 rebuild.log ;;
  stage)
    test "$(cat "$STORE/runs/$3/program")" = "$2"
    cp "$STORE/$2" "$Q1/"
    mkdir -p "$Q1/src/$P/L1"
    cp -a "$STORE/runs/$3/source/." "$Q1/src/$P/L1/"
    cd "$Q1"
    hostname
    grep allowed_list /proc/self/status
    ./placement.py ldd "$2" ;;
  collect)
    shift
    for batch in "$@"; do
      test ! -d "$Q1/runs/$batch"
      cp -a "$STORE/runs/$batch" "$Q1/runs/"
    done ;;
  frozen)
    cd "$Q1"
    mkdir -p frozen
    for path in /hoyt/keckj/splash-braking/e1/runs/N_W[1-7]-frozen-base-01; do
      mkdir -p "frozen/${path##*/}"
      cp "$path"/{cuts,history}.csv "frozen/${path##*/}/"
    done
    head -2 frozen/N_W7-frozen-base-01/{cuts,history}.csv ;;
  group) shift; cd "$Q1"; exec python3 -Bu Group.py "$@" ;;
  spread)
    cd "$Q1"
    export CHECK_AFFINITY=$(python3 -B -c 'from placement import slots; print(slots())')
    shift
    ./placement.py python3 Spread.py "$@" | tee -a "$STORE/logs/spread-$1"
    ;;
  audit)
    cd "$Q1"
    export CHECK_AFFINITY=$(python3 -B -c 'from placement import slots; print(slots())')
    exec ./placement.py python3 -B Audit.py ;;
  *) cd "$Q1"; exec ./placement.py "$@" ;;
esac

