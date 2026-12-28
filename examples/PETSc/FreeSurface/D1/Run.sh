#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
case "${OAR_JOB_ID:-}:$(hostname -s)" in 2134948:kraken-c58|2134948:kraken-c4|2134948:kraken-c10|2134948:kraken-c11|2134940:kraken-c1) ;; *) exit 1 ;; esac
test "$PWD" = /hoyt/keckj/splash-datasets
export Q1=/tmp/$USER-splash-datasets-$OAR_JOB_ID
export D1_STORE=$PWD/d1
export D1_BUILD=$D1_STORE/$(hostname -s)
mkdir -p "$D1_BUILD/logs"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,data,build,runs} "$D1_STORE"/{logs,runs}
cp src/$P/D1/*.py "$Q1/"
chmod +x "$Q1/placement.py"
. ./env.sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -c 0
case "$1" in
  rebuild)
    version=$2
    shift 2
    for file in "$@"; do cp "src/$P/$file" "$Q1/src/$P/"; done
    cd "$Q1"
    cmake --build build --target PETSc_Lyu -j 8 > "$version.log" 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 "$version.log"; sleep 6; done
    cp "$version.log" "$D1_BUILD/logs/"
    wait "$pid" || { tail -22 "$version.log";exit 1; }
    cp "build/$P/PETSc_Lyu" "$version"
    cp "$version" "$D1_BUILD/"
    ;;
  build)
    hostname
    grep allowed_list /proc/self/status
    df -h /tmp
    ref=/hoyt/keckj/splash-suction
    cat "$ref/q6-init.sh" "$ref/qa-config.sh"
    rsync -a --exclude third-party --delete src/ "$Q1/src/"
    for tree in "$ref/src/third-party" /hoyt/keckj/splash-contact/src/third-party "$PWD/src/third-party"; do
      if test -f "$tree/mmg/CMakeLists.txt" && test -f "$tree/termcolor/CMakeLists.txt"; then
        echo "Using $tree"
        rsync -a --exclude .git "$tree/" "$Q1/src/third-party/"
        break
      fi
    done
    test -f "$Q1/src/third-party/mmg/CMakeLists.txt"
    cd "$Q1"
    export SLOT_LIMIT=$(python3 -B - <<'PY'
from placement import slots
from collections import Counter
mem=int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()),max(1,mem//(4*1024**2))))
PY
)
    echo "Build concurrency $SLOT_LIMIT"
    trap 'cp -f configure.log compile.log "$D1_BUILD/logs/"' EXIT
    touch compile.log
    cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++ \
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
    cmake --build build --target PETSc_Lyu PETSc_Hurd -j "$SLOT_LIMIT" > compile.log 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 compile.log | cut -c1-160; sleep 10; done
    wait "$pid" || { grep -E "error:|Error|undefined reference" compile.log | head -15 | cut -c1-260; exit 1; }
    cp build/$P/PETSc_{Hurd,Lyu} "$D1_BUILD/"
    cp build/$P/PETSc_{Hurd,Lyu} .
    ./placement.py ./PETSc_Hurd
    ;;
  compare|report)
    cd "$Q1"
    if test "$1" = report; then
      ./placement.py env -u LD_LIBRARY_PATH python3 -B Compare.py > "$D1_STORE/logs/reduction.log"
      ./placement.py env -u LD_LIBRARY_PATH python3 -B Audit.py
      exec ./placement.py env -u LD_LIBRARY_PATH python3 -B Figures.py
    fi
    shift
    exec ./placement.py env -u LD_LIBRARY_PATH python3 -B Compare.py "$@"
    ;;
  *)
    cd "$Q1"
    exec python3 -B Campaign.py "$@"
    ;;
esac
