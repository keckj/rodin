#!/bin/bash
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-c[0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-braking-e2-$OAR_JOB_ID D1_STORE=$PWD/e2
source ./env.sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export RODIN_WINDOW_SNAPSHOT=1
ulimit -c 0
example=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs,out} "$D1_STORE"/{logs,runs}
cp src/$example/D1/{placement,Campaign}.py "$Q1/"
cp src/$example/E2/*.py "$Q1/"
chmod +x "$Q1/placement.py"
case "$1" in
  build)
    rsync -a --exclude third-party src/ "$Q1/src/"
    rsync -a --exclude .git /hoyt/keckj/splash-contact/src/third-party/ "$Q1/src/third-party/"
    cd "$Q1"
    export SLOT_LIMIT=$(python3 -B - <<'PY'
from placement import slots
available = int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()), max(1, available // (4 * 1024**2))))
PY
)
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
    touch compile.log
    cmake --build build --target PETSc_Lyu -j "$(./placement.py)" > compile.log 2>&1 &
    build_pid=$!
    while kill -0 "$build_pid" 2>/dev/null; do tail -1 compile.log; sleep 10; done
    cp configure.log compile.log "$D1_STORE/logs/"
    wait "$build_pid" || { tail -45 compile.log; exit 1; }
    cp build/$example/PETSc_Lyu PETSc_Window
    cp PETSc_Window "$D1_STORE/"
    cp /hoyt/keckj/splash-braking/e1/PETSc_Tall PETSc_Baseline
    ;;
  run)
    cd "$Q1"
    exec python3 -Bu Cases.py
    ;;
  audit)
    cd "$Q1"
    exec ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Audit.py
    ;;
  *) exit 2 ;;
esac
