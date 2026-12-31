#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-soft-s4-$OAR_JOB_ID STORE=$PWD
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs,report}
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
if [[ $1 == init ]]; then
  cp src/$P/D1/placement.py "$Q1/"
  cp /hoyt/keckj/splash-axis/z4/three/stack.tar.gz "$Q1/"
  cd "$Q1"
  { hostname; grep allowed_list /proc/self/status; free -h; df -h /tmp
    python3 -c "import placement;print(placement.slots())"; } | tee "$STORE/logs/topology-$OAR_JOB_ID"
  axis=/hoyt/keckj/splash-axis/z2
  mkdir -p "$STORE/axis"
  cp "$axis"/inputs/{Flow.py,Meridian.py,Element.txt,Check.py} "$axis"/deps/triangle*.whl "$STORE/axis/"
  cp "$STORE"/axis/* .
  ./placement.py python3 -m zipfile -e triangle*.whl .
  ./placement.py tar -xzf stack.tar.gz
  for f in stack/*-install/lib/pkgconfig/*.pc; do sed -i "s|^prefix=.*/stack/|prefix=$S/|g" "$f"; done
else
  cd "$Q1"
fi
case "$1" in
  init|build)
    rsync -a "$STORE/src/" src/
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
    cmake --build build --target PowerEntry -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    cp "build/$P/PowerEntry" Original
    tail -4 compile.log ;;
  probe|loads)
    binary=Loads
    if [[ $1 == probe ]]; then
      binary=Probe
      export WAKE=1
    fi
    rsync -a "$STORE/src/$P/" "src/$P/"
    ./placement.py python3 "src/$P/S4/Instrument.py"
    cmake --build build --target PowerEntry -j 1 > "$1".log 2>&1 || { tail -30 "$1".log; exit 1; }
    cp "build/$P/PowerEntry" "$binary"
    ldd "$binary" > ldd.txt
    cp "$binary" ldd.txt "$STORE/"
    cp "$1".log "$STORE/logs/" ;;
  batch)
    shift
    cp "$STORE/src/$P/S4/Batch.py" "Batch-$1.py"
    cp "$STORE/src/$P/S4/Sharp.py" .
    python3 -Bu "Batch-$1.py" "$@" | tee "$STORE/logs/batch-$1" ;;
  reduce)
    mkdir -p report
    cp "$STORE/src/$P/S4/Reduce.py" .
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Reduce.py | tee report/s4-audit.txt
    cp report/* "$STORE/report/" ;;
  check)
    ./placement.py env -u LD_LIBRARY_PATH python3 -B Check.py | tee "$STORE/logs/unit" ;;
  *) exec ./placement.py "$@" ;;
esac
