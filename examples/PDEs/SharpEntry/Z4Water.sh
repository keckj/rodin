#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-z4-water-$OAR_JOB_ID STORE=$PWD/three
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs}
if [[ $1 == init ]]; then
  cp inputs/placement.py "$Q1/"
  cp three/soft.tar.gz "$Q1/"
  cd "$Q1"
  python3 -c "import placement;print(placement.slots())" | tee "$STORE/logs/topology"
  ./placement.py tar -xzf soft.tar.gz -C src
  rsync -a --exclude .git /hoyt/keckj/splash-contact/src/third-party/ src/third-party/
  mkdir -p stack
  rsync -a /hoyt/keckj/rodin-cpu/{hdf5,boost,kokkos,eigen,petsc}-install stack/
  for f in stack/*-install/lib/pkgconfig/*.pc; do sed -i "s|/hoyt/keckj/rodin-cpu|$Q1/stack|g" "$f"; done
else
  cp code/CapWater.cpp "$Q1/src/$P/S2/PowerEntry.cpp"
  cp code/WaterBatch.py "$Q1/"
  cp code/ReplayWater.sh code/CheckWater.sh "$Q1/"
  cd "$Q1"
fi
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
case "$1" in
  init|build)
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
    tail -4 compile.log ;;
  cap|tall)
    cmp "$STORE/src/Power.h" "src/$P/S2/Power.h"
    cmp "$STORE/src/Shell.h" "src/$P/S1/Shell.h"
    # Add only an initial mesh hook. Leave both time evolution and Power.h unchanged.
    sed '/^  class Water;$/a\  void capGeometry(const std::array<Line, 3>\&, std::vector<Node>\&, std::vector<Row>\&, std::vector<Edge>\&, std::vector<Port>\&);
         /Ambient dynamic pressure one dual width/{n;n;a\      capGeometry(axis, m_nodes, m_rows, m_edges, m_ports);
         }' "$STORE/src/Water.h" > "src/$P/L1/Water.h"
    if [[ $1 == tall ]]; then
      # Keep the whole side above still water through the last measured fifth.
      sed -i 's/grid(0, 2.4, h, growth, patch)/grid(0, 9.2, h, growth, patch)/' "src/$P/L1/Water.h"
    fi
    diff -u "$STORE/src/Water.h" "src/$P/L1/Water.h" > "$STORE/logs/$1.patch" || test $? == 1
    test "$(grep -c capGeometry "src/$P/L1/Water.h")" = 2
    trap 'cp -f "$1".log "$STORE/logs/"' EXIT
    cmake --build build --target PowerEntry -j 1 > "$1".log 2>&1 || { tail -30 "$1".log; exit 1; }
    cp build/$P/PowerEntry "$1"
    cp "$1" "$STORE/"
    if [[ $1 == cap ]]; then cp cap CapWater; fi
    ldd "$1" | tee "$STORE/logs/ldd-$1" ;;
  batch) shift; exec python3 -Bu WaterBatch.py "$@" ;;
  *) exec ./placement.py "$@" ;;
esac
