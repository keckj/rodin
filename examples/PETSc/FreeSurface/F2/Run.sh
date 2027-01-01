#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
[[ -n $OAR_JOB_ID && $(hostname -s) == kraken-[cf][0-9]* && $PWD == /hoyt/keckj/splash-fold/f2 ]] || exit 1
[[ ! -e MANIFEST.sha256 || $1 == campaign ]] || exit 3
export Q1=/tmp/$USER-splash-fold-f2-$OAR_JOB_ID STORE=$PWD
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs,report}
cd "$Q1"
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
cp "$STORE/src/$P/D1/placement.py" .
if [[ $1 == init ]]; then
  A=/hoyt/keckj/splash-fold/f1
  cp "$A"/{stack.tar.gz,ball4h.mesh,ball6h.mesh} .
  { hostname; grep allowed_list /proc/self/status; free -h; df -h /tmp
    python3 -c "import placement;print(placement.slots())"; } | tee "$STORE/logs/topology"
  ./placement.py tar -xzf stack.tar.gz
  for f in stack/*-install/lib/pkgconfig/*.pc; do sed -i "s|^prefix=.*/stack/|prefix=$S/|g" "$f"; done
fi
case "$1" in
  campaign)
    export F2_INPUT=$2
    rsync -a "$STORE/src/$P/F2/" "src/$P/F2/"
    export FOLD_LIBS="$LD_LIBRARY_PATH"
    exec env -u LD_LIBRARY_PATH bash "src/$P/F2/Campaign.sh" ;;
  batch)
    rsync -a "$STORE/src/$P/F2/" "src/$P/F2/"
    shift
    export FOLD_LIBS="$LD_LIBRARY_PATH"
    exec env -u LD_LIBRARY_PATH python3 -u "src/$P/F2/Batch.py" "$@" ;;
  forms)
    rsync -a "$STORE/src/$P/F2/" "src/$P/F2/"
    cp "$STORE/src/$P/CMakeLists.txt" "src/$P/"
    trap 'cp forms.log "$STORE/logs/"' EXIT
    cmake --build build --target help > forms.log 2>&1
    cmake -S src -B build >> forms.log 2>&1
    cmake --build build --target FoldForms FoldApproach FoldStep FoldExtended -j "$(./placement.py)" >> forms.log 2>&1 || { tail -45 forms.log; exit 1; }
    tail -4 forms.log ;;
  init|build)
    rsync -a "$STORE/src/" src/
    export SLOT_LIMIT=$(python3 -B - <<'PY'
from placement import slots
mem=int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()),max(1,mem//(4*1024**2))))
PY
)
    trap 'cp configure.log compile.log "$STORE/logs/"' EXIT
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
    cmake --build build --target FoldForms FoldApproach FoldStep -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    tail -4 compile.log ;;
  *) rsync -a "$STORE/src/$P/F2/" "src/$P/F2/"
     export FOLD_LIBS="$LD_LIBRARY_PATH"; exec env -u LD_LIBRARY_PATH ./placement.py "$@" ;;
esac
