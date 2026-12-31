#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-soft-s3-$OAR_JOB_ID STORE=$PWD
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs,report}
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
if [[ $1 == init || $1 == stage ]]; then
  cp src/$P/D1/placement.py "$Q1/"
  cp ../s1/ball{4,8}h.mesh "$Q1/"
  cp /hoyt/keckj/splash-axis/z4/three/stack.tar.gz "$Q1/"
  cd "$Q1"
  { hostname; grep allowed_list /proc/self/status; free -h; df -h /tmp
    python3 -c "import placement;print(placement.slots())"; } | tee "$STORE/logs/topology-$OAR_JOB_ID"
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
    cmake --build build --target PowerEntry SoftEntry -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    tail -4 compile.log ;;
  rebuild)
    rsync -a "$STORE/src/$P/" "src/$P/"
    touch src/$P/{L1/Water.h,S1/SoftEntry.cpp,S2/Power.h}
    trap 'cp -f rebuild.log "$STORE/logs/"' EXIT
    cmake --build build --target PowerEntry SoftEntry -j "$(./placement.py)" > rebuild.log 2>&1 || { tail -30 rebuild.log; exit 1; }
    for binary in PowerEntry SoftEntry; do
      if [[ $binary == PowerEntry && -f $binary ]]; then
        cmp "$binary" "build/$P/$binary"
      else
        cp "build/$P/$binary" .
      fi
    done
    grep -aq S3_RAYS SoftEntry
    grep -aq endpointHits SoftEntry
    sed 's/for n in (4, 8):/for n in (6,):/' src/$P/E1/SoftMesh.py > Mesh6.py
    test -f ball6h.mesh || ./placement.py env -u LD_LIBRARY_PATH python3 Mesh6.py
    cp Mesh6.py ball{4,6}h.mesh PowerEntry SoftEntry "$STORE/"
    for binary in SoftEntry PowerEntry; do ldd "$binary" > "$STORE/logs/ldd-$binary"; done
    tail -4 rebuild.log ;;
  soft) cp "$STORE/SoftEntry" .; grep -aq S3_RAYS SoftEntry ;;
  stage|load)
    cp "$STORE"/{PowerEntry,SoftEntry,ball6h.mesh} .
    for binary in SoftEntry PowerEntry; do ldd "$binary" | sed -n "1,18p"; done ;;
  batch)
    shift
    cp "$STORE/src/$P/S3/Batch.py" "Batch-$1.py"
    python3 -Bu "Batch-$1.py" "$@" | tee "$STORE/logs/batch-$1" ;;
  compare|seal)
    cp "$STORE/src/$P/S3/Verify.sh" .
    if [[ $1 == compare ]]; then
      ./placement.py bash Verify.sh "$@" | tee "$STORE/logs/compared-$OAR_JOB_ID"
    else
      exec ./placement.py bash Verify.sh seal
    fi ;;
  progress)
    cp "$STORE/src/$P/S3/Progress.py" .
    shift
    exec ./placement.py python3 Progress.py "$@" ;;
  reduce)
    mkdir -p analysis/runs
    cp "$STORE/src/$P/S3/"*.py analysis/
    cp placement.py analysis/
    cd analysis
    rsync -a "$STORE/runs/" runs/
    ../placement.py env -u LD_LIBRARY_PATH python3 -u Reduce.py "$2" > reduction.txt || { tail -12 reduction.txt; exit 1; }
    ../placement.py env -u LD_LIBRARY_PATH python3 -u Score.py
    mkdir -p prior
    for law in off vent; do
      for shot in W2 W4; do
        cp "$STORE/../s2/runs/W$law/$shot-$law"-both-dual-*/trace.csv "prior/$shot-$law.csv"
      done
    done
    ../placement.py env -u LD_LIBRARY_PATH python3 -u Audit.py "$2" | tee report/s3-audit.txt
    cp report/s3-audit.txt "$STORE/report/"
    cp report/*.csv "$STORE/report/"
    cp reduction.txt "$STORE/logs/" ;;
  *) exec ./placement.py "$@" ;;
esac
