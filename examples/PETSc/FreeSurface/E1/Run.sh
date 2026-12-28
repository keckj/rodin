#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Launch via on.sh on the dedicated compute node.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-c[0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-braking-$OAR_JOB_ID D1_STORE=$PWD/e1
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs,saved,out} "$D1_STORE"/{logs,runs}
cp src/$P/D1/{placement,Campaign,Compare}.py "$Q1/"
cp src/$P/E1/*.py "$Q1/"
chmod +x "$Q1/placement.py"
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
from collections import Counter
mem=int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()),max(1,mem//(4*1024**2))))
PY
)
    echo "Build concurrency $SLOT_LIMIT"
    trap 'cp -f configure.log compile.log "$D1_STORE/logs/"' EXIT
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
    cmake --build build --target PETSc_Lyu -j "$SLOT_LIMIT" > compile.log 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 compile.log | cut -c1-160; sleep 10; done
    wait "$pid" || { grep -E "error:|Error|undefined reference" compile.log | head -15 | cut -c1-260; exit 1; }
    cp build/$P/PETSc_Lyu .
    cp PETSc_Lyu "$D1_STORE/"
    ;;
  rebuild)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    touch rebuild.log
    cmake --build build --target PETSc_Lyu -j "$(./placement.py)" > rebuild.log 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 rebuild.log; sleep 6; done
    cp rebuild.log "$D1_STORE/logs/"
    wait "$pid" || { tail -30 rebuild.log; exit 1; }
    name=${2:-PETSc_Opening}
    cp build/$P/PETSc_Lyu "$name"
    cp "$name" "$D1_STORE/"
    ;;
  replay|cross)
    cd "$Q1"
    ./placement.py env -u LD_LIBRARY_PATH python3 -B Readings.py "$1"
    exec python3 -B Series.py "$1"
    ;;
  advance)
    cd "$Q1"
    shift
    exec python3 -B Advance.py "$@"
    ;;
  soft)
    cd "$Q1"
    exec python3 -B Soft.py "$@"
    ;;
  score)
    cd "$Q1"
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Soft.py score
    cp out/e1-soft.csv "$D1_STORE/"
    ;;
  summary)
    if test -f e1-d1-table.csv; then
      cp e1-d1-table.csv "$Q1/d1-table.csv"
    else
      cp /hoyt/keckj/splash-datasets/d1/d1-table.csv "$Q1/d1-table.csv"
    fi
    cd "$Q1"
    shift
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Summary.py "$@" | tee out/e1-summary.txt
    cp out/e1-{all.csv,angles.csv,frozen.csv,uncertainty.csv,trials.csv,summary.txt} "$D1_STORE/"
    if test "${1:-}" = --final; then
      cp out/e1-table.csv "$D1_STORE/e1-initial.csv"
      cp out/e1-all.csv "$D1_STORE/e1-table.csv"
    fi
    ;;
  accuracy)
    cd "$Q1"
    shift
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Accuracy.py "$@" | tee out/e1-accuracy.txt
    cp out/e1-accuracy* out/e1-continued.csv "$D1_STORE/"
    ;;
  regression)
    cd "$Q1"
    touch regression.log
    cmake --build build --target PETSc_Withdrawal PETSc_Entry PETSc_Replay -j "$(./placement.py)" > regression.log 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 regression.log; sleep 10; done
    cp regression.log "$D1_STORE/logs/"
    wait "$pid" || { tail -30 regression.log; exit 1; }
    name=${2:-PETSc_Soft}
    cp "build/$P/PETSc_Entry" "$name"
    cp "$name" "$D1_STORE/"
    mkdir -p mesh
    if test ! -f mesh/ball4h.mesh; then
      (cd mesh && "$Q1"/placement.py env -u LD_LIBRARY_PATH python3 -B ../SoftMesh.py)
    fi
    cp -r mesh "$D1_STORE/"
    for shape in plate sphere ring; do
      for mode in sealed bound; do
        dir=$Q1/withdrawal-$shape-$mode${2:+-$2}
        mkdir -p "$dir"
        (cd "$dir" && "$Q1"/placement.py "$Q1/build/$P/PETSc_Withdrawal" "$shape" "$mode" | tee result)
        cp -r "$dir" "$D1_STORE/"
      done
    done
    ;;
  save)
    cd "$Q1"
    for dir in /hoyt/keckj/splash-datasets/d1/runs/W[234]-m[01]-t[01]-s0-f0-b3-l240-layers; do
      test "$(cat "$dir/code")" = 0
      echo "${dir##*/}"
      cp -r "$dir" saved/
    done
    head -2 saved/W2-m1-t1-*/{cuts,history,transfer,projection,window}.csv
    ;;
  recover)
    cd "$Q1"
    shift
    exec ./placement.py python3 -B Recover.py "$@"
    ;;
  restore)
    cd "$Q1"
    for file in "$D1_STORE"/runs/*/code; do
      test -f "$file" || continue
      folder=$(dirname "$file")
      test ! -e "runs/${folder##*/}" || continue
      cp -r "$folder" runs/
    done
    ;;
  figure)
    cd "$Q1"
    ./placement.py python3 -B Figure.py
    for stem in out/e1-impulse out/e1-paths out/e1-overview; do
      test -f "$stem.svg" || continue
      ./placement.py env MAGICK_THREAD_LIMIT=1 convert -background white \
        -font "$Q1/src/brand/fonts/static/Manrope-Regular.ttf" "$stem.svg" "$stem.png"
      cp "$stem.svg" "$stem.png" "$D1_STORE/"
    done
    ;;
  check)
    cd "$Q1"
    shift
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Check.py "$@" | tee out/e1-checks.txt
    cp out/e1-{checks.txt,pairs.csv} "$D1_STORE/"
    ;;
  reduce)
    cd "$Q1"
    for file in "$D1_STORE"/runs/*/code; do
      if test -f "$file"; then
        name=$(basename "$(dirname "$file")")
        cp "$file" "runs/$name/"
      fi
    done
    ./placement.py env -u LD_LIBRARY_PATH python3 -B Reduce.py
    cp out/* "$D1_STORE/"
    ;;
  *)
    cd "$Q1"
    exec python3 -B Series.py "$@"
    ;;
esac
