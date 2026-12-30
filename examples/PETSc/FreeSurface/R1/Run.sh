#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Use the work directory's on.sh and the dedicated OAR allocation.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-window-$OAR_JOB_ID D1_STORE=$PWD/r1
if [[ ${R1_CAMPAIGN:-} == y1 ]]; then
  Q1=/tmp/$USER-splash-combine-$OAR_JOB_ID
  D1_STORE=$PWD/y1
fi
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
P=examples/PETSc/FreeSurface
mkdir -p "$Q1"/{src,build,runs,out} "$D1_STORE"/{logs,runs}
cp src/$P/D1/{placement,Campaign,Compare}.py "$Q1/"
cp src/$P/E1/{Soft,Reduce,Readings,SoftMesh}.py "$Q1/"
cp src/$P/R1/*.py "$Q1/"
chmod +x "$Q1/placement.py"
source ./env.sh
case "$1" in
  sources|reference)
    cp -r r1-ref pdfium.whl "$Q1/"
    cp src/$P/R1/*.csv "$Q1/" 2>/dev/null || :
    cd "$Q1"
    if [[ $1 == sources ]]; then
      hostname
      grep allowed_list /proc/self/status
      df -h /tmp
      python3 -c 'import Campaign'
      ls /hoyt/keckj/splash-braking/e2/runs
      ./placement.py env -u LD_LIBRARY_PATH python3 Pages.py
      cp out/page*.png "$D1_STORE/"
    fi
    ./placement.py env -u LD_LIBRARY_PATH python3 Reference.py
    cp out/r1-reference.csv "$D1_STORE/"
    cp -r r1-ref "$D1_STORE/"
    ;;
  build|rebuild|softbuild|bits)
    if [[ $1 == build ]]; then
      rsync -a --exclude third-party src/ "$Q1/src/"
      rsync -a --exclude .git /hoyt/keckj/splash-contact/src/third-party/ "$Q1/src/third-party/"
    else
      rsync -a src/$P/ "$Q1/src/$P/"
    fi
    if [[ $1 == bits ]]; then
      if [[ $2 == PETSc_Old ]]; then
        cp r1-e2/{Lyu.cpp,Motion.cpp,Entry.h} "$Q1/src/$P/"
      else
        test "$2" == PETSc_Fresh
      fi
      "$Q1/placement.py" env -u LD_LIBRARY_PATH python3 "$Q1/Bits.py" "$Q1/src/$P/Lyu.cpp"
    fi
    # Switching revisions can restore older source timestamps. Invalidate
    # every dependent object, including both rigid and elastic drivers.
    touch "$Q1/src/$P"/{Entry.h,Lyu.cpp,Motion.cpp}
    cd "$Q1"
    export SLOT_LIMIT=$(python3 -B - <<'PY'
from placement import slots
available = int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0])
print(min(len(slots()), max(1, available // (4 * 1024**2))))
PY
)
    name=${2:-PETSc_Window}
    target=PETSc_Lyu
    if [[ $1 == softbuild ]]; then
      name=PETSc_Soft
      target=PETSc_Entry
      mkdir -p mesh
      if [[ ! -s mesh/ball4h.mesh ]]; then
        (cd mesh && ../placement.py env -u LD_LIBRARY_PATH python3 ../SoftMesh.py)
      fi
      cp -r mesh "$D1_STORE/"
    fi
    echo "$target using $SLOT_LIMIT physical cores on $(hostname)"
    touch "$name.log" configure.log
    trap 'cp configure.log "$name.log" "$D1_STORE/logs/"' EXIT
    if [[ $1 == build ]]; then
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
    fi
    cmake --build build --target "$target" -j "${R1_JOBS:-$SLOT_LIMIT}" > "$name.log" 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do tail -1 "$name.log" | cut -c1-160; sleep 10; done
    wait "$pid" || { tail -45 "$name.log"; exit 1; }
    cp "build/$P/$target" "$name"
    cp "$name" "$D1_STORE/"
    ;;
  replay)
    mkdir -p "$Q1/e2"
    cp -r /hoyt/keckj/splash-braking/e2/runs/. "$Q1/e2/"
    cp /hoyt/keckj/splash-braking/e2/PETSc_Window "$Q1/PETSc_E2"
    cd "$Q1"
    ./placement.py env -u LD_LIBRARY_PATH python3 Replay.py
    (cd replay && RODIN_WINDOW_SNAPSHOT=1 ../placement.py ../PETSc_Window --window-replay < input > output)
    ./placement.py env -u LD_LIBRARY_PATH python3 Replay.py
    cp -r replay out/r1-replay.json "$D1_STORE/"
    ;;
  check)
    rsync -a src/$P/ "$Q1/src/$P/"
    cd "$Q1"
    ./placement.py bash -n "src/$P/R1/Run.sh"
    ./placement.py env -u LD_LIBRARY_PATH python3 -m py_compile ./*.py
    cd src
    ../placement.py env -u LD_LIBRARY_PATH python3 dev/style_lint.py "$P/Lyu.cpp" "$P/Entry.h" "$P/Motion.cpp"
    ;;
  results)
    cd "$Q1"
    shift
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Results.py "$@" | tee "$D1_STORE/logs/reduce.txt"
    if [[ -s out/r1-bins.csv ]]; then
      ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Score.py | tee "$D1_STORE/logs/score.txt"
    fi
    ;;
  repeat)
    mkdir -p "$Q1/e1"
    for folder in N_W{1..4}-frozen-base-01 S_{V2,A,B}-100; do
      cp "/hoyt/keckj/splash-braking/e1/runs/$folder/history.csv" "$Q1/e1/$folder.csv"
    done
    cd "$Q1"
    ./placement.py env -u LD_LIBRARY_PATH python3 -Bu Repeat.py | tee "$D1_STORE/logs/repeat.txt"
    ;;
  soft)
    cd "$Q1"
    exec python3 -Bu Soft.py "$@"
    ;;
  run)
    cd "$Q1"
    shift
    exec python3 -Bu Cases.py "$@"
    ;;
  *)
    cd "$Q1"
    exec ./placement.py env -u LD_LIBRARY_PATH python3 -Bu "$@"
    ;;
esac
