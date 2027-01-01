#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
test -n "$OAR_JOB_ID" && [[ $(hostname -s) == kraken-[cf][0-9]* ]] || exit 1
export Q1=/tmp/$USER-splash-soft-s5-$OAR_JOB_ID STORE=$PWD
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs} "$STORE"/{logs,runs,report}
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
if [[ $1 == init || $1 == stage ]]; then
  cp src/$P/D1/placement.py "$Q1/"
  cp ../s1/ball{4,8}h.mesh ../s3/ball6h.mesh "$Q1/"
  cp ../s3/stack.tar.gz "$Q1/"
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
    cmake --build build --target SoftEntry -j "$SLOT_LIMIT" > compile.log 2>&1 || { tail -30 compile.log; exit 1; }
    tail -4 compile.log ;;
  instrument)
    rsync -a --checksum "$STORE/src/$P/" "src/$P/"
    ./placement.py python3 "src/$P/S5/Instrument.py"
    cmake --build build --target SoftEntry -j "$(./placement.py)" > instrument.log 2>&1 || { tail -30 instrument.log; exit 1; }
    cp "build/$P/SoftEntry" .
    grep -aq sectors.csv SoftEntry
    ldd SoftEntry > ldd.txt
    cp SoftEntry ldd.txt ball{4,6,8}h.mesh "$STORE/"
    cp instrument.log "$STORE/logs/"
    tail -5 instrument.log ;;
  stage)
    cp "$STORE/SoftEntry" .
    ldd SoftEntry > ldd.txt
    cp ldd.txt "$STORE/logs/ldd-$OAR_JOB_ID"
    head -15 ldd.txt ;;
  batch)
    shift
    cp "$STORE/src/$P/S5/Batch.py" "Batch-$1.py"
    python3 -Bu "Batch-$1.py" "$@" > "$STORE/logs/batch-$1" 2> "$STORE/logs/batch-$1.err" ;;
  compare|seal)
    cp "$STORE/src/$P/S5/Verify.sh" .
    if [[ $1 == compare ]]; then
      ./placement.py bash Verify.sh compare | tee "$STORE/logs/compared-$OAR_JOB_ID"
    else
      exec ./placement.py bash Verify.sh seal
    fi ;;
  spread)
    cp "$STORE/src/$P/S5/Spread.py" .
    python3 -B Spread.py --apply | tee "$STORE/logs/spread-$OAR_JOB_ID" ;;
  progress)
    cp "$STORE/src/$P/S5/Progress.py" .
    shift
    exec ./placement.py python3 Progress.py "$@" ;;
  reduce)
    mkdir -p analysis/{runs,prior/base,prior/coarse}
    cp "$STORE/src/$P/S5/"*.py placement.py analysis/
    # Extend S3's input checks and mesh metadata for the two spacing controls.
    sed -e 's/from Batch import matrix/from Batch import matrix, chart, radial/' \
        -e 's/2\*h/radial(batch, h)/g' -e 's/graded_end(0, 2.4,/graded_end(0, chart(batch),/' \
        "$STORE/src/$P/S3/Reduce.py" > analysis/Baseline.py
    cd analysis
    for shot in A B; do
      cp "$STORE/../s3/runs/first/$shot-vent-0.0625-25-4/trace.csv" "prior/coarse/$shot.csv"
      cp "$STORE/../s3/runs/fine/$shot-vent-0.05-25-4/trace.csv" "prior/base/$shot.csv"
    done
    if [[ -d $STORE/checkpoint ]]; then rsync -a "$STORE/checkpoint/" checkpoint/; fi
    if [[ -d $STORE/interrupted ]]; then rsync -a "$STORE/interrupted/" interrupted/; fi
    rsync -a "$STORE/runs/" runs/
    mkdir -p report
    ../placement.py env -u LD_LIBRARY_PATH python3 -Bu Reduce.py "$2" | tee report/s5-audit.txt
    ../placement.py env -u LD_LIBRARY_PATH python3 -B Compare.py
    if [[ $2 == final ]]; then
      export PYTHONPATH=$Q1/reading:$Q1/src/examples MPLCONFIGDIR=$Q1/matplotlib MPLBACKEND=Agg
      ../placement.py env -u LD_LIBRARY_PATH python3 -B Plot.py
      cp review.png "$STORE/inspection/"
    fi
    cp report/* "$STORE/report/" ;;
  *) exec ./placement.py "$@" ;;
esac
