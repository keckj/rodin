#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ -n ${OAR_JOB_ID:-} && $(hostname -s) == kraken-[cf][0-9]* && $PWD == /hoyt/keckj/splash-fold/f3 ]]
export Q1=/tmp/$USER-splash-fold-f3-$OAR_JOB_ID STORE=$PWD
if [[ $1 == finish ]]; then
  [[ -s MANIFEST.sha256 ]]
  exec touch "$Q1/queue/finish"
fi
[[ ! -e MANIFEST.sha256 ]]
P=examples/PETSc/FreeSurface
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
mkdir -p "$Q1"/{src,build,runs,report,queue}
cd "$Q1"
S=$Q1/stack
export PETSC_DIR=$S/petsc-install
export FOLD_LIBS=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$PETSC_DIR/lib
unset LD_LIBRARY_PATH
case "$1" in
  init)
    [[ ! -e "$STORE/ready" ]]
    A=/hoyt/keckj/splash-fold/f2
    mkdir -p "src/$P" "build/$P"
    rsync -a "$STORE/src/$P"/{F1,F2,F3,D1} "src/$P/"
    cp "src/$P/D1/placement.py" .
    { hostname; grep allowed_list /proc/self/status; free -h; df -h /tmp
      python3 -c "import placement;print(placement.slots())"; } | tee "$STORE/logs/topology"
    cp "$A"/{stack.tar.gz,ball4h.mesh,ball6h.mesh} .
    cp "$A"/{FoldForms,FoldStep} "build/$P/"
    ./placement.py tar -xzf stack.tar.gz
    ./placement.py python3 "src/$P/F3/Prepare.py" | tee "$STORE/logs/inputs"
    touch "$STORE/ready" ;;
  series)
    rsync -a "$STORE/src/$P/F3/" "src/$P/F3/"
    ./placement.py python3 "src/$P/F3/Series.py" "$3" "$4" > "queue/$2.list"
    mapfile -t args < "queue/$2.list"
    cd "$STORE"
    exec bash "src/$P/F3/Run.sh" batch "$2" "${args[@]}" ;;
  batch)
    shift
    tag=$1
    shift
    [[ -s "$STORE/logs/supervisor" && $tag =~ ^[a-z][a-z0-9]*$ && $# -gt 0 ]]
    mkdir "queue/$tag"
    rsync -a "$STORE/src/$P/F3/" "queue/$tag/"
    printf "%s\n" "$@" > "queue/$tag.pending"
    mv "queue/$tag.pending" "queue/$tag.ready" ;;
  process)
    shift
    exec python3 -u "queue/$1/Batch.py" "$@" ;;
  *)
    rsync -a "$STORE/src/$P/F3/" "src/$P/F3/"
    exec ./placement.py "$@" ;;
esac
