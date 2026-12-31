#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
export Q1=/tmp/$USER-splash-soft-s4-$OAR_JOB_ID STORE=$PWD
export OMP_NUM_THREADS=1 OMP_PROC_BIND=true OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
S=$Q1/stack
export LD_LIBRARY_PATH=$S/hdf5-install/lib:$S/boost-install/lib:$S/kokkos-install/lib:$S/petsc-install/lib
ulimit -c 0
cd "$Q1"
case "$1" in
  replay)
    mkdir -p "$STORE/replay"
    cp Original "$STORE/replay/"
    for law in off vent; do
      d=runs/A/A-$law-coarse
      target="replay/$law"
      mkdir -p "$target"
      (cd "$target"
       read -r depth chart rest < "../../$d/input"
       echo "tow $rest" > input
       ../../placement.py ../../Original < input >log 2>&1 &
       pid=$!
       echo "$pid" > pid
       while [[ -e /proc/$pid/status ]]; do
         if [[ -r /proc/$pid/numa_maps ]]; then
           cat /proc/$pid/stat >> samples || true
           grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/$pid/status >> samples || true
           grep 'anon=' /proc/$pid/numa_maps >> samples || true
           wc -l trace.csv >> samples || true
         fi
         sleep 2
       done
       wait "$pid")
      cmp "$target/trace.csv" "$d/trace.csv"
      cp -a "$target" "$STORE/replay/"
      echo "Identical $law"
    done ;;
  check)
    for law in off vent; do
      cmp "replay/$law/trace.csv" "runs/A/A-$law-coarse/trace.csv"
      for chart in 6 10; do
        original="runs/A/A-$law-edge"
        if [[ $chart == 10 ]]; then original="runs/rim/A-$law-far"; fi
        for file in trace.csv rings.csv; do
          cmp "runs/wake/A-$law-wake$chart/$file" "$original/$file"
        done
      done
    done
    echo 'Original S2 and probe repeats identical'
    for dir in runs steady replay report; do
      find "$dir" -type f -print0 | sort -z | xargs -0 sha256sum > "$dir.sha256"
      (cd "$STORE" && sha256sum --quiet -c "$Q1/$dir.sha256")
      wc -l "$dir.sha256"
    done ;;
  seal)
    cd "$STORE"
    find . -type f ! -path './SHA256SUMS' -print0 | sort -z | xargs -0 sha256sum > "$Q1/manifest"
    cp "$Q1/manifest" SHA256SUMS
    sha256sum --quiet -c SHA256SUMS
    wc -l SHA256SUMS
    sha256sum SHA256SUMS ;;
esac
