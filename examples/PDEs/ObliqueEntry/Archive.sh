#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ $PWD == "$Q1" && -d runs && -d code ]] || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$Q1:$Q1/code
case "$1" in
  tests)
    unset LD_LIBRARY_PATH
    mkdir -p out
    python3 code/Paths.py
    for f in *.dat; do cmp "$f" "$STORE/inputs/$f"; done
    LD_LIBRARY_PATH=$Q1/stack/hdf5-install/lib:$Q1/stack/boost-install/lib:$Q1/stack/kokkos-install/lib:$Q1/stack/petsc-install/lib ./Water check > out/z6-harmonic.csv
    python3 code/Early.py
    python3 code/Report.py
    python3 code/Check.py
    python3 code/Coast.py
    bash code/Plot.sh
    ;;
  repeat)
    export LD_LIBRARY_PATH=$Q1/stack/hdf5-install/lib:$Q1/stack/boost-install/lib:$Q1/stack/kokkos-install/lib:$Q1/stack/petsc-install/lib
    for run in pairedW2/base S2W2/rough; do
      original=$Q1/runs/$run
      mkdir -p "repeat/$run"
      (
        cd "repeat/$run"
        read -r -a args < "$original/args"
        args[0]=$Q1/${args[0]##*/}
        rc=0
        if [[ $run == pairedW2/base ]]; then
          "$Q1/Water" "${args[@]}" > history.csv || rc=$?
        else
          echo "${args[*]}" | "$Q1/Replay" > history.csv || rc=$?
          cmp contact.csv "$original/contact.csv"
        fi
        [[ $rc == "$(cat "$original/code")" ]]
        for f in history.csv surface.csv; do cmp "$f" "$original/$f"; done
        echo "Reproduced $run including exit code $rc."
      )
    done
    ;;
  runs)
    [[ $STORE == /hoyt/keckj/splash-axis/z6 && ! -e $STORE/SHA256SUMS ]]
    p=examples/PETSc/FreeSurface
    flags=build/$p/CMakeFiles/PowerEntry.dir
    for archive in histories runtime; do
      [[ ! -e "$STORE/$archive.tar.gz" ]]
      if [[ $archive == histories ]]; then
        paths=(runs)
      else
        paths=(stack src/src src/third-party/termcolor/include build/src src/$p/{L1,S2}
               "$flags"/{flags.make,link.txt,L1/Line.cpp.o} style Water.link Replay.link)
      fi
      tar -cf - "${paths[@]}" | gzip -1 > "$archive.tar.gz"
      tar -dzf "$archive.tar.gz"
      cp "$archive.tar.gz" "$STORE/"
      cmp "$archive.tar.gz" "$STORE/$archive.tar.gz"
      du -h "$archive.tar.gz"
    done
    ;;
  seal)
    [[ $STORE == /hoyt/keckj/splash-axis/z6 && ! -e $STORE/SHA256SUMS &&
       -s $STORE/histories.tar.gz && -s $STORE/runtime.tar.gz ]]
    for path in out/z6-*.csv out/z6-force.svg; do
      cmp "$path" "$STORE/$path"
      cmp "$path" "$STORE/code/${path##*/}"
    done
    for path in Water Replay code/*.{cpp,py,sh}; do cmp "$path" "$STORE/$path"; done
    cd "$STORE"
    (cd inputs && sha256sum --quiet -c ../logs/inputs.sha256)
    find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$Q1/SHA256SUMS"
    cp "$Q1/SHA256SUMS" .
    sha256sum --quiet -c SHA256SUMS
    wc -l SHA256SUMS
    sha256sum SHA256SUMS
    ;;
  *) exit 1 ;;
esac
