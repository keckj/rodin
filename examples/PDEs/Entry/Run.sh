#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c* && $PWD == /hoyt/keckj/splash-axis ]] || exit 1
export Q1=/tmp/$USER-splash-axis-$OAR_JOB_ID Z1=$PWD/z1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
P=examples/PDEs/Entry
mkdir -p "$Q1"/{src,build,runs,out} "$Z1"/{logs,runs}
cp src/examples/PETSc/FreeSurface/D1/placement.py "$Q1/"
chmod +x "$Q1/placement.py"
source ./env.sh
if [[ $1 == init ]]; then
  rsync -a --exclude third-party src/ "$Q1/src/"
  rsync -a --exclude .git /hoyt/keckj/splash-contact/src/third-party/ "$Q1/src/third-party/"
  cp -r r1-ref "$Q1/"
else
  rsync -a src/examples/PDEs/ "$Q1/src/examples/PDEs/"
fi
cd "$Q1"
case "$1" in
  verify)
    for task in "Audit --complete" Compare Resolution Report CheckStep; do
      read -r name opt <<<"$task"
      ./placement.py env -u LD_LIBRARY_PATH python3 -Bu "src/$P/$name.py" ${opt:+"$opt"} > "$Z1/logs/$name.txt" 2>&1 || { tail -20 "$Z1/logs/$name.txt"; exit 1; }
    done
    tail -22 "$Z1/logs/Audit.txt" ;;
  tables)
    for task in Early Reduce Score Contact; do
      ./placement.py env -u LD_LIBRARY_PATH python3 -Bu "src/$P/$task.py" > "$Z1/logs/$task.txt" 2>&1 || { tail -15 "$Z1/logs/$task.txt"; exit 1; }
    done
    tail -3 "$Z1/logs/Reduce.txt"
    tail -25 "$Z1/logs/Score.txt" ;;
  lint)
    ./placement.py python3 src/dev/style_lint.py --no-color "src/$P"
    ./placement.py python3 -m py_compile src/$P/*.py
    ./placement.py bash -n "src/$P/Run.sh" ;;
  init|make)
    jobs=$(./placement.py)
    python3 -c "from placement import slots; print(slots())"
    touch configure.log compile.log
    trap 'cp configure.log compile.log "$Z1/logs/"' EXIT
    if [[ $1 == init ]]; then
      ./placement.py cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++ \
        -DCMAKE_CXX_FLAGS=-march=native -DRODIN_INSTALL_RESOURCES=OFF \
        -DRODIN_USE_PETSC=OFF -DRODIN_BUILD_EXAMPLES=ON -DRODIN_BUILD_UNIT_TESTS=OFF \
        -DRODIN_BUILD_CONVERGENCE_TESTS=OFF -DRODIN_BUILD_MANUFACTURED_TESTS=OFF \
        -DRODIN_WITH_PY=OFF \
        -DCMAKE_PREFIX_PATH="$S/hdf5-install;$S/boost-install;$S/eigen-install" \
        -DBoost_ROOT="$S/boost-install" -DHDF5_ROOT="$S/hdf5-install" \
        -DCMAKE_CXX_COMPILER_LAUNCHER="$Q1/placement.py" \
        -DCMAKE_C_COMPILER_LAUNCHER="$Q1/placement.py" > configure.log 2>&1 || { tail -45 configure.log; exit 1; }
    fi
    if [[ $1 == make ]]; then ./placement.py cmake -S src -B build >configure.log 2>&1 || { tail -30 configure.log; exit 1; }; fi
    cmake --build build --target "${2:-AxisEntry}" -j "$jobs" > compile.log 2>&1 || { grep -E "error:|Error|undefined reference" compile.log | head -15 | cut -c1-240 || true; tail -10 compile.log; exit 1; }
    tail -4 compile.log ;;
  unit) ./placement.py build/examples/PDEs/AxisEntry >"$Z1/logs/mass.txt"; cat "$Z1/logs/mass.txt"; for n in 40 80 160 320; do ./placement.py build/examples/PDEs/AxisEntry "$n" "$(./placement.py python3 -c "print(1.6/$n)")" 6 0 .1 4 0 rest .001 .01 >"$Z1/logs/rest$n.csv"; tail -1 "$Z1/logs/rest$n.csv"; done ;;
  auditbuild)
    cd build/examples/PDEs
    flags=CMakeFiles/AxisEntry.dir
    opts=$(sed -n "s/^CXX_.* = //p" "$flags/flags.make")
    "$Q1/placement.py" g++ $opts -c "$Q1/src/$P/Entry.cpp" -o Diagnostic.o
    sed -e "s|CMakeFiles/AxisEntry.dir/Entry/Entry.cpp.o|Diagnostic.o|" -e "s| -o AxisEntry | -o Diagnostic |" -e "s|CMakeFiles/AxisEntry.dir/link.d|Diagnostic.d|" "$flags/link.txt" >Diagnostic.sh
    "$Q1/placement.py" bash Diagnostic.sh ;;
  wetbuild)
    cd build/examples/PDEs
    flags=CMakeFiles/AxisEntry.dir
    opts=$(sed -n "s/^CXX_.* = //p" "$flags/flags.make")
    "$Q1/placement.py" g++ $opts -c "$Q1/src/$P/Entry.cpp" -o Extended.o
    "$Q1/placement.py" g++ $opts -c "$Q1/src/$P/Grid.cpp" -o ExtendedGrid.o
    sed -e "s|CMakeFiles/AxisEntry.dir/Entry/Grid.cpp.o|ExtendedGrid.o|" -e "s|CMakeFiles/AxisEntry.dir/Entry/Entry.cpp.o|Extended.o|" -e "s| -o AxisEntry | -o Extended |" -e "s|CMakeFiles/AxisEntry.dir/link.d|Extended.d|" "$flags/link.txt" >Extended.sh
    "$Q1/placement.py" bash Extended.sh ;;
  steady) ./placement.py build/examples/PDEs/Extended steady | tee "$Z1/logs/steady.txt" ;;
  wetunit)
    ./placement.py build/examples/PDEs/Extended >"$Z1/logs/wetmass.txt"
    cat "$Z1/logs/wetmass.txt"
    for n in 40 80 160 320; do
      ./placement.py build/examples/PDEs/Extended "$n" "$(./placement.py python3 -c "print(1.6/$n)")" 6 0 .1 4 0 wetrest .001 .01 >"$Z1/logs/wetrest$n.csv"
      tail -1 "$Z1/logs/wetrest$n.csv"
    done ;;
  batch) cp "src/$P/Campaign.py" .; python3 -Bu Campaign.py "$2" 2>&1 | tee "$Z1/logs/$2.txt" ;;
  remesh) ./placement.py build/examples/PDEs/AxisRemesh >"$Z1/logs/remesh.txt" 2>&1; grep -E "layer |failure |start " "$Z1/logs/remesh.txt" ;;
  *) exec ./placement.py "$@" ;;
esac
