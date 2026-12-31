#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
[[ $OAR_JOB_ID == 2137241 && $(hostname -s) == kraken-c10 && $PWD == /hoyt/keckj/splash-axis/z2 ]] || exit 1
export Z2=$PWD Q1=/tmp/$USER-splash-axis-$OAR_JOB_ID
export Q2=$Q1/z2 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
mkdir -p "$Q2"/{runs,code} out logs
cp -a examples/PDEs/SharpEntry/. "$Q2/code/"
cd "$Q2"
export PYTHONPATH=$Q2:$Q1
if [[ $1 == init ]]; then
  cp "$Q1/placement.py" .
  ./placement.py python3 -m zipfile -e "$Z2"/deps/triangle*.whl .
  cp -r "$Q1/r1-ref" .
  ./placement.py python3 -c "import triangle;print(triangle.__version__)"
  python3 -c "import placement;print(placement.slots())"
fi
case $1 in
  init|build)
    . /hoyt/keckj/rodin-cpu/run/env.sh
    cd "$Q1/build/examples/PDEs"
    flags=CMakeFiles/AxisEntry.dir
    opts=$(sed -n "s/^CXX_.* = //p" "$flags/flags.make")
    "$Q2/placement.py" g++ $opts -c "$Q2/code/Element.cpp" -o "$Q2/Element.o"
    sed -e "s|CMakeFiles/AxisEntry.dir/Entry/Entry.cpp.o|$Q2/Element.o|" -e "s|CMakeFiles/AxisEntry.dir/Entry/Grid.cpp.o||" -e "s| -o AxisEntry | -o $Q2/AxisPotential |" -e "s|CMakeFiles/AxisEntry.dir/link.d|$Q2/Element.d|" "$flags/link.txt" >"$Q2/Link.sh"
    "$Q2/placement.py" bash "$Q2/Link.sh"
    cd "$Q2"
    ./placement.py ./AxisPotential >Element.txt
    head -6 Element.txt ;;
  batch) shift; python3 -Bu code/Batch.py "$@" ;;
  trace) python3 -Bu code/Trace.py ;;
  *) exec ./placement.py "$@" ;;
esac
