#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# Run from scratch under placement.py after all campaign groups return.
set -euo pipefail
p=examples/PETSc/FreeSurface
mkdir -p "$STORE/source/$p"/{D1,E1} "$STORE/report"
cp "$STORE/../env.sh" "$STORE/source/"
cp -r "src/$p/S1" "src/$p/L1" "$STORE/source/$p/"
cp "src/$p/"{Ball.h,Ball.cpp,BallContact.h,Entry.cpp,Entry.h,Impact.cpp,QuadraticBall.py,CMakeLists.txt} "$STORE/source/$p/"
cp "src/$p/D1/placement.py" "$STORE/source/$p/D1/"
cp "src/$p/E1/SoftMesh.py" "$STORE/source/$p/E1/"
cp "src/$p/S1/"s1-*.md "$STORE/report/"
cp "src/$p/S1/s1-frozen.csv" "$STORE/report/"
cp configure.log compile.log wetbuild.log refresh.log "$STORE/logs/"
for file in Original Dry ShellChecks PhaseEntry M1 M1Trace M2 M3 M4 M5 M6 Check6 WetMode ball4h.mesh ball8h.mesh a4.mesh a4.hex; do
  cmp "$file" "$STORE/$file"
done
diff -qr runs "$STORE/runs"
diff -qr "src/$p/S1/s1-histories" "$STORE/report/s1-histories"
for f in s1-table.csv s1-shots.csv s1-comparison.csv s1-audit.txt; do
  cmp "src/$p/S1/$f" "$STORE/report/$f"
done
find runs -name result | wc -l
find "$STORE/runs" -name result | wc -l
cd "$STORE"
find report runs logs source -type f -print0 | sort -z | xargs -0 sha256sum > MANIFEST.sha256
sha256sum Original Dry ShellChecks PhaseEntry M1 M1Trace M2 M3 M4 M5 M6 Check6 WetMode *.mesh *.hex wetbuild.log >> MANIFEST.sha256
sha256sum --check --quiet MANIFEST.sha256
wc -l MANIFEST.sha256
du -sh .
