#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
p=examples/PETSc/FreeSurface
mkdir -p "$STORE/source/$p"/{D1,S1,L1} "$STORE/logs/previews"
cp "$STORE/../env.sh" "$STORE/source/"
cp -r "src/$p/S2" "$STORE/source/$p/"
cp "src/$p/L1/"{Line.h,Line.cpp,Water.h,PhaseEntry.cpp} "$STORE/source/$p/L1/"
cp "src/$p/S1/"{SoftEntry.cpp,Material.h,Material.cpp,Shell.h,s1-plan.md} "$STORE/source/$p/S1/"
cp "src/$p/"{Ball.h,Ball.cpp,BallContact.h,Entry.cpp,Entry.h,Impact.cpp,CMakeLists.txt} "$STORE/source/$p/"
cp "src/$p/D1/placement.py" "$STORE/source/$p/D1/"
cp configure.log compile.log crease.log refresh.log "$STORE/logs/"
cp fold.csv "$STORE/logs/"
for file in E1 E2 E3 E4 E5 S5 CreaseCheck ball4h.mesh; do
  cmp "$file" "$STORE/$file"
done
diff -qr runs "$STORE/runs"
find runs -name result | wc -l
find "$STORE/runs" -name result | wc -l
for f in "$STORE"/report/s2-[A-Z]*.csv; do
  if [[ -f $f ]]; then mv "$f" "$STORE/logs/previews/"; fi
done
cp "src/$p/S2/"s2-*.md "$STORE/report/"
for f in "src/$p/S2/"s2-*.{csv,txt}; do
  cmp "$f" "$STORE/report/${f##*/}"
done
diff -qr "src/$p/S2/s2-history" "$STORE/report/s2-history"
cd "$STORE"
find source report logs runs -type f -print0 | sort -z | xargs -0 sha256sum > MANIFEST.sha256
sha256sum E1 E2 E3 E4 E5 S5 CreaseCheck ball4h.mesh >> MANIFEST.sha256
sha256sum --check --quiet MANIFEST.sha256
wc -l MANIFEST.sha256
du -sh .
