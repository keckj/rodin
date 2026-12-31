#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -eo pipefail
script=src/examples/PETSc/FreeSurface/S4/Steady.sh
for pitch in .04 .02 .01; do
  bash "$script" "pitch$pitch" "$pitch" 24 16 0 60 &
done
bash "$script" short .02 24 10 0 60 &
bash "$script" wide .02 48 16 0 60 &
bash "$script" long .02 24 24 0 60 &
bash "$script" large .01 48 32 0 60 &
for angle in 50 70; do
  bash "$script" "start$angle" .02 24 16 0 "$angle" &
done
wait
for length in 6 10 16; do
  bash "$script" "air$length" .02 24 "$length" .04 60 &
done
wait
