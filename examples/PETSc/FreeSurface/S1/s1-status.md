# S1 restart

Plan 57ea3cdcf. Dedicated 2135688, kraken-f11, physical cores 96–191 in domains 4–7, 12 h. Do not release shared 2135579. From the work directory use JOB=2135688 NODE=kraken-f11 ./on.sh 'bash src/examples/PETSc/FreeSurface/S1/Run.sh ...'. Scratch /tmp/keckj-splash-soft-2135688, archive /hoyt/keckj/splash-soft/s1. Source and logs also in the branch and work directory. First shared-node sync had rsync errors, retry worked. No shared-node calculations.

Build and checkbuild complete. Original preserves the original PhaseEntry binary. Mesh generation initially failed loading numpy with the PETSc library path. Use env -u LD_LIBRARY_PATH for Python numerical analysis. G1 complete. C1 failed to open the two dry inputs (relative path), repeated as C2. C2 checks and modes C2 passed. No shots yet. Next build SoftEntry and compare with Original before the soft balance check.
