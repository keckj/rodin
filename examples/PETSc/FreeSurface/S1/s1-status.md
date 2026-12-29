# S1 restart

The numerical campaign is complete. The [report](s1-final.md) separates frozen S3 outcomes and supplemental S5 and S6 diagnostics. For a replay follow [the procedure](s1-reproduce.md) on a fresh allocation. The job numbers and progress notes below describe the original run.

The archive at `/hoyt/keckj/splash-soft/s1` holds the results at commit 3d45b4b14. Both scratch and archive had 71 attempt directories. Their full contents matched, as did all staged histories, summaries, binaries and meshes. All 701 checks in MANIFEST.sha256 passed. The archive occupies about 100 MiB. No executable from the allocation scratch was running at closeout.

Released dedicated job 2135688 on kraken-f11 using oardel after verification. It disappeared from the active list, with final OAR state Error after deletion. Shared job 2135579 remained running. No campaign process or reservation needs restarting or releasing.

## Campaign log

Plan 57ea3cdcf. Dedicated 2135688, kraken-f11, physical cores 96–191 in domains 4–7, 12 h. Do not release shared 2135579. From the work directory use JOB=2135688 NODE=kraken-f11 ./on.sh 'bash src/examples/PETSc/FreeSurface/S1/Run.sh ...'. Scratch /tmp/keckj-splash-soft-2135688, archive /hoyt/keckj/splash-soft/s1. Source and logs also in the branch and work directory. First shared-node sync had rsync errors, retry worked. No shared-node calculations.

Build and checkbuild complete. Original preserves the original PhaseEntry binary. Mesh generation initially failed loading numpy with the PETSc library path. Use env -u LD_LIBRARY_PATH for Python numerical analysis. G1 complete. C1 failed to open the two dry inputs (relative path), repeated as C2. C2 checks and modes C2 passed. No shots yet. Next build SoftEntry and compare with Original before the soft balance check.

M1 built on the dedicated node. The wrapper exited 2 after printing successful link while being edited. M1 staged and ran. Initial style check had three brace findings and one Doxygen finding, corrected and checked. R1 early and .08 R matched W2 completed. See s1-early.md. R2 at .04 running. B1 soft balance at 10 m/s vertical gave coupling residual .0493095 after 60 trials, zero steps accepted. Diagnose before using shots. The monitor writes results and placement under runs/<batch>/<case> and copies to the archive on exit. Use 'compare R1' for the matched tests. The .08 and .04 case folders start with a dot.

T1 repeats the initial failure with film and pressure tracing. See the plan extension. M2 and M3 use the split response on the nonlinear solid. T2 completed, then M3 recorded multiplier work. B3 repeated the same endpoint, reducing the material ledger residual from 3.02e−7 to 2.07e−14. V3 at all four settings completed through 3.144 ms at 10 m/s vertical, with all ledger checks passing. R3 repeats R1 on the M3 binary. The long matched .04 pair R2 uses the same stiff procedure, still active. M3 style passed on seven files. Use 'reduce' for all archived attempts, './on.sh collect' copies reports to astra.

R3 repeats pass and give the same displayed numbers as R1. WetMode built. O1 all three integrations passed. Dry 60.467 Hz versus 45.962 Hz with exact inertia and 46.083 Hz with the .05 R flooded coefficient. Last style check passed on eight files. The faster .08 R matched repeat has finished. The .04 R matched trajectories are rising.

M4 built with the finite-difference regression. D4 relative errors 4.24e−10 in stress and 5.53e−11 in volume at 1e−6. Audit preview first required bitwise depth equality for two orders of multiplying R and 1000. Rechecked within roundoff at 1e−14 relative or 1e−13 mm absolute. All available checks passed, including repeated fields M1/M3 and T2/B3 and force integration against the exported SI histories. The finer pair is above its turning point. Use M3 (c69fec9ea numerical code) for the frozen S3 batch.

R2 both completed and passed, with all controls passing audit. S3 launched on M3, three independent cases in each of four usable domains. Foreground job group. Archive on completion and reduce, then audit final. See s1-early.md.

S3 finished. Frozen matrix retained. Five records reach 30 ms, none gives a confirmed dry departure. Four runs trip the cone sign guard and three exhaust the velocity iteration. No measurement comparisons can be scored from S3. All twelve saved histories pass the ledger audit. S3 remains the primary result.

S5 continuation completed six 30 ms runs. The accepted prefixes in S3 all agree exactly across all saved fields. S5 B .125 R at 50 μs now reaches 30 ms with no multiple sampled crossings. A, B fines at 25 μs and both .125 R V2 settings still stop on velocity mismatch. Both .10 R V2 histories stop at dual 990 in a capacity check. The independent regridding extension in s1-recovery.md uses M6. G6 at .15 axial stretch passed with 104 corrections and 1.85e−13 maximum uniform-state error. Eight C++ files pass style. R6 and B6 repeat controls before the two capacity diagnostics.

R6 and B6 passed. S6 matched both S5 prefixes exactly. The .10 R V2 run at 50 μs stopped at 5.60 ms with residual 8.10e−5 after one repair. At 25 μs it reached 30 ms with 17 corrections and 62 steps with multiple sampled intersections. Both optical ratios are outside the estimated ranges. See s1-final.md for the limitations. The independent SI fits and the continuous load check passed. No further shot changes.

All foreground groups returned. No detached solver. Reduction compared all 71 attempts to the archive. There are 53 successful attempts including checks and repeats. The other 18 remain in s1-table.csv with their failures. Use s1-reproduce.md for a new allocation and a new scratch area. Retain the original S3 scores and use the preserved M3 for exact replay. The most useful open checks concern signed projection work, load persistence and overhangs.
