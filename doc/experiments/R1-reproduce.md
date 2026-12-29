# Reproducing the calculation

Use the skipping-ball-window branch under examples/PETSc/FreeSurface. The protocol is in [the plan](R1-plan.md). The archived campaign is under /hoyt/keckj/splash-window/r1. The work directory holds on.sh, the original project environment in cluster/env.sh, the reference inputs listed in [the source notes](R1-sources.md) and the E2 source copies. The solver uses Rodin tetrahedral finite elements. Runs use independent, serial PETSc processes.

## Inputs and actions

Use an authorized OAR allocation on Kraken CPU. Check the actual allocation first. The wrapper syncs the project and invokes oarsh. Use a fresh project output location for a new campaign. The driver skips an archived terminal run even if a different binary is supplied. The scratch path /tmp/$USER-splash-window-$OAR_JOB_ID is node-local. The read-only E1, E2 and shared dependencies used here are specified by path in R1/Run.sh. Reconstruct the E2 files from revision 2f889b7af with git show for Lyu.cpp, Entry.h and Motion.cpp and put those copies under cluster/r1-e2. For the optional source rendering use pypdfium2 4.30.0 as cluster/pdfium.whl. Miloh.csv contains the manually read ordinates.

Run each action from the work directory. For example, the following commands reduce existing completed runs on their original compute node.


```sh
./on.sh 'bash src/examples/PETSc/FreeSurface/R1/Run.sh results --final'
./on.sh 'bash src/examples/PETSc/FreeSurface/R1/Run.sh Details.py'
./on.sh 'bash src/examples/PETSc/FreeSurface/R1/Run.sh Figure.py'
```

For a new campaign give the following arguments to that driver in sequence. Exact launch arguments for every observation are in its archived command file.

1. Use sources or reference, build and check. The original PETSc_Window binary contains the window repair and both reference angles through ee0dbcd0b. Use replay for the independent E2 mesh and mass test. Use run control, Control.py, run window, Control.py --full. The original .1875 R attempts stop near the sphere. The later driver includes the additional retreat and can advance farther. For the original prefixes use the archived PETSc_Window binary.
2. Use rebuild PETSc_Rescue and set R1_BINARY=PETSc_Rescue before the driver for run rescue. The recovery was isolated in 66385a0f3. Check Control.py --full --rescue. For binary checkpoints use bits PETSc_Old and bits PETSc_Fresh, then run bits and Control.py --full --rescue --bits. Changing source revisions requires rebuilding every affected object. The driver now invalidates these objects explicitly.
3. For the prescribed tests use run steep, run wide base central, then run screen midpoint central smooth bound sealed pressure relax sharp repair sweep arc. Continue with run steep central, run steep bound sealed, run shallow base central, run refine base central, run thin base central and run shallow outlet. Use Flux.py for the quadrature identity. Use rebuild PETSc_Flux and R1_BINARY=PETSc_Flux for run steep integrate galerkin material. Use rebuild PETSc_Interaction and R1_BINARY=PETSc_Interaction for run paired centralMaterial centralBound. The original builds mark which diagnostics were available at launch. Use the original binaries for exact replication.
4. Use run frozen with PETSc_Window after deciding on the E1 inputs. Prepare the separate PETSc_Soft with softbuild. After the four steel runs, use soft for V2, A and B. Use repeat to stage the archived E1 histories and compare them. Then run the three reductions above and Verify.py. A failed batch still preserves its attempts. A failed soft case is to be repeated at a halved step as in E1.
5. The supplied R1 results retain four PETSc_New and sixteen PETSc_Pair attempts made after an E2 build without recompiling Motion.cpp. These are marked excluded. Do not reproduce this invalid step. The fresh binary controls and the paired group replace them. The .1875 R failures are separate terminal observations.

## Units and definitions

For vertical and 60° entry, prescribe constant 6 m/s at zero spin and shear through one vertical radius. Use 3 R sides, floor 4.5 R, fine layer 1 R and equal nominal pitches. Wide uses sides 4.5 R. The mesh code uses a radius of 3.5 mm. The target physical radius is 22.23 mm. At fixed density and velocity, multiply numerical gravity by the radius ratio and divide numerical viscosity and surface tension by it. This preserves gR, μ/R and σ/R in the water equations. The time and force columns with the physical prefix convert to 22.23 mm by the ratio and its square. The remaining SI fields, including work and volume, refer to the calculation at 3.5 mm. Each step corresponds to the same increment in d. No rescaling applies to W or the shallow tests.

For the shallow test use (30,0,−10) m/s over 10.5 µs, side 2.25 R, floor 4.5 R, layer .30 R and equal pitches. The reference uses the circular limit of [Scolan and Korobkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/). The E1 force targets are .10584 and 1.470 N. Compare .0375 R and 160 steps separately to .05 R at 160 and .0375 R at 80. All differences use the target as denominator. The outlet sensitivity halves the taper width.

For steel use [Lyu et al., Table 1](https://html.rhhz.net/jmsa/html/20210410.htm) as transcribed in D1, radius 3.5 mm and mass 1.397 g. The E1 frozen cases use equal pitches, original donor and pressure scheme, no spin or shear, side 3 R, floor 4.5 R and half steps. The first ascending return of the bottom to still water is linearly interpolated. Continue another camera frame. In W7 through mode follow the descent past immersion to the prescribed time or depth limit. See [the window checks](R1-window.md).

For soft entry use the fixed-domain half-ball with N4, radius 26.2 mm, shear modulus 12.3 kPa, solid density 937 kg/m³, viscosity 6 Pa s and gap 2 mm. Use the E1 .20 R water grid, 100 µs water step, material substeps up to 12.5 µs and 30 ms duration. Incoming speed and incidence are 21.32 m/s at 31.9°, 16.35 at 15.6° and 13.20 at 24.2°. Departure requires positive vertical speed and recovery of the bottom above still water during a dry gap of at least two milliseconds. V2 uses a line fit to 25 positions from 16–28 ms after ballistic tangency. A uses velocity at departure. B uses the span from the start of the first loaded step through departure.

## Files

* [Trajectory table](r1/r1-table.csv) gives status, event, inputs, endpoints, comparison flags and numerical checks. Status is the process return code. Event records what the history establishes. Blank means unavailable or inapplicable. Hardware load is the last sampled process CPU fraction and throughput is simulated seconds per wall second. Page counts are repeated observations of anonymous pages. Very short runs may have no sample.
* [Curve](r1/r1-curve.csv) gives each accepted step at its midpoint depth. [Bins](r1/r1-bins.csv) integrates impulses in .2 R intervals. Work entries divide losses by qπR² times path length. [Checks](r1/r1-checks.csv) gives signed errors and separate refinement checks. [Compact tables](R1-details.md) collect the matched tests.
* [Pressure](r1/r1-pressure.csv) uses the downward pole and whole spherical bands. [Separation](r1/r1-separation.csv) gives median and extrema of outermost angular witnesses conditional on coverage. Azimuth runs from the leading meridian to the rear in the reflected half-domain. See [the interpretation](R1-steep.md).
* Archived run directories contain the binary name and arguments, solver log, termination code, history, placement, individual cuts, transfer and projection ledgers, geometry diagnostics and shifts as applicable. Results.py compares each local output with its archive copy byte for byte. It checks every accepted rigid prefix, including the volume change after signed window exchange and the integrated surface impulses against body impulses.

## Verification of the final archive

There are 181 attempted histories. Of these, 141 completed prescribed tests (126 are steep), 11 reached their time limit including translating controls, seven exited, and two stopped on a mesh inversion before the extra retreat. The 20 runs from superseded builds are separately marked excluded. All terminal logs and original histories remain available. No active row remains. The [coverage checks](r1/r1-verify.txt) include 20,200 force steps, 630 full intervals, 17,010 pressure records, 7,560 sector records and 2,268 force checks. None of the 26 angle and scheme combinations with complete crossed tests passed the joint rule.

The largest rigid volume residual after signed window exchange was 6.42 × 10⁻¹⁷ m³. Total uncorrected volume can change with the contents of the window. Maximum cut discrepancy was 3.34 × 10⁻¹⁶ N s. The steel and soft momentum residuals were below 3.87 × 10⁻¹⁶ and 2.79 × 10⁻¹¹ N s respectively. The soft relative volume drift was below 1.36 × 10⁻¹⁴. These are internal checks on accepted states, separate from accuracy of the force.

Runs used the assigned portion of job 2135579 on kraken-c10, 48 physical CPUs in domains 2 and 7. The placement driver enumerated allowed physical cores and memory nodes at runtime and took one locked slot per serial worker. One earlier source rendering used kraken-c11. Across 4,831 worker samples the CPU matched in every sample. Of 225,068,944 anonymous page observations, 4,831 were off domain. Five very short controls lacked a sample. Median last sampled CPU fraction was .9991 and median throughput 2.28 × 10⁻⁶ simulated seconds per wall second. The range was 3.67 × 10⁻⁹ to 4.39 × 10⁻⁵ across different tests.

The reduction verified 2,288 run files byte for byte. Once job 2135580 started, I staged the terminal records on kraken-f11, with CPUs 96–191 and memory domains 4–7, and ran R1/Archive.sh through on.sh. This recomputed the force references, all numerical tables and the SVG using the archived histories. It rechecked the binary comparisons and repeated the E1 history comparisons. All regenerated files and the copied replay summary matched their archived counterparts byte for byte. See [the second-node check](r1/r1-recheck.txt).
