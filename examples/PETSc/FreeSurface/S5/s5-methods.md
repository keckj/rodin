# How to reproduce S5

The [plan](s5-plan.md) was pushed at b24ba666a before the first run. Start from 84cbbc5e0 on skipping-ball-soft. The [source review](s5-sources.md) keeps the measured contact and computed clocks separate. The [log](s5-status.md) records the node transfer, added diagnostics and interruption.

## What changes

Use [S1 coupling](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S1/s1-methods.md), [S2 water](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S2/s2-methods.md) and [S3 events](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S3/s3-methods.md) unchanged. [Instrument.py](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/Instrument.py) edits two headers only under node scratch. It passes the minimum chart extent from the environment and calls [Sectors.h](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/Sectors.h) on accepted output. Four repeats check the original histories at .0625 and .05, 25 μs, minimum radius 4 R and N4.

The two launches use A at 16.35 m/s down 15.6° and B at 13.2 m/s down 24.2°, starting 2 mm above water without spin. Each run lasts 30 ms from initialization. The reflected Rodin P1 ball has R = 26.2 mm, density 937 kg/m³, shear modulus 12.3 kPa, bulk penalty 64 G and viscosity 6 Pa s. The N4, N6 and N8 half meshes have 3,072, 10,368 and 24,576 tetrahedra. Density stays fixed. Discrete full masses are 68.00, 69.41 and 69.92 g. The mesh effect therefore includes changing inertia.

Use Rodin line elements on the translating water grid, density 1,000 kg/m³. Apply 9.81 m/s² to the ball. Retain the high-speed approximation in water, slip, donor remap, scheme 35 and both pressure and film stages. Vent requires positive bulk pressure for film attachment and excludes net pull. Retain the material substep cap of 12.5 μs and S3's iteration limits, capacity guard and ray tests. No measured velocity or timing enters a load.

[Batch.py](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/Batch.py) gives both shots at each of 27 settings. Here h is in radii, steps in μs and shell sizes are minima in radii. Use initial radial pitch 2h unless specified. The chart has minimum extent 2.4 and grows by a factor 1.16 past 1.6. Radial growth starts at the wall. Each line ends at the first point reaching its minimum.

|Label|Change|
|---|---|
|base|.05, 25, 4 R, N4|
|coarse, pitch, finer|From base change h to .0625, .04, 1/30|
|half, quarter|From base use 12.5, 6.25|
|size8, size10, size12|From base use 8, 10, 12 R|
|mesh6, mesh8, chart|From base use N6, N8 or chart 6|
|angular40, angular|From base change only angular pitch to .04, 1/30|
|layers40, layers, radial|From base change only radial pitch to .08, 1/15, .05|
|joint|1/30, 12.5, 12 R, N6|
|h50, h40|From joint use .05, .04|
|t40, t33|From joint use 25 at .04 and 1/30|
|short|From h40 use 6.25|
|r8, r10, n4, n8|From joint use 8 R, 10 R, N4 or N8|

The shell extends laterally and downward. Its actual outer radius L also changes how the mesh deforms. A radius s receives the wall displacement times (L−s)/(L−1), subject to the capacity guard. Moving the boundary changes this weight even at fixed h. At .05 the four actual sizes are 4.085, 8.167, 10.860 and 12.538 R. At 1/30 they are 4.444, 8.692, 11.494 and 13.240 R. The port check measures the fraction of total absolute impulse at wall supports touching angular boundaries.

## What the outputs mean

Sort wall supports by the angle between the unit area normal used for pressure and forward horizontal. A sector moves over the deformed ball. It is neither a set of fixed material labels nor a cap measured from the instantaneous velocity. Each 15° band includes its lower edge, with the final band including 180°. Let J be the pressure plus film impulse into water at a support, in units of ρR³U. Add 2ρR³U times (Jx, −Jz) for the mirrored braking and lifting impulses on the ball. A signed rear contribution can reduce braking. Sum the norms before cancellation for the scalar impulse. Divide by the step length for step forces. Means cover the first loaded interval start through departure, including gaps. The [sector table](s5-sectors.csv) includes overlapping subtotals. Sum only the twelve disjoint rows per run. Pressure area uses positive pressure, wet area uses post-transport fill times wall area. Neither resolves the last visible sheet.

The start is the left edge of the first step with positive scalar impulse. Departure is a loaded right edge with upward centre speed followed by at least 2 ms unloaded and bottom clearance in that gap. A uses horizontal and upward centre velocities there divided by incident horizontal and downward speeds. B uses the elapsed span. The 99% clock ends at the first step reaching that share of scalar impulse through departure. Interpolate the height of the lowest material node linearly at both plane crossings. Record rising return from initialization, from first load and from downward crossing. The post-return impulse excludes the whole crossing step. No threshold was chosen by comparison with B.

[Reduce.py](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/Reduce.py) uses a local copy of S3/Reduce.py with the input checks and actual sizes extended to the variable chart and radial pitches. It independently locates events from sector sums and step indices. At every step reconstruct the velocities as incident velocity plus (−brake, lift) divided by mass and subtract gt vertically. Use S3 balances including gravity, accepted deformation work, projection, mixing and exports. Scales are ρR³, ρR³U and ρR³U². The [energy table](s5-energy.csv) gives step extrema on end rows and cumulative values for each event. Apply the [planned limits](s5-plan.md). An invalid balance, fold, missing event or incomplete run precludes a score.

## One estimate per quantity

Use joint directly. For each observable take the larger absolute pitch increment at the two steps and the larger absolute step increment at the two pitches on t40, t33, h40 and joint. Add both to the absolute r10 to joint shift and the larger absolute increment from n4 to joint or joint to n8. Floor the timing total at .0125 ms. This sensitivity estimate allows the shifts to reinforce one another. It does not bound unobserved refinement or include experimental uncertainty. The earlier pitch, r8, short, chart and separated pitch checks diagnose the trend.

Require the crossed span, separate radius and solid shifts and summed error each within .020 per ratio or 1 ms. The interval about joint and all checked values must be inside the band for a pass, or outside on one side for a failure. Otherwise report undecided. The [decision rows](s5-decisions.csv) distinguish a conditional timing comparison from the verdict on the experiment. [Signed increments](s5-changes.csv) are end minus start.

## Replay on Kraken

Check oarstat -u. Use an allocated node with explicit JOB and NODE. Set a fresh store and scratch path in copies of [on.sh](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/on.sh) and [Run.sh](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S5/Run.sh). Keep the sealed archives read only. The wrapper assumes the worktree and astra paths in the assignment. Run ./on.sh --s5 sync from the work directory. For each action use

    ./on.sh --s5 'bash src/examples/PETSc/FreeSurface/S5/Run.sh ACTION'

Use init then instrument on the build node. It takes the S3 stack and N6 mesh and the S1 N4 and N8 meshes. The S5 archive also contains all four inputs. Stage any additional node with stage. D1/placement.py reads allowed memory domains and CPU masks and chooses one hardware thread per physical core. The batch binds each serial process to one CPU and its local memory domain before loading meshes. Placement samples record observed CPU, local and remote anonymous pages, processor utilization and output rate. They count repeated observations. The one-time spread action used on c37 redistributed CPUs among L3 caches inside each domain. Run it only on a dedicated node with available cores and no further launches while those cases run.

For a replay without the early interrupted copies, use these batches on nodes with sufficient slots. Monitor with progress and run compare on each node after completion.

    batch coarse base pitch half quarter size8 size10 size12 mesh6 mesh8 chart radial
    batch finer h50 h40 joint t40 t33 short r8 r10 n4 n8
    batch angular layers angular40 layers40

On the analysis node stage the source including examples/plot_style.py and brand/fonts in the scratch src tree and unpack the archived Python wheels from reading into scratch reading. Use reduce early for completed cases or reduce final for all. The program reads completed records from a scratch copy. Earlier interrupted paths and the snapshots from after reboot are prefix checks only. Collect via ./on.sh --s5 collect, place the reports beside the programs and sync. Use seal once after verification. Check MANIFEST.sha256 from the archive root on an allocated node.

## Reading diagnostics

A completed run with sound balances can still have multiple intersections of a radial ray with the ball. S3 rejects the history if either the water solve or the accepted endpoint detects this. See first_fold_ms and the separate water and endpoint columns. All rows after the first such step are diagnostic. The sector and increment files include eligibility flags. The decision file gives the same arithmetic sensitivity for a complete set containing folds, identifies the affected settings and blocks a verdict. The point column only compares the central number with the band. Crosses on the plot flag ineligible runs.

The [early loads](s5-early.csv) are an additional diagnostic prompted by the first B folds. Integrate both shots from initialization to 5 ms, shortening the window for every setting to the last common 25 μs grid point before the earliest fold if necessary. This compares the same times within each shot and excludes the entire affected step. The mean here includes the approach through air. The decision rule and departure integrals stay unchanged.

After finding a long A tail at 25 μs, I split the braking integral at 15 ms from launch. The after15 columns integrate the remaining steps through departure. This fixed cut compares equal times near A's first return. It does not enter any score. The last_plane_return_ms column records the last rising crossing if the bottom passes the plane more than once. All comparison clocks still use the first rising crossing.
