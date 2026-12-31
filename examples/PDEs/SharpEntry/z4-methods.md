# Reproducing the cap tests

The [plan](z4-plan.md) was pushed at 382894c8c before the first cap run. The lead's fifths were visible. No target force or release time enters the integration. The [log](z4-status.md) records the failed pilots and the later controls.

## Geometry and measurement

Use [Antolik et al. v3](https://arxiv.org/pdf/2304.08672v3), especially §§2–3, Fig. 3 and Appendix A. Run `python3 RimFigure.py paper.pdf` with Poppler to check the axis and dashed paths in Fig. 3b. The nominal cap radius is R=.02964 m, mass .537 kg, cylinder radius .022225 m and water density ρ=1000 kg/m³. Assume a sharp direct join. Its profile in units of R is (sin θ, 1−d−cos θ) up to θₑ=asin(.022225/R), then a straight side. Here d is downward penetration and z points up from still water.

Use initial U throughout. The time is τ=Ut/R and the coefficient of upward water force F is L=2F/(ρπR²U²). Keep the authors' clock and free-fall subtraction. Multiply the published mean in g by 9.81 times mass in kg before scaling. The [18 files at 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) comprise the three rigid R2964 records and R2223 rigid and k21600 alpha012 and alpha024 at 2 through 6. [CapRecords.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/CapRecords.py) integrates the linear interpolant over every complete .2. Check trapezoids against integrated basis functions. Use the same nonnegative weights on the pointwise trial SD for an upper bound on the SD of a trial average over that interval. No extrapolation or baseline change.

For R=.02223 m use .578 kg rigid, .592 kg for both stiff proxies to reproduce the brief, then the typical assembled masses in the [surface audit](z4-surface.md). A stiff signal measures trailing-body deceleration. [Ringing.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Ringing.py) fits a sinusoid plus a cubic B-spline trend to the whole aligned mean. Choose frequency by least squares over 1200–3800 Hz in 5 Hz steps. Space the trend knots uniformly at about three estimated axial cycles. For the undamped oscillator integral use the difference of endpoint slopes divided by angular frequency squared and window length. Fit the slopes locally with a quadratic plus sine and cosine within one cycle either side, cropped at the ends. Repeat at .75 and 1.5 cycles and at the nominal frequency. Independently average over one centred fitted period by two-point Gauss integration between all data crossings of the moving window ends. Use full support only.

Vary q=nominal/actual U over 101 equally spaced values from 1/1.025 to 1/.975. Scale the average on [qa,qb] by q². Also shift by one sample (±50 µs). For the stiff contrast combine the two perturbations independently by record, holding the same shift and speed for both windows of each late/early ratio. Missing negative times exclude backward shifts of the initial window. These are sensitivity tests.

## Axisymmetric calculation

[Flow.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Flow.py) retains the [Z2 equations and discretization](z2-methods.md). [Cap.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Cap.py) supplies R, scaled mass m=.537/(ρR³), G=9.81R/U², the event and the pin. Solve harmonic velocity potential and its Eulerian derivative on a fitted quadratic meridian mesh with the Rodin tensor. Solve for free recoil including added mass. Use gravity in the water and body. Start at τ=d=.005 with disk impulse J₀=4(3d)^(3/2)/3 and downward speed V=1+Gd−J₀/m. Include J₀ in fifth 1 only. Liquid balances begin at the first resolved state.

The moving cut retains a finite part of the rising jet. Its angle is the contact proxy. At every full state strictly below the rim run Z2's original pressure test. It needs three negative panel averages just behind the terminal panel with the contiguous negative patch spanning two gaps. Record a trigger and discard its proposed release if it precedes the lip. Until the first trigger the two evolutions coincide. On first crossing free the overshoot strip on the smooth continuation, interpolating the wall potential by cubic spline to at least four nodes starting exactly at θₑ. Pin at that angle in both midpoint stages. Do not prescribe a dry arc, project nodes, or allow the contact to climb the side.

At the lip estimate finite relative slip q from the backward quadratic derivative of φ on the last wall panel plus V sin θₑ. Use q times the tangent minus V times the vertical unit vector as the velocity for the free pressure condition. Advect the endpoint itself with the solid, so its potential rate is (V²−q²)/2−Gz by Bernoulli and the chain rule. The other free nodes move with water. There is no singular pressure value imposed at the junction. Integrate every panel with four interior Gauss points and keep tension. Check the last panel, slip and signed pressure under refinement. The corner controls change only the endpoint potential rate.

Use the Z2 graded spacing, growth increment .105√(h/.04), cubic spline redistribution, sixth difference factor .55/64, relative transport through the cut and explicit trim outflow. Rebuild at midpoint. Limit Δτ to .002 and .58 times the smallest ratio of chord to one plus speed. The primary pitch h=.025, tank radius and depth 6, attached retention .85 gaps, transition depth .25 and attached and detached trim fractions .20 and .30. At the primary crossing the attached trim limiter has yet to act.

|Tag in [Series.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Series.py) or [Cap.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Cap.py)|Change from primary|
|:--|:--|
|coarse, mid, fine|h=.040, .032, .020|
|step, slow|Δτ cap .001 alone, then also displacement multiplier .29|
|wide, start|tank 9 by 9, or start .0025|
|length, late, cut|1.15 gaps, trim fractions .25 and .33, or both|
|early, later, last|transition at .20, .30 or .35|
|short, seed, long|wait for .15, .30 or .60 h of strip|
|interior, cubic|linear extrapolation from two preceding panel means, or cubic through the last four wall nodes|
|earlySeed, insideSeed|early or interior with .15 h of strip|
|fineAlt, finer, ultra, ultraWide|6 m/s pitches .018, .016, .014, .014 with tank 9|
|fineWide, fineStart, fineStep, fineSlow, fineCut, fineLate, fineEarly|h=.016 with the corresponding setting above|
|fineSeed, fineTransition, fineInside, fineSlowSeed, fineCubic|h=.016 with short, earlySeed, insideSeed, slow plus short, or cubic|
|fineMod, fineLength|h=.016 with 1.00 gap, with and without the late trims respectively|
|fineJet, fineJetSmall|h=.016, detached trim .27 or .31|
|ultraTwelve|h=.014, radius and depth 12|
|tank, tankFine, tankFiner|radius .5 m, depth 1 m, pitches .025, .014 and .012. Double side subdivisions for twice the depth. Last pitch only at 6. Suffix Seed adds a .15 h strip, also on ultraTwelve.|

The unscored pilot used the derivative of φ+Vz on the free spline with .30 h seed, also .15 and .60, and a wall derivative check. Subsequent wall and direct pilots checked .040 and the first crossing without a minimum strip. Archived phase sources give the precise settings. The last two tank rows are supplementary checks after scoring.

## Budgets and decisions

Share matched prefixes to .2. Continue to 1 then toward 10 or the first stop. Enforce 100000 steps, Δτ ≥1e−10 except final clipping, positive mapping, pin error ≤1e−8 degrees and intrusion ≤.0001 R on the quadratic inner trace nodes. Reject cumulative defects reaching .01 for volume or .02 for momentum or energy. A rejected state contributes no interval. A continuation needs a complete additional fifth. [CapReport.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/CapReport.py) verifies the join, finite histories, linear residual <1e−7, ring sum and recoil. Flag gauge pressure below −99 kPa.

With D, P, E the liquid volume anomaly, upward momentum and mechanical energy **including integrated outflow**, check ΔD, ΔP+ΔJ−C, ΔE−W. J is upward body impulse from the water, C tank plus liquid gravity impulse and W work into water. Units are ρR³, ρR³U and ρR³U². [Interval budgets](z4-budgets.csv) omit the disk impulse except in L. Compare impulse with recoil and a separate trapezoid of endpoint forces. The score uses the change in cumulative midpoint J times 10/π with linear interpolation at fifth boundaries. Horizontal load vanishes by symmetry.

Require each absolute error ≤max(.08,.20 times reference) and mean error ≤15% through 1 and on the complete overlap. The primary result uses .025 through its last full fifth. At 6 use .016 for 11–13 and check the whole record at single pitch too. Require changes from the nearby pitches, step and width ≤max(.05,.10 measured) per fifth. When a wide run stops, compare widths at a matched finer pitch. [ConfirmCap.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/ConfirmCap.py) independently integrates the piecewise linear observed acceleration to velocity and depth. Start at unit speed with zero penetration and use scaled acceleration G times one minus the record in g. It recovers the fifths from the velocity change and checks crossing of the inferred rim height. The [table](z4-table.csv) gives every available L and signed change. Variation adds the largest available absolute change per family for pitch, step, width, start, trim, transition, strip and derivative. Flag a band edge within that sum. The .040 and supplementary tanks are separate. Missing comparisons have no imputed effect.

## 3D cap entry

Use skipping-ball-soft at e48296086. The comparison grids and loss diagnostics come from s2-plan.md and s2-final.md in rodin-splash-soft-work/astra. [CapWater.cpp](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/CapWater.cpp) builds an initial shell for the rigid cap. Intersect each unit ray s from the sphere centre with the sphere for −s_z ≥ cos θₑ and with the cylinder at radius .749831309/√(s_x²+s_y²) along the ray otherwise. Apply S1 Shell::trial and metrics once before the initial inventory. Recompute capacities, faces, conductances, wall level and the original linear partial fill from cell heights. The trial duration 1 only computes unused sweeps. No shape change, film seed, imposed pin or later remap of the geometry. The tensor chart represents the edge by faces through neighbouring intersections. The rim need not coincide with a row.

[Z4Water.sh](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Z4Water.sh) builds the original PowerEntry target and then the cap driver with a declaration and one initialization call in Water.h. Power.h and Shell.h are unchanged. The archive has the patches, binaries and original files. The first 64 starts failed before a time step because the driver supplied empty output arrays for capacity and sweep. The corrected driver allocates both at node count. Retain the failed pilot outside the comparisons.

Use S2 dual pressure, donor transport, both projection stages, scheme 35, skin 0, gap 0, vertical angle 90°, free translation at U=4 and 6 through 1.8 and 2.6. Mass, cap and density match Part A. The original drop mode applies gravity to the body. The separate hydrostatic head in Water.h is confined to still mode. Part A includes gravity in the free surface equation as well. Keep all four film laws. Off forbids net tensile traction, vent also requires positive pressure, bound allows a 99 kPa deficit and on allows unlimited film tension. The bulk projection stays compressive. Test these as separate hypotheses.

[WaterBatch.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/WaterBatch.py) sets radial pitch 2h, minimum outer radius 4, angular patch 1.6 and geometric growth 1.16 outside the patch and in radius. The stereographic half chart spans ±2.4 and 0–2.4 or more to finish a step. Also run a requested 9.2 extent. At chart distance s the height on the cylinder is 1+.749831309(s/4−1/s). The minimum height along the exposed perimeter for 9.2 is at least 2.64 R. The longer chart tests truncation in the late windows.

|Batch|Pitch h/R|Step|Chart|
|:--|:--|:--|:--|
|vertical, soft settings|.125, .10|50 and 25 µs at each|2.4|
|vertical, half and softFine|.0625, .05|25 µs|2.4|
|vertical, steel and finer|.04 and 1/30|.010 and .005 in τ respectively|2.4|
|separate, finerSpace and finerTime|1/30 and .04|.010 and .005 in τ respectively|2.4|
|tall|.125, .10, .0625, .05|25 µs|9.2|
|tallTransfer|.04|.010 in τ|9.2|
|outer|.10, .05|25 µs|2.4, outer radius ≥8 R|

Shorten only the terminal step. [WaterReport.py](https://github.com/keckj/rodin/blob/856ef6bde6a62bd25e320cf86d174cea5e96a106/examples/PDEs/SharpEntry/WaterReport.py) integrates lift and drag, which are already full step impulses including the reflected half. Interpolate cumulative impulse at each fifth boundary. Apply the same bands and means twice, first against the data then using Part A as reference. Require horizontal mean magnitude ≤.03. Report step and pitch differences separately against max(.05,.10 measured). Compare changes on matched pairs only.

Require mass, x and z momentum, energy, overfill, graph and film identities, split work, mixing and body checks below 1e−7. Each pressure, film and mixing loss must be ≥−1e−9 per step. Sum the absolute pressure and film losses separately and add for gross projection loss. Sum absolute mixing losses separately. Compare the same film law and speed at fixed final time. Check total fluid work against wall work less projection loss and half-kick corrected pressure plus film work against whole-step wall work. The correction subtracted per step is G Δτ times upward impulse divided by two. Check body recoil and kinetic energy with gravity work at mean pre/post velocity. No adjustment of forces from these balances.

## Replay

The archive is `/hoyt/keckj/splash-axis/z4`. Verify SHA256SUMS at its root on an allocated node. Copy inputs, code, style and runs/histories.tar.gz to fresh node-local scratch. Extract histories there. Copy three/runs to water, create out, unpack the Triangle wheel into the scratch root and set PYTHONPATH to that root and its code directory. Use Python 3.13.5, NumPy 2.2.4, SciPy 1.15.3 and Triangle 20250106. Set one thread per process for BLAS, OpenMP and MKL. Bind CPU and memory before initialization.

For a new axis run read the five arguments in runs/phase/case/args and use the exact runs/phase/src/Cap.py. The last argument points to the parent state or is a dash for a fresh start. SNAP gives a new checkpoint prefix. [ReplayCap.sh](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/ReplayCap.sh) exercises representative cases with the archived parents. Use the same relative paths for identical exception logs. A nonzero extension exit is expected at the first failed check. The worker log and last recorded time distinguish each stop.

For a complete reconstruction of the PowerEntry build see Z4Water.sh. Extract three/soft.tar.gz into the fresh src tree and overlay three/stack.tar.gz in its parent. The latter contains stack and src/third-party. Adjust the recorded absolute prefix in the pkgconfig files for the new node-local scratch path. To rebuild with the archived sources, use the build action followed by cap and tall. The init action was for staging the original dependencies. With the archived compatible binaries set LD_LIBRARY_PATH for the stack as in the script and run three/CapWater or three/tall in an empty directory with the matching input on stdin. Compare trace.csv and log. [ReplayWater.sh](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/ReplayWater.sh) uses the recorded executable paths on the original node. The five batch commands after building cap and tall take the following arguments.

    batch vertical
    batch tall h0.125us25 h0.1us25 half softFine
    batch separate finerSpace finerTime
    batch tallTransfer steel
    batch outer h0.1us25 softFine

Run CapRecords.py, Ringing.py, CapReport.py, ConfirmCap.py and WaterReport.py from code in that order with the scratch root as working directory. Then run `bash code/PlotCap.sh` with Z4 pointing to the archive. Keep the archived style files and wheels beside the inputs for a reproducible SVG. Compare out with the archived tables and figure. The original [on.sh copy](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Z4-on.sh) and [Z4.sh](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/Z4.sh) are guarded for this campaign. Use new paths and the replacement allocation for a new campaign.

## Film area check

[CapFaces.py](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/CapFaces.py) reconstructs the original S1 dual corners from the pitch and chart limits. Use the same oriented diagonal cross products, including reflection. Check total projected area, upward-facing area and maximum wall height against the log for each run. Count the whole area of every face with even one corner on the spherical part in capOrMixed. All remaining faces have four side corners. Subtract capOrMixed from recorded film area and clip at zero to obtain a lower bound (filmBeyond) on the flagged area of those side faces. The flag counts whole dual faces even at partial fill. Zero lower bound leaves the distribution undetermined.

## Archive and placement checks

The [main CSV](z4-table.csv) gives the Part A decision first. Each L_ column is a control value and d_ is its signed difference from computed. The 40 S2_ columns give the standard chart by setting and film law. See [3D results](z4-water.csv) for the force and energy flags, [3D fifths](z4-water-fifths.csv) for every comparison and [paired changes](z4-water-changes.csv) for the first setting minus the second. Empty cells indicate missing support or an inapplicable check.

The code links refer to the committed SharpEntry directory. The archive includes the same programs in code. The placement helper discovers allowed CPUs and memory domains, respects sibling sets and interleaves one serial worker per free physical core across domains. The axis launcher leaves the first two slots free. File locks prevent double booking. Each child runs under strict physical CPU and memory binding before solver startup. Rates use step increments and elapsed time including polling. The 3D sampling file includes launcher startup. Use samples with trace bytes written to test solver placement and report the earlier count separately. Anonymous pages are accumulated per observation.

On the compute node, VerifyCap.py checks each delivered mean and force decision. ArchiveCap.sh verify regenerates the data and figure, compares each file and checks all joins. Its runs action compares the tar file against local histories before transfer. CheckWater.sh compares the 3D files against the executing node before release. The seal action compares reports and code copies and verifies SHA256SUMS at the archive root.
