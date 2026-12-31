# Reproducing Z3

## Fixed problem and score

The [plan](z3-plan.md) was pushed at 0c0b84cb7 before any Z3 integration. No physical selector between the two laws passed the input check. The literature screen and the information already seen are recorded there.

The nose is a hemisphere of radius R=.02223 m continued by a straight cylinder. Use mass .578 kg, water density ρ=1000 kg/m³, initial U=2 to 6 m/s, gravity 9.81 m/s², time τ=Ut/R and upward force coefficient L=2F/(ρπR²U²) in dimensional force units. Integrate with initial U even as the body moves. With this scaling the only speed parameter in the dynamics is G=9.81R/U². For G=0 remove the gravitational term also from the starting velocity. One free solution per law then covers every speed. U=0 in the run index denotes this control, with 6 m/s retained solely for reporting pressure in kPa.

The [Z2 equations](z2-methods.md) and Rodin element tensor are unchanged. Solve the axisymmetric potential and its Eulerian time derivative separately on a fitted quadratic mesh. Enforce slip and solve the body acceleration with the pressure response. Advect the free boundary by midpoint steps with remeshing. The outlet truncates the sheet. A keeps the entire wet arc to this cut. R requires at least three contiguous negative panel means immediately behind the last panel covering at least two gap widths. Convert that arc through the end into a free face carrying the wall potential. Use slip, further release under negative end pressure and absorption at recontact. Pressure can be tensile. There is no model for the lost tip, gas, viscosity, capillarity or cavitation.

Start at .005 with disk impulse 4(3τ)^(3/2)/3. Include it in fifth 1. Share the start through .2 as in Z2, restart to 1, then continue with a ceiling of 6. No extension reached that ceiling. Join at identical step, motion and integrated counters. A new stage check stops at intrusion beyond .0001 R on the quadratic inner trace, including midpoints. A normal R run also stops at contact above the equator. Check folding, linear residual and cumulative balances. Beyond 1 stop before recording an out-of-tolerance balance. These extra stop checks restrict the reported interval. They do not change accepted step sizes.

[Series.py](Series.py) lists the controls. The base pitch is .025 R, tank radius and depth 6 R, cap .002, displacement .58, start .005. Other Z2 settings include growth .105√(pitch/.04), sixth-difference multiplier .55/64, transition depth .25 and trims .85 gaps, .20 and .30 of travel. Change one item per row unless paired below.

|Tag|Setting|
|:--|:--|
|coarse, mid, fine|.040, .032, .020 pitch|
|step, slow|.001 cap alone, then also .29 displacement|
|wide, start|9 R tank, .0025 start respectively|
|cut, moderate|1.15 or 1.00 gaps with .25 and .33 travel fractions|
|length, late|1.15 alone, or only .25 and .33|
|early, later, last|transition at .20, .30 or .35 depth|
|guard, patch|project inner nodes and trace to the exterior, or require three gap widths|

Moderate is a new supplementary check only for 2 A after cut failed. The primary numerical settings stayed fixed. All main calculations use the cylinder flag. The Z2 released surface was computed as a sphere below the equator. The shared Z2 and Z3 force integrals match exactly.

[Compare.py](Compare.py) differences cumulative midpoint impulse at each fifth boundary, with linear interpolation inside a step. Force tolerance per fifth is max(.08,.2 measured), mean through 1 is 15%, horizontal mean at most .03. At 4 m/s also require nonzero load past 45°, a .05 rolling maximum within 25% of 1.05 and the .5–1 mean within 25% of the measured value. The rolling test evaluates every step boundary and its .05 translate. Last pitch, time and width changes must each stay below max(.05,.1 measured) per fifth or 12.5% for the extra tests.

The [table](z3-table.csv) gives point decisions and signed changes from the base. Variation adds the larger absolute shift at .032 and .020, the larger time shift, tank, start, largest successful trim, largest transition, projection and patch changes. Missing tests contribute no estimate. Flag proximity to a band edge within this sum and missing standard controls separately. A failed run to 1 receives no score. For extensions, accepted means at least one complete additional fifth before stopping. Only those complete bins enter. An unmeasured bin has no verdict.

Use liquid volume anomaly D, upward momentum P, mechanical energy E, wall impulse J, work W, tank plus gravity impulse C and integrated outflow mₒ, Pₒ, Eₒ including trim. In ρR³, ρR³U and ρR³U² units, test ΔD+mₒ, ΔP+Pₒ+ΔJ−C and ΔE+Eₒ−W from the starting solve. Absolute limits are .01, .02 and .02. Below 1e−7 residual is required. Flag pressure below −99 kPa. Also compare with body momentum and work, endpoint pressure quadrature and ring sums. See [balances](z3-budgets.csv). The idealized disk start has no field budget.

## Measurements

Use git show on [revision 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) for the five rigid R2223 files. [Records.py](Records.py) multiplies the acceleration in g by .578 × 9.81. Normalize by ½ρπR²U². Integrate linear hats exactly and check against trapezoids with interpolated ends. With q the nominal speed divided by a candidate speed, integrate q² times the original average from qa to qb. This is piecewise cubic in q. Check the endpoint crossings and interior stationary points over ±2.5% speed. Do not extrapolate or adjust offsets. The [data audit](z3-details.md) explains the trial SD bound.

The supplied frames in film/ use zero-based indices. Supplement them with v frames every five through 280, every frame from 148 to 175 and frame 273. Frame c1200 checks the appearance of a later cavity. On ares decode selected stills from the saved Movie 2 revision with nice 15 or 16, one bound core, two codec threads, one filter thread, gray PGM without temporal interpolation. All overlapping supplied early frames match exactly. No film was rendered.

[Optics.py](Optics.py) uses the central five columns for pole and top and a linear brightness crossing. Estimate the resting line by the centroid of the intensity deficit over rows 625–665. Regress the dry nose on frames 5–135 and wet nose on 195–280 every five frames. Fit simultaneous late speeds on frames 320–600 every 40. Dry widths use rows 300–449. Wet widths use rows from 685 to 108 px above the pole at frames 440–720 every 40. Search outward from 40 px off axis past the body reflection, with thresholds .35, .50 and .65 times the row background at both edges. For each angle register the wall vertically to the measured pole. The deep reference check repeats the lead's single-column pole and radius.

[Surface.py](Surface.py) compares τ=(frame−162)4/(20000 R) with the two bracketing saved surfaces. Linearly interpolate observables in time and along the meridian. Use the outermost crossing at a given elevation. Measure the dark half-width by a three-row median per side, starting 62 px off axis from frame 205 to avoid glints. Subtract the ideal body width at measured immersion (nominal before 195). Ranges include each side around the fitted dry axis and three thresholds. The two-frame sensitivity clips at τ=1. For rise, look 85–91 and 90–96 px from column 242 on both sides, requiring three consecutive rows below 70%, 80% or 90% of the same strip at frame 135. Report the median and range. Frame 175 has just two detections and is excluded from the rise plot. The root proxy minimizes r+z along the descending face. Use local quadratic refinement for the calculation and reject an observed endpoint minimum in the 16–46 px window. An apparent edge has no unique conversion to liquid thickness in the presence of air.

## Forced histories for the inverse question only

Restart from the preceding attached checkpoint. At the first full step at or after the requested time expose the arc starting at the nearest panel boundary. Reject unavailable arcs and those shorter than three panels. Preserve potential, solve again and continue to 1. For forced cases only, [Flow.py](Flow.py) uses cylinder geometry for projection, recontact and tangential speed if the contact reaches the straight side. No other forward parameter changes.

1. The pilot inverse and corrected inverseSide scan τ=.30 to .95 by .05 and angles 45° to 85° by 5°. The pilot excluded contact above 90°. Only inverseSide tests the full available geometry. Both allow unrestrained Z2 retreat after onset.
2. In inverseBound, restrict further release to negative terminal panels whose lower edge is above the imposed angle. Continue slip and recontact. Scan .30 to .65 by .05 and 58° to 86° by 2°. The imposed limit can differ from actual contact by panel spacing and motion.
3. At .55 use centres 80° and 76° respectively. Test five initial limits from centre −.5° to centre +.5°, eight final limits from centre +1° to centre +2.75° by .25°. Change at .8 in refine and linearly over .75–.85 in ramp. The controls phase tests constant and abrupt histories. Focus refines in .025° steps. Select the smallest maximum absolute late error among completed band hits. Repeat those targets across eight controls in witness and all nine settings with projection in projection. [Campaign.py](Campaign.py) gives the grids. The angle increments describe the search, with no claim of corresponding experimental resolution.

## Archive and replay

Branch skipping-ball-axis, examples/PDEs/SharpEntry. The archive is /hoyt/keckj/splash-axis/z3. Use a fresh directory on an allocated node. Keep the archived directories read only. SHA256SUMS covers all regular files except itself. The wrapper Z3-on.sh is the campaign copy of on.sh. Z3.sh is specific to job 2137241. The batch launcher discovers allowed physical sibling sets by memory domain. Each worker uses strict CPU and memory binding before Python imports. Two slots remain for checks. [Placement](z3-placement.csv) has 5,237 and 5,188 samples on nodes 6 and 7, with no observed CPU mismatch. Local anonymous page counts are 59,672,624 of 60,097,506 and 59,213,819 of 59,676,500 summed over samples. Median prefix CPU fractions were .9985 and .9983, throughputs 40.73 and 40.50 steps/s. Rates use step differences and wall time including polling.

For a replay in an isolated, bound shell with the same Python 3.13, NumPy, SciPy and Triangle installation as Z2, set Z3 to the archive and scratch to a fresh node-local directory. Use only verified checkpoints.

    (cd "$Z3" && sha256sum --quiet -c SHA256SUMS) || exit 1
    export Z3 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    cd "$scratch"
    cp -a "$Z3"/{code,film} .
    cp "$Z3"/inputs/* .
    mkdir out
    tar -xzf "$Z3"/runs/histories.tar.gz
    export PYTHONPATH=$PWD:$PWD/code
    python3 -m zipfile -e triangle*.whl .
    bash code/VerifySeries.sh
    python3 -B code/Charts.py
    for f in out/z3-*; do cmp "$f" "$Z3/$f" || exit 1; done

The archive stores run arguments, histories and the source at each phase under runs/PHASE. For a single case set SNAP to a fresh prefix, run python3 -B runs/PHASE/src/Series.py with the tokens in the case args file from scratch and redirect stdout. The fifth token references a predecessor checkpoint or a dash for a fresh start. [Verification](VerifySeries.sh) rebuilds the tables and replays four continuations. [ArchiveSeries.sh](ArchiveSeries.sh) compares the packed files and seals the shared results.
