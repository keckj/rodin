# V2 with the N=12 ball

**No single input brings V2 to the measured speed and elevation.** All fourteen primary runs reached 30 ms.

![Velocity and elevation compared with the V2 reading limits](q9-exits.svg)

## Nominal shots

The three computed exits miss the film. Times are from ballistic tangency except for the cost column. The first and third rows use the two standard water settings. The middle row separates the time change from the pitch change.

|N=12 water / step|Braking|Lift|vx|vz|Speed|Elevation|Vector error|Last wet ms|Wall s|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.20 R / 100 µs|7.630|17.404|10.470|5.920|12.028|29.49°|1.947|14.22|5,633|
|.20 R / 50 µs|7.145|17.457|10.955|5.973|12.478|28.60°|2.406|13.87|4,863|
|.15 R / 50 µs|7.246|17.375|10.854|5.891|12.349|28.49°|2.326|13.97|5,879|

Velocities, velocity errors and impulse per mass are in m/s. Holding .20 R fixed and halving the maximum water step changes speed by +0.450 m/s and angle by −0.88°. Holding 50 µs fixed and reducing the pitch changes them by −0.128 m/s and −0.11°. The time control also needed 468 material retries. The two standard shots needed none. These differences are sensitivity checks, without a continuum extrapolation. Against the accelerated N=4 control on .20 R at 100 µs, changing to N=12 moves the computed speed by +0.122 m/s and the angle by −0.13°. The fixed-pressure trend cannot simply be added to the coupled exit.


## Shear modulus

All six changes increase braking and decrease lift. The closest speed at .20 R occurs at twice the nominal modulus, but that shot is 10.01° too flat. At three times the nominal modulus the .20 R braking nearly equals the film target while the lift is short by 2.83 m/s. A match requires both components.

|Water|G in kPa|Braking|Lift|vx|vz|Speed|Elevation|Vector error|Last wet ms|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.20 R|17.22|8.183|17.094|9.917|5.610|11.394|29.50°|1.567|13.42|
|.20 R|24.6|8.597|16.301|9.503|4.816|10.654|26.88°|1.871|17.72|
|.20 R|36.9|9.476|15.113|8.624|3.629|9.357|22.82°|2.824|17.82|
|.15 R|17.22|7.833|17.223|10.267|5.740|11.762|29.21°|1.816|13.12|
|.15 R|24.6|8.208|16.590|9.892|5.106|11.132|27.30°|1.868|17.37|
|.15 R|36.9|9.075|15.548|9.026|4.064|9.898|24.24°|2.428|16.77|

The last contacts in the 2× and 3× cases enter the 16–28 ms comparison window. The sum of absolute velocity increments from water after 16 ms is at most 0.034 m/s. As a sensitivity check, keep only the original stations at or after the last contact, leaving 21–23 points. The resulting speeds and elevations differ by less than 0.005 m/s and 0.06°. None is close to the elevation band. All six primary fits above use the full original window.

## Solid viscosity

At 12 Pa s the speed falls by 0.673 and 0.664 m/s on .20 R and .15 R water. Elevation changes by −0.22° and −0.39°. Repeating 6 Pa s at the smaller cap changes speed by 0.008 and 0.001 m/s, and elevation by −0.03° and +0.003°. Use those repeated runs as the reference for removing viscosity.

|Water|Pa s|Cap µs|Braking|Lift|vx|vz|Speed|Elevation|Vector error|Last wet ms|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.20 R|12|12.5|8.194|17.034|9.906|5.550|11.355|29.26°|1.590|14.12|
|.15 R|12|12.5|7.792|16.988|10.309|5.504|11.686|28.10°|1.957|13.82|
|.20 R|6|3.125|7.620|17.402|10.480|5.918|12.036|29.45°|1.958|14.22|
|.15 R|6|3.125|7.246|17.376|10.854|5.892|12.350|28.50°|2.326|13.97|
|.20 R|0|3.125|7.216|17.691|10.884|6.208|12.530|29.70°|2.301|14.62|
|.15 R|0|3.125|6.941|17.679|11.159|6.195|12.763|29.04°|2.575|14.62|

At .20 R and 50 µs the extra zero-viscosity run gives 12.925 m/s at 28.81° against the 6 Pa s control at 12.474 m/s and 28.61°, both at a 3.125 µs material cap. On the two standard grids, removing viscosity raises speed by 0.494 and 0.413 m/s and elevation by 0.24° and 0.54° against the matched controls.

## Measurement and decision

The film centre fit gives horizontal and upward speeds of 8.597 and 6.453 m/s, or 10.749 m/s at 36.89°. The corresponding inferred braking and lift are about 9.50 and 17.94 m/s. At the specified launch and fixed scale, the reading variants span 10.72–11.04 m/s and 36.61–37.61°. The wider camera scenarios give 9.43–12.24 m/s and 35.80–38.39° and also change the incoming speed or angle. They are sensitivity ranges, without a probability interpretation.

Use the fixed-scale bands jointly on both grids as the test for an eligible physical input. Also check the wider ranges. The computed velocity comes from linear fits to mass-centre positions at 25 half-millisecond stations from 16 to 28 ms after ballistic tangency, 0.177507 ms after release. Check for contact through that interval. The film tracks the outline centre. Velocity error is distance from the film vector in m/s. The computed water impulse per mass reverses the forward sign and excludes gravity.

## One change per comparison

The quadratic solid missed the [orientation test](QuadraticBall.md). All primary shots therefore use the existing P1 displacement, one volume multiplier per macroelement, N=12, standard orientation. This is the requested fallback. Q3f found that N=12 was within 5% of N=14 in that orientation under a fixed pressure. Rotation still mattered even at N=14. The results here cannot establish orientation-independent convergence.

Keep R = 26.2 mm, density 937 kg/m³, 12.3 kPa, 6 Pa s and a 64G volume penalty unless a row specifies a change. Use the actual mesh mass of 70.291 g, compared with 67.998 g at N=4. This means refinement also changes the polyhedral mass. Use V2 at 21.32 m/s, 31.9° down, zero spin, 2 mm gap, seed zero, explicit donor transport, normal rounding multiplier one, height correction off, slip, unilateral contact, suction off and no tangential impulse. Each target history lasts 30 ms from release.

* Water spacing .20 R uses 100 µs steps. Repeat nominal at .20 R with 50 µs to isolate time, then compare with .15 R at 50 µs for space. The standard .20 and .15 columns change both. Compare material inputs **within** a column.
* A shear multiplier scales elastic stress and energy, including the volume penalty in fixed proportion. It leaves physical viscosity, gravity, mass and the reference units alone. Test 1.4, 2 and 3 independently at 6 Pa s. See the [material evidence](SiliconeModulus.md).
* Compare 12 Pa s with 6 Pa s at the nominal modulus and 12.5 µs material cap. For 0 Pa s use 3.125 µs as in Q5. Repeat 6 Pa s at that cap to isolate viscosity from the cap change. All variants retain the same stage convergence test. A smaller accepted interval after rejection is recorded separately.

## Numerical controls

The original N=12 jobs started with the existing executable. A material step rejection stops that version. The additional runs log rejected material intervals, halve them at most ten times, and return on aligned ticks within each water step. Loads are constant over the water interval. The midpoint lever arms are weighted by actual duration. Each contact trial begins at the same old solid position and velocity. Anderson depth six, the 160 iteration cap and the 10⁻¹⁰ stage tolerance are unchanged.

For the long sweep a separate build groups stress assembly by cell and gathers each vertex's forces on its own NUMA domain. It reuses the previous contact trial's midpoint velocity, pressure impulse and predictor factor at the same material subinterval. The diagonal is refreshed at each trial and the current constraint and stress are reassembled at each iteration. A rejected warm start is retried cold before subdivision. This is an iterative solver change. The contact refinement guard rises from 72 to 288, and the linearized sweep guard from 20,000 to 80,000. The gap criteria stay at 0.001 and 0.0001 water pitches respectively. No accepted step can bypass the original residual tests. The campaign build is archived separately. It is not the default Rodin solver.

The diagnostic sequence below keeps the N=4 physics and .20 R water fixed. Differences are maxima of the velocity-vector distance over 301 history rows against the indicated preceding control. The original executable gives a point of comparison for the recompiled default.

|Run|Speed m/s|Angle|Maximum difference m/s|
|---|---:|---:|---:|
|Q7 donor|11.905|29.61°|—|
|Rebuilt default|11.911|29.62°|.0090|
|Explicit unit shear and rejection recovery, no rejection|11.911|29.62°|0|
|Threaded assembly|11.924|29.62°|.0146|
|Reuse across contact iterations|11.906|29.61°|.0202|
|Higher guards|11.906|29.61°|0|

The compiled variants differ numerically. The final accelerated N=4 history differs from Q7 by at most 0.00484 m/s. Higher guards alone left all non-timing columns unchanged over this shot and the common first 1.5 ms of the N=12 control. Full N=4 agreement between the explicit unit and default paths and the first 0.7–1.5 ms of the short N=12 solver comparisons are limited checks. They do not bound later contact sensitivity.

A free coupled command for the serial implementation is given below. Change only the last factor for the elastic series. For the other standard water grid replace .20 and 100 by .15 and 50. For a viscosity comparison change 6 and use its matched cap as specified above.

```sh
PETSc_Entry ball12h.mesh skip .20 100 30000 21.32 0 2 6 12.5 -1 1 0 0 31.9 off G 1 bisect
```

## Independent runs and placement

On the first allocation each nominal run used seven physical cores in one domain. Each repeat on the second used ten. Both mass-centre positions and both velocity components agree at every saved station on each grid, with three other history columns differing. The second runs took 8,066 and 8,607 s. The .20 R, 50 µs control in the original executable stopped at 3.35 ms and the .15 R shot at 3.75 ms on a rejected material trial. The serial zero-viscosity pilot at .20 R reached the old moving-face iteration guard at 1.0 ms. No incomplete trajectory supplies an exit.

In separate timing tests I retained the subdivisions forced by a cold rejection for later contact iterations of the same water step. This changes which material intervals get tried again. These four three-core prefixes at 0 and 12 Pa s had no wall-time advantage over the main ten-core jobs. The core counts and iteration policies both differ, so timing does not isolate a cause. I stopped these prefixes at 2.2–4.1 ms. The sensitivity table uses one policy throughout.

The two allocations exposed eight and seven usable NUMA domains respectively, with 24 physical cores per domain. The launcher intersected the topology with the allowed CPUs and memory nodes, bound each job and its memory before starting the process, and pinned OpenMP threads individually. Each domain hosted independent trajectories with disjoint cores. The logs sample anonymous page location, running processor, CPU seconds and completed steps about once per second. Separate snapshots check individual thread affinities.

All sampled anonymous pages in the placement logs were local. The main ten-core runs used 2.50–3.71 cores on average and advanced 0.00353–0.0849 water steps per wall second. They took 6,167–31,667 s apiece. The zero-viscosity runs logged 235,992 and 132,952 subdivisions across all contact trials, reaching 1/8 and 1/16 of their material caps. The 12 Pa s cases logged 2,567 and 2,300 at one halving. The counts include rejected trials and cannot be interpreted as physical contact events. Across the 14 runs, the largest error in the velocity change reconstructed from water impulse and gravity is below 5.7 × 10⁻¹⁰ m/s. Relative water volume drift stays below 1.7 × 10⁻¹⁴. The smallest sampled local solid volume ratio is 0.130.
