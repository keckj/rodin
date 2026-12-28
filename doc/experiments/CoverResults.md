# C1 · Can the cover explain the missing braking?

**No tested cover mechanism explains the V2 exit.** Every single change that increased braking reduced lift. The steepest computed exit was 30.48°, still 6.13° below the lowest fixed-scale reading. The 2 mm rear bridge exceeds the required braking by .05 m/s on the coarse grid, but loses 1.37 m/s of lift and gives much less braking on refinement.

The full screen had 21 nonzero cases. Three mechanisms reduced velocity-vector error by the preselected .30 m/s or more at one or more settings. All nine settings were repeated on the finer mesh. The smallest fine-grid error was 1.565 m/s at the 2 mm bridge, 11.211 m/s at 29.08°. No case passed both speed and elevation. **I combined no mechanisms and made no calibration. The condition for running A and B was unmet.** These tests leave the real cover’s contribution undetermined.

## What the camera measures

The [independent outline analysis](BallView.md) gives **10.749 m/s at 36.89° up**, components (8.597, 6.453) m/s on frames 70–94. With gravity restored this suggests about 9.50 m/s of braking and 17.94 m/s of lift per unit mass. These impulses are inferred from motion. The fixed-scale readings span **10.72–11.04 m/s and 36.61–37.61°**. These intervals describe sensitivity to the image measurement. They do not include an unknown difference between the centre of the outline and the centre of mass.

[Belden et al., Methods](https://www.nature.com/articles/ncomms10551) describe a thin, loose Lycra casing. Neither its weight nor its inclusion in the quoted specific gravity is established. The camera cannot resolve a pocket of water or a hidden fold. The [pre-run bounds](CoverBounds.md) give the textile sources, assumptions, estimates for seven mechanisms and earlier traction and ventilation limits. [Screening note](CoverScreen.md) · [Raw table with errors](c1-table.csv) · [Example and checks](EntryCover.md)

## What the calculation measures

A positive ΔB means more braking and a positive ΔZ means more lift than the no-cover control in the same build. All speeds, changes of velocity and vector errors are in m/s. All angles are in degrees. Exit is the slope of each centre coordinate through 25 equally spaced samples from 16 to 28 ms after ballistic tangency. B is incident horizontal velocity minus fitted horizontal velocity. Z is the gain in vertical velocity plus gravity over the time from release to the fit midpoint. For pickup use the centre of the original rubber. For a permanent dry shell use combined mass. Vector error is distance from the film velocity in the two-component plane.

|Computed control|B|Z|Still needed in B|Still needed in Z|Speed error|Angle error|
|---|---:|---:|---:|---:|---:|---:|
|N4|7.727|17.382|+1.773|+.558|+1.180|−7.27°|
|N12|7.253|17.377|+2.247|+.563|+1.593|−8.39°|

![Single-input exit errors relative to film with fixed-scale bands](c1-errors.svg)

### N4 · .20 R water and 100 µs

|Single change|ΔB|ΔZ|Δspeed|Δangle|Exit speed|Exit angle|Vector error|
|---|---:|---:|---:|---:|---:|---:|---:|
|Control|—|—|—|—|11.929|29.62|1.859|
|Dry 113 g/m²|+0.059|−0.018|−0.060|+0.07|11.870|29.68|1.809|
|Dry 170 g/m²|+0.065|−0.029|−0.070|+0.03|11.859|29.65|1.807|
|Dry 226 g/m²|+0.095|−0.040|−0.103|+0.06|11.827|29.67|1.782|
|Pickup 0.2 kg/m²|+0.030|−0.042|−0.047|−0.10|11.883|29.51|1.844|
|Pickup 0.6 kg/m²|+0.224|−0.191|−0.289|−0.27|11.640|29.34|1.721|
|Pickup 2 kg/m²|+0.851|−0.600|−1.036|−0.53|10.893|29.08|1.481|
|Drag 0.0113|+0.257|−0.059|−0.252|+0.37|11.677|29.99|1.637|
|Drag 0.025|+0.461|−0.113|−0.456|+0.65|11.474|30.26|1.474|
|Drag 0.04|+0.664|−0.182|−0.665|+0.87|11.264|30.48|1.334|
|Bridge 0.25 mm|+1.252|−0.784|−1.476|−0.34|10.453|29.27|1.440|
|Bridge 1 mm|+1.620|−1.064|−1.934|−0.71|9.996|28.90|1.629|
|Bridge 2 mm|+1.822|−1.366|−2.255|−1.70|9.674|27.92|1.924|
|Bulge +0.5 mm|−0.134|+0.042|+0.137|−0.14|12.066|29.48|1.976|
|Bulge +1.25 mm|−0.256|+0.091|+0.268|−0.23|12.197|29.39|2.083|
|Bulge +2 mm|−0.339|+0.130|+0.359|−0.25|12.288|29.36|2.156|
|Bulge −0.5 mm|+0.151|−0.075|−0.168|+0.04|11.761|29.66|1.742|
|Bulge −1.25 mm|+0.221|−0.122|−0.252|+0.01|11.677|29.63|1.695|
|Bulge −2 mm|+0.376|−0.202|−0.427|+0.05|11.503|29.66|1.591|
|Tension 125 N/m|+0.190|−0.257|−0.291|−0.64|11.638|28.98|1.781|
|Tension 225 N/m|+0.348|−0.362|−0.481|−0.71|11.449|28.90|1.697|
|Tension 335 N/m|+0.460|−0.454|−0.623|−0.85|11.306|28.77|1.659|

### N12 · .15 R water and 50 µs

|Single change|ΔB|ΔZ|Δspeed|Δangle|Exit speed|Exit angle|Vector error|
|---|---:|---:|---:|---:|---:|---:|---:|
|Control|—|—|—|—|12.342|28.50|2.318|
|Pickup 0.2 kg/m²|+0.017|−0.025|−0.027|−0.07|12.315|28.44|2.308|
|Pickup 0.6 kg/m²|+0.014|−0.054|−0.038|−0.19|12.303|28.32|2.318|
|Pickup 2 kg/m²|+0.322|−0.338|−0.444|−0.69|11.898|27.81|2.127|
|Drag 0.0113|+0.278|−0.051|−0.268|+0.42|12.074|28.92|2.064|
|Drag 0.025|+0.548|−0.113|−0.534|+0.79|11.808|29.29|1.830|
|Drag 0.04|+0.749|−0.154|−0.730|+1.10|11.612|29.60|1.662|
|Bridge 0.25 mm|+0.837|−0.189|−0.823|+1.16|11.519|29.67|1.600|
|Bridge 1 mm|+0.994|−0.397|−1.062|+0.64|11.279|29.14|1.580|
|Bridge 2 mm|+1.048|−0.441|−1.131|+0.58|11.211|29.08|1.565|

## Why the changes miss

**Rear wetting supplies the largest braking.** Earlier Q5 allowed 99 kPa of pull only at essentially touching triangles. Even on rear normals alone it gained .042 m/s. Here a previously compressed triangle stays eligible out to a finite gap. At 2 mm on N4 the tensile cuts themselves supply (+1.339, −3.955) m/s. Compression changes by about (+.484, +2.589), leaving (+1.822, −1.366) overall. This brings B to 9.550 while Z falls to 16.017. At N12 the same reach gives B = 8.301 and Z = 16.936. Its direct tensile contribution is (+.586, −2.462). Integrated tensile support drops from 5936 to 3575 mm² ms across both halves, and 24% and 39% respectively of that support also bears compression on other cuts. These are whole-triangle support estimates. The calculation does not establish an actual persistent water film. Q5 required initial contact within .001 water pitches. Extending the reach changes the eligible area even at the same pressure ceiling.

**The pickup speed match disappears on refinement.** For the most generous 2 kg/m² capacity, the material triangles that ever take up water cover 26.17 cm² on N4 and 18.46 cm² on N12. The attached water is 5.235 and 3.693 g. Half of it joins by .72 and .52 ms. The model conserves momentum by slowing the newly heavier nodes. It dissipates .535 and .285 J on capture. The bulk-water impulses per original mass are (7.859, 17.289) and (7.041, 17.388) m/s. The core velocity changes also reflect momentum carried by attached water. Fitting the combined centres instead gives 10.920 at 29.47° and 11.903 at 28.04°. Neither interpretation gives the film direction. A finite, supported reserve of resting water loses precisely the captured mass. The fitted bulk keeps its volume. This model omits drainage and the flow that would fill a pocket.

**The other terms are limited.** Dry mass adds .957–1.914 g on the faceted N4 skin. Even treating the whole cloth as extra mass changes the angle by under .07°. The tied network starts resisting after 5% extension. Its peak full-ball energy is .209–.303 J. Its forces sum to zero and affect the exit through the altered contact. The two shears preserve volume and mirror one another. Tilting the stress-free envelope one way gains up to .130 m/s of lift and loses .339 of braking. Reversing it gains up to .376 of braking and loses .202 of lift. The shear moves the whole reference body, so it leaves local fold dynamics unresolved. Internal sliding alone was dropped before screening. With a slack massless skin and unchanged external traction and shape, sliding has zero effect on combined linear momentum. Evidence for rotation of a visible marker cannot prescribe slip during impact.

**Rough drag helps direction, at a cost in lift.** The top coefficient .04 is an effective flutter stress test, well beyond the immersed cloth comparison .00897. The direct tangential terms are (+.496, −.166) on N4 and (+.619, −.167) on N12. The applied fraction is 1.000 and .99993. Shared-node limiting cannot explain the remaining deficit at this setting. Even including the changed normal load, the gains supply only 37% and 33% of the missing braking respectively. The model prescribes a local drag law and does not resolve a moving ridge.

## Checks, numerical settings and uncertainty

* **Comparison window.** The 1 and 2 mm bridges on N4 still carry load at 16 ms. Last load is at 16.42 and 17.12 ms. On N12 the 2 mm bridge holds to 16.12 ms. Restricting all fits to samples at or after the first fully unloaded step leaves 22–25 samples. Speed changes by at most .0037 m/s, elevation by .041°. [Independent symmetric slope calculation](c1-verify.txt) agrees within 4.7 × 10⁻⁹ m/s including table rounding.
* **Controls.** N4 gives 11.911 m/s at 29.62° when launched at the old 31.90°. Use the requested 31.91° for every C1 comparison. The N4 off path, pre-change executable at bebaaf85f and six explicit zero paths agree field for field over all 301 history rows except wall time. Each comparison also agrees byte for byte in 31 saved meshes and six other files including contact impulses. [All 26 fixture checks](cover-checks.txt) passed with absolute tolerance 10⁻¹² in solver units.
* **Momentum.** Include bulk water, solid, attached mass and the supported reservoir, accounting for weight and boundary reactions. Rebuilding the impulse from normals and tangential impulses agrees within 1.23 × 10⁻¹⁵ N s. Both the carried-body and whole-system residuals stayed below 2.67 × 10⁻¹¹ N s in either in-plane component per half, against a 10⁻⁷ N s limit. The symmetry halves cancel transverse momentum. The largest penetration was 5.2391 µm on N4 and 3.9297 µm on N12. Every tensile step passed the 99 kPa area-time test.
* **Settings.** P1 half meshes in standard orientation have full masses 67.998 and 70.291 g before any cloth. Inputs were R 26.2 mm, density 937 kg/m³, G 12.3 kPa, 64G volume penalty, 6 Pa s solid viscosity, zero spin, 2 mm physical gap, seed zero, large tank, donor transport, normal rounding, height correction off, water density 1000 kg/m³ and gravity 9.81 m/s². Unilateral normal contact and slip apply unless the specified single mechanism changes them. Each shot runs 30 ms from release. The mesh, discrete mass, water pitch, time step and iterative solver implementation change together between grids. The control moves by +.412 m/s and −1.11°. This comparison gives sensitivity only. No precision estimate for an extrapolated exit follows from two such grids.
* **Iterations.** Both stages use the 12.5 µs solid cap, aligned bisection on rejection, depth six, 160 material iterations and 10⁻¹⁰ convergence test. The gap tests remain .001 and .0001 water pitches. N4 is serial with the original 72 refinement and 20,000 sweep guards. No subdivision was required. For N12 the [Q9 campaign variant](SolidShots.md) uses parallel stress assembly, reuses the previous trial stage guess with cold fallback and raises the two outer guards to 288 and 80,000. The same build is used for control and all nine tests. Drag had 653, 1814 and 2623 rejected trials in 29, 52 and 57 water intervals, with finest requested stage 6.25 µs. Pickup had 3852, 5643 and 9325 in 69, 102 and 124 intervals, down to 6.25, 3.125 and 3.125 µs. These counts include repeated material solves within a water step. Other N12 cases needed no subdivision. No tolerance changed.
* **Build check.** Switching from the pre-change build left a common WaterAudit object with the old basin layout. I rebuilt that object and relinked both campaign executables and the fixture. Apart from build IDs, 12 bytes differ in each executable, all in five optional WaterAudit methods. Entry leaves this diagnostic disabled and calls none of them. All remaining bytes agree. The rebuilt fixture gives identical results. The recipe now forces a header refresh. The shot histories come from the original campaign links.
* **Execution.** All 40 shots finished on kraken-c10, OAR 2134942. The seven allowed domains each had 24 physical cores. The 30 independent N4 shots used distinct cores. The ten N12 shots used disjoint sets of 12 cores within one domain each. CPU and memory binding preceded execution. Samples found zero CPU mismatches and zero remote anonymous pages. N4 used about one core per shot and .298–.342 steps/s. N12 averaged 2.70–3.15 active cores per shot and .0569–.0762 steps/s. The raw archives are under /hoyt/keckj/splash-cover/archive/run1 and run2, with each command in spec.json. I checked the size of every archived shot file and compared CSV and JSON bytes to scratch.
