# F2 evidence

[Main result](f2-final.md) · [Attempts](f2-table.csv) · [Contact errors](f2-contact.csv) · [Every selected impulse](f2-impulses.csv) · [Methods](f2-methods.md)

## Why the first rules failed

F1's two indistinguishable states remain indistinguishable. In S2, L1/Water.h stores a single liquid amount and capacity per nodal dual volume. S2/Power.h assigns pressure slack from their difference. Neither solver stores the internal position of each separate liquid piece. This explains the ambiguity. It says nothing about the order of the impulse error.

The unmodified F1 active iteration failed on four cases. After scaling the system and extending the iteration the stationary column at Δt/h = 1/8 gives .91938, .91269, .90750 and .90317 at n = 8, 16, 32, 64. The exact final impulse is 1. Its integrated error falls only from .05105 to .03743, last order .072. At n=256 the final impulse is .90046. No water was exported. The piston frame at n=64 gives .99999.

|Change at n=64 and 1/8|Premature|Final|Interpretation|
|---|---:|---:|---|
|F1 with scaled solve|.01793|.90317|A moving tail remains|
|Plane test at wall|0|.90321|Contact masking alone leaves that tail|
|Remove void share from transport|.20673|.99987|Mass reaches the wall early|
|Combine those two|.09149|1.00019|Diffuse arrival persists|

The void allowance in the pressure constraint could cancel the transfer requested from a mixed cell. With the plane test alone .062128 momentum remained beyond z=1 at unit speed. Keeping similar transverse cells and reducing the Courant number to 1/32 made that rule worse. The four final impulses are .54585, .56185, .56298 and .56312. The implicit aperture rule, explicit starting area, midpoint area and prism comparisons are in geometric, courant and resolve. Pressure uses the void allowance throughout.

## A converging contact test

The prism transfer prevents an entire step of transport at a newly wet donor. Reconstructing the interface with projected nodal gradients can tilt a flat plane. Least squares reduces this error. Even then, allowing pressure when any corner gets wet applies an impulse over the entire wall face. This is easiest to see with the wall moving at .5 and the water at −.5. At n=64 and 1/16, planes cover .1222 of the wall but touch all eight faces at the start of the step ending exactly at .25. The cumulative impulse by .25 is .11853. At 1/32 it is .11785. A narrower early pulse fails the stated criterion.

|Half-speed column, 1/32|8|16|32|64|
|---|---:|---:|---:|---:|
|Any touch, early|.14634|.13044|.12222|.11785|
|Face centroid, early|.01412|.00711|.00355|.00177|
|Full owner, early|0|0|0|0|

We kept the full owner test for the whole-face pressure. Here is its fixed-background result with vent. Each line uses one direction of refinement. The exact median time is .25.

|n|Final J at 1/8|Median|Integrated error|Order|Final J at 1/16|Median|Integrated error|Order|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|8|.999132|.257852|.016028|—|.999026|.253947|.008353|—|
|16|.999912|.253917|.007948|1.01|.999896|.251965|.004083|1.03|
|32|.999999|.251956|.003940|1.01|.999998|.250980|.001998|1.03|
|64|1.000000|.250977|.001962|1.01|1.000002|.250489|.000988|1.02|

The first step with load ends at .25+Δt. Shifting the initial layers by half a pitch at n=64 and 1/32 gives zero early, 1.000373 final. In the stationary wall frame, the 1/16 final error is nonmonotone, peaking at .00149 for n=32. Its integrated error decreases from .00799 to .00209. The moving piston frame at 1/16 gives .00782 through .000977. These tests resolve an impulse in time. They provide no information inside a single liquid fraction.

## Cap approach

|n|Early 1/8|Final 1/8|Median 1/8|Early 1/16|Final 1/16|Median 1/16|S2 early 1/8|
|---:|---:|---:|---:|---:|---:|---:|---:|
|8|.003400|.06212|.16157|.003455|.06314|.15949|.018170|
|16|.000452|.06396|.16244|.001964|.07684|.16630|.027518|
|32|.000264|.07008|.16281|.000548|.07176|.16258|.016247|
|64|.000083|.06999|.16167|.000132|.07128|.16148|.009550|
|96|.000047|.06989|.16149|.000062|.07097|.16134|.007906|

At 1/16 the early error order from 32 to 64 is 2.06. The first resolved load approaches .125 from .11719 at n=8 to .12370 at 96. At n=64 the totals for 1/4, 1/8, 1/16, 1/32 are .06831, .06999, .07128 and .07171. The last two median times differ by .000013. The data support convergence with visible finite-step bias. At 1/8 the initial F1 cap gives .005799, .002308, .001369 and .000928 early for n=8,16,24,32. The original S2 limit exhausted both n=96 runs. The extra iterations there used unchanged residual tolerance. S2 has a larger early tail and a different outer chart. Its n=96 total at 1/8 is .08507. Neither cap history is an exact post-contact solution. The S2 geometry cannot represent the plane-wall column.

## Controls

* Harmonic velocity RMS falls from .0518 at n=3 to .0141 at 12. Wall pressure RMS falls from .00400 to .000277. Maximum force error is 6.2e−14.
* Accelerating piston impulse error falls from .0227 to .00282 over 4 to 32 steps. A separate 1e−6 and 1e−9 outlet layer exposed lost accuracy in a dual solve scaled by minimum cell volume. Pooling the initially flooded sliver with its neighbour, or using implicit flooded transfer, restores speed errors below 8e−16. The divider has zero transfer and zero cross-response while closed. It transfers liquid when reopened.
* In the periodic moving window the gravity and translation ledgers close within 1.4e−14. A speed-three window at 1/8 with gravity illustrates why the balances alone are insufficient. Its n=64 integrated impulse error is .134 with weighted least squares. At 1/16 that error is .00111. The total is 1.37497 against 1.375. The horizontal displacement is three times the nominal normal displacement. The physical moving window needs the smaller step relative to the local pitch.
* The crease and the two manufactured skins retain positive volumes. The N4 and N6 examples have three and four reversed cones and five ray hits each. Minimum solid volume ratios are .531 and .670. All 18 full-support runs have mass defects ≤2.85e−14, momentum defects ≤3.52e−15 and pressure work defects ≤3.78e−15. Film work closes to 7.85e−17. This checks prescribed folds, without predicting when a free ball folds.
* All eight flooded initial nonlinear steps converged in 11–14 iterations. Mismatch ≤8.48e−7. Accepted pressure work corrections reach 1.35e−8 and the combined residual is ≤6.42e−15. These include the S3 material, centre translation and film response.

## Z4 sharp cap

[27 intervals with signed changes](f2-z4.csv) · [All intervals](f2-z4-all.csv) · [Budgets and means](f2-budgets.csv)

The measured means and pointwise trial spreads are from the prior Z4 reduction. Shape and release at the lip are assumptions. L is upward force divided by ½ρπR²U². The primary uses n=16, Δτ=1/96, radius and depth 6. These totals use full wall support.

|m/s|Measured to 1|F2 to 1|Measured full|F2 full|Full error|Joint refinement|Work|Loss|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2|.63806|.64156|.63806|.64156|+.55%|.62778|1.0147|.2609|
|4|.54835|.58522|.4542|.48708|+7.25%|.47663|1.3497|.3157|
|6|.53098|.57487|.3905|.42733|+9.44%|.41842|1.6866|.3817|

All 27 fifths meet max(.08,.20 measured) and both means meet 15%. Independent changes under n=12,24 at fixed step, half step at 16 and tank 9 use at most .409 of max(.05,.10 measured). At 6 m/s the largest absolute discrepancy is +.08874 in the second fifth. The measured mean sits below every computed fifth there except the first. The .125 R pilot with any-touch support failed all three speeds. The first 9 R checks failed on coplanar far-field stencils. A minimum norm solution there recovers the width check.

Pressure, film, reflection, merging and transfer remove kinetic energy. With these terms the mass, vertical momentum, work and recoil checks meet the Z4 fraction-water limits. The raw energy deficits exceed .02 at every speed. A lossless potential-flow interpretation would fail. At 6 m/s, pressure loss .13145 and mixing .21141 fall to .08309 and .18565 at n=24 and Δτ=1/192. Halving the step alone increases mixing. A force comparison cannot identify the correct distribution of these losses.

## Early oblique force

[E1 runs](f2-e1.csv). The references are theoretical. At .025 R and 80 steps the full-support calculation gives .08493 N brake and 1.21399 N lift against .10584±30% and 1.470±20%. The .03333 R pitch alone gives .09601 and 1.33562 N. At the primary pitch, 40 steps give .08429 and 1.20721 N. Both independent changes stay below .015876 and .147 N. The lift is close to its lower bound of 1.176 N.
