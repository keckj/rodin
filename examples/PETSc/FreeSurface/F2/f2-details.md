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

All 27 fifths meet max(.08,.20 measured) and both means meet 15%. Independent changes under n=12,24 at fixed step, half step at 16 and tank 9 use at most .409 of max(.05,.10 measured). At 6 m/s the largest absolute discrepancy is +.08874 in the second fifth. The computed force exceeds the measured force in every fifth there except the first. The .125 R pilot with any-touch support failed all three speeds. The first 9 R checks failed on coplanar far-field stencils. A minimum norm solution there recovers the width check.

Pressure, film, reflection, merging and transfer remove kinetic energy. With these terms the mass, vertical momentum, work and recoil checks meet the Z4 fraction-water limits. The raw energy deficits exceed .02 at every speed. A lossless potential-flow interpretation would fail. At 6 m/s, pressure loss .13145 and mixing .21141 fall to .08309 and .18565 at n=24 and Δτ=1/192. Halving the step alone increases mixing. A force comparison cannot identify the correct distribution of these losses.

## Early oblique force

[E1 runs](f2-e1.csv). The references are theoretical. At .025 R and 80 steps the full-support calculation gives .08493 N brake and 1.21399 N lift against .10584±30% and 1.470±20%. The .03333 R pitch alone gives .09601 and 1.33562 N. At the primary pitch, 40 steps give .08429 and 1.20721 N. Both independent changes stay below .015876 and .147 N. The lift is close to its lower bound of 1.176 N.

## Submerged sphere, report only

[All tows](f2-drag.csv). At each pitch the table uses the same complete sphere, outer radius at least 5 R, time step .0125 and vent. The reference S2 drag .368 at .06 R used first radial step 2h. The independent steady sharp value is .309. The measured .265–.287 comes from small positive cavitation numbers. There is no matched zero-deficit measurement here.

|h/R|Drag with 2h radial|Drag with h radial|Mixing in drag units, 2h|Edge from nose, 2h|
|---:|---:|---:|---:|---:|
|.100|.43045|—|.1740|56.1°|
|.075|.39971|.37939|.1419|58.6°|
|.060|.38285|.36689|.1216|57.7°|
|.050|.37189|.35833|.1087|56.2°|
|.040|.36099|.35224|.0961|56.2°|

The last three unit means at .06 R span .00116. At .05 R the time change is −.00003 and the larger tank adds .00722. The .075 to .06 change exceeded .015. The last two pitch changes are about −.011 each. The wake probe stays empty to roundoff and rear impulse vanishes. The established force is high. Its resolution dependence and the changing loss are computed features. They do not measure drag due to mixing separately.

## Window motion and the shot grid

In the exact periodic column at speed ratio 3.58 the donor limit clips enough horizontal flux to change arrival time. At n=64, k=6 it loses the entire impulse through .5. The median is undefined when total impulse vanishes. At k=8 and 12 the medians are .430665 and .287111. At 16, 24 and 32 they are .251461, .250974 and .250731. Four transfers per pressure interval at k=6 restore .253896. Splitting preserves the same pressure interval. The test motivates a separate A series with shorter transfers.

The nearest exact test to .05 R at 50 μs has inverse normal Courant number 6 and relative horizontal speed 3.58. At k=8 the integrated error with a single transfer falls only from .2032 through .1816 for n=8 through 64. With two transfers it falls from .0306 to .0039. The 1/16 sequence with one transfer has .0153 through .0020.

Both finer 50 μs A settings use three transfers. At k=6 with three transfers the integrated errors are .04069, .02066, .01042 and .00523. At k=8 they are .01571, .01540, .00776 and .00389. All eight early impulses are zero. At n=64 the medians are .25390 and .25292. These comparisons concern arrival of a plane front. The ball brings additional constraints from rotation, local cell shapes and variations of velocity.

## A geometry attempts

1. **Fixed layers.** Keep all but the first shell fixed in the translating frame. Five capacity solves exceeded the scaled tolerance. Other runs lost positive volume in the first layer. On N4 at .0625 R and 25 μs both radii lose the same tetrahedron at the step after 2.400 ms.
2. **Spread the displacement.** With .10 R and 50 μs the one-radius extension fails after 8.400 ms. The inverted cell was dry. Linear extension through the whole domain reaches 14.200 ms, then turns a wet cell. The fitted rigid rotations at these failures are 14.4° and 39.1°. No cone reversed. Further runs include a 10000-iteration pressure failure. The later solve starts with flooded, loaded or violated faces, then checks every constraint.
3. **Separate angle and radius.** The first startup guard caught a displacement of the nominal background because the material chord lies inside the unit sphere. Subtract the actual chord radius. The corrected two-radius extension reaches 28.550 ms at the same coarse setting. It then loses a cell in layer 3 with 122.1° of rigid rotation. Minimum material cone ratio is .887. At 25 μs the coarse case completes 30 ms, but its last 100 impulses are all positive, from 2.66e−14 to 8.28e−12. S3 requires zero. These early variants used the subsequently rejected any-touch mask.
4. **Rotate the window.** Carry global rotation separately and keep the exterior fixed in that rotating frame. Use full wall support. Compare one transfer per step with the split series. The .10 R, 25 μs case is identical in both prescriptions and is counted once.

In S3 itself the horizontal and upward ratios at .05 R, 25 μs are .87512 and .66478. Its upward range over the four finest settings is .02316. Its independent radius change is −.03229. Both exceed .020. The comparison below tests F2 separately with the same rule.

## Shot A against S3

[Every attempt](f2-A.csv) · [Same-time traces](f2-A-history.csv) · [Signed changes](f2-A-changes.csv) · [S3](f2-s3.csv)

All ten simple displacement extensions in spread stopped, nine at negative volume and one in the pressure solve. In band the four 30 ms completions still had support in every step of the final 2 ms. None confirmed departure. Three others exhausted pressure iterations and one inverted. A first subcycle launch stopped on seven argument errors before any calculation. All eight rotating cases and the seven distinct split cases finished. They confirm departure with no later load, valid ledgers and zero net pull.

**Single transfer.** At .05 R and 50 μs the first loaded endpoint is .250 ms with .03451 R remaining clearance. Ballistic tangency is .45464 ms. This case has .00334 vertical impulse in incident units by tangency. At 6 ms the horizontal ratio is .85423. At departure it is .78902. Halving the step changes that last number by +.07653. Three material cones reverse during the run. The horizontal range .08028 fails and the N6 upward change −.02271 fails as well.

**Split transfers.** At the same pitch and 50 μs, three transfers reduce first-step donor limits from 15188 to 4600, counted over all transfers. The first loaded endpoint moves to .550 ms. The horizontal ratios at 6 ms and departure become .93220 and .87652. Projection and mixing drop from .08503 and .15270 of launch energy to .04422 and .10081. The changed timing and loss explain why the single-transfer solution cannot be accepted on the strength of the balances. None of the eight selected cases has pre-tangency impulse or a reversed cone.

In the table Δ means F2 minus the paired S3 value at each method's first confirmed departure. Times are in ms from initialization. The last two columns give projection and mixing as percentages of initial kinetic energy at 30 ms.

|N|h/R|μs|Tank R|Exit|Horizontal|Δ|Upward|Δ|P %|M %|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|.10|50|4|17.300|.87232|−.00199|.64896|−.01121|4.77|11.53|
|4|.10|25|4|17.125|.87245|−.00782|.65202|+.00337|3.76|12.45|
|4|.0625|50|4|16.500|.87315|+.00625|.66946|−.00522|4.40|10.90|
|4|.0625|25|4|16.175|.87538|−.00347|.66727|+.01152|3.22|11.93|
|4|.05|50|4|16.450|.87651|+.01302|.66270|−.01620|4.42|10.08|
|4|.05|25|4|16.200|.87782|+.00270|.66407|−.00071|3.33|11.20|
|4|.0625|25|8|16.175|.87945|−.00760|.67352|+.05006|3.41|13.53|
|6|.0625|25|4|16.050|.88155|−.00068|.66810|+.02077|3.23|10.77|

At .05 R and 25 μs departure is .625 ms earlier than S3. Projection .3031 J and mixing 1.0181 J differ from S3 by −.239 and +.662 percentage points of initial energy. The tool for the signed comparisons sums the two impulse losses and wall works from the S3 records. The largest upward difference +.05006 is in the wider tank. Widening the tank increases F2 by .00625 while it decreases S3 by .03229.

**Numerical decision.** The four fine settings span .00467 horizontal and .00676 upward. The signed joint changes are +.00467 and −.00539. The independent radius changes are +.00406 and +.00625. The N6 changes are +.00616 and +.00083. All are within .020. Over the selected eight runs the maximum coupled mismatch is 9.999e−7 or less. The largest water residual is below 1.51e−11, the combined ledger below 9e−13 and the film residual below 6e−12. This passes the A comparison required by F1.

**Measurement.** The Belden horizontal interval is .785–.865. The four fine results lie .00815 to .01282 above it. The model loses too little horizontal speed in A. The upward interval is .660–.740 and the four results lie inside it. No model parameter changed in response.

## V2 fold

[First intersections](f2-rays.csv) · [Material probes](f2-probes.csv) · [Saved frame audit](f2-sheet.csv) · [Figure](f2-force.svg)

The eight onsets were observed on accepted configurations. Each first ray crosses the material skin three times. Times are endpoints in ms from initialization, with a resolution of one step. The difference is N6 minus N4. The S3 comparison at .0625 R and 25 μs had 5.325 on N4 and 4.175 on N6.

|h/R|μs|N4|N6|Difference|N6 first face|N6 side face 421|
|---:|---:|---:|---:|---:|---:|---:|
|.0625|50|5.100|3.950|−1.150|72|5.100|
|.0625|25|5.125|5.150|+.025|421|5.150|
|.05|50|5.050|4.000|−1.050|72|5.050|
|.05|25|5.075|4.825|−.250|72|5.075|

**The 1.15 ms advance is step dependent.** At the matched S3 setting N4 is .200 ms earlier than S3. N6 is .975 ms later than S3. N4 starts on side face 185 in every case. The first reversal on N6 side face 421 stays within .025 ms of the N4 side event. The larger differences arise when another face near the front reverses first. N6 face 72 at 3.950 ms on the .0625 R grid has signed cone ratio −.00489 at 50 μs and +1.28788 at 25 μs. With the smaller step it stays positive through 6 ms there. At .05 R the corresponding values are +.01175 and +.33970. The latter case reverses at 4.825 ms. This identifies a change in location as well as a shift in timing. It does not establish a physical advance on the finer ball.

**Where is the water?** At .0625 R and 25 μs the first reversed face centroids are 14.65 mm above the still plane on N4 and 13.72 mm above it on N6. The maximum adjacent liquid fractions are 9.69e−13 and 1.01e−10. The N4 face is dry. One of nine N6 subfaces touches a trace of water. At .05 R, 25 μs, the leading N6 face is 10.32 mm above the plane at reversal. Twelve of sixteen subfaces touch water and the fullest adjacent cell has fraction .42427. At the larger step there, eight touch and the maximum is .01195. At the first reversal all eight runs have zero local pressure and no attached film on that triangle. An instantaneous absence of pressure cannot exclude the effect of earlier loads. The photographs still do not resolve this part of the skin.

The figure cuts each .0625 R, 25 μs record .500 ms after its own first reversal. It shows a section of the reconstructed sheet. Each panel uses a plane through one reversed triangle. Face numbers are zero-based, local to the archived half mesh. They are distinct from the face labels of other studies.

Across 7200 accepted endpoints there are 547 with multiple crossings, as many as five along one ray. The last such endpoint in each run is between 7.050 and 7.200 ms. In 506 steps a reversed triangle touches reconstructed water. In zero steps does a subface belonging to a reversed endpoint triangle carry positive pressure during that step. This distinction matters because pressure acts only on a full owner. No outermost intersection selection is used in the fluid step.

## V2 optical score

[Eight histories summarized](f2-V2.csv) · [Every step](f2-V2-history.csv) · [200 fit samples](f2-V2-fit.csv) · [Changes](f2-V2-changes.csv)

Ballistic tangency is at .177457 ms. All eight records reach 30 ms. Departure is confirmed and the last observed load coincides with it in each case. The 25 samples from 16.177457 through 28.177457 ms are free of load. Velocities reconstructed from impulses, centre displacements and the fits passed the independent checks. Using the transported horizontal position instead of the S3 reconstruction changes any ratio by less than 4.3e−14.

|N|h/R|μs|Departure ms|Horizontal|Upward|P J|M J|P %|M %|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|.0625|50|13.600|.62145|.50436|1.186|3.694|7.67|23.91|
|4|.0625|25|13.475|.64447|.50291|.857|3.944|5.55|25.52|
|4|.05|50|13.150|.60880|.50523|1.167|3.377|7.55|21.85|
|4|.05|25|13.400|.63297|.50238|.888|3.634|5.75|23.52|
|6|.0625|50|14.100|.64602|.49415|1.221|3.563|7.74|22.59|
|6|.0625|25|13.925|.67802|.49232|.874|3.698|5.54|23.44|
|6|.05|50|13.900|.63362|.49388|1.198|3.266|7.60|20.70|
|6|.05|25|13.875|.65489|.49164|.987|3.499|6.26|22.18|

P and M are cumulative projection and mixing at 30 ms. The percentages use discrete initial translation energy. Mixing consumes 44.1–55.4% of wall work. At each pitch the smaller step reduces projection but increases mixing. Neither trend identifies the physically correct loss.

**Horizontal.** Measured .475 [.439,.517]. All eight values are high. The N4 range is .03568. N6 spans .04440. The joint changes, +.01152 and +.00887, hide pitch and step changes with opposite signs. At .05 R the time changes are +.02418 and +.02127. At 25 μs the pitch changes are −.01150 and −.02313. Moving to N6 increases the horizontal ratio by .02192 to .03355 across the four matched comparisons. The .020 condition fails on each mesh and between meshes. S3's rule therefore gives no settled horizontal verdict.

**Upward.** Measured .573 [.533,.650]. N4 spans .00285 and N6 .00251. The joint changes are −.00198 and −.00251. N6 lowers the ratio by .01021 to .01136. All numerical checks pass for this component. The eight predictions .49164–.50523 are wholly below the band. Even the largest misses its lower end by .02777. The upward ratio is a settled miss on this grid.

**Validity.** The minimum water and material volume ratios are .060015 and .63890. The maximum absolute scaled water inventory, momentum and energy residuals are 8.53e−13, 1.54e−13 and 5.11e−15. Maximum overfill is 6.00e−14. Pressure complementarity reaches 2.35e−8, below the 1e−7 water tolerance. Minimum pressure, minimum net support and the least individual stage loss are zero. No step exceeds 12 coupling iterations. The maximum mismatch is 9.999e−7 U, the film residual 9.17e−12, the material residual 3.86e−11 and the combined energy residual 8.43e−12. These checks cover the folded interval as well. A positive fitted mesh on these trajectories does not demonstrate general handling of self-contact.

## Execution

Job 2137621 used the 96 physical cores of kraken-c12 in four memory domains. [Placement](f2-placement.csv) covers 648710 worker observations. All observed CPUs matched their slots. The fraction of sampled anonymous pages local to each domain was 99.91–99.94%. Median V2 throughputs in domain order were .244, .113, .182 and .075 steps/s. The domains ran different settings. The individual V2 workers charged .9990–.9996 CPU seconds per second including children.

The table preserves 1844 attempts. There were 1780 observed successes, 16 verified complete histories without a parent status and 48 failed attempts. The latter comprise four initial pressure solves, two S2 sweep limits, three singular stencils, two sliver solves, eight simple cuts, ten displacement extensions, eight startup guards, four band stops and seven argument errors. All histories were accounted for after the disconnections. No successful case was restarted during recovery.

The [frame audit](f2-sheet.csv) covers 7208 frames including eight initial states. Stored mixed-cell planes reproduce the fractions within 2.58e−14. Independently intersecting the rays with the triangles recovers the first three hits in all eight cases. The archive retains the geometry in runs/v2, about 21.7 GB including the fixed connectivity.
