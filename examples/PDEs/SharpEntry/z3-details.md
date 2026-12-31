# What the measurements support

## Force records

[WaterEntrySHO, revision 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) gives time, mean and standard deviation in g for each rigid R2223 case. All 38 means in the brief reproduce to three places. [Antolik et al. v3, §2.2, Figs. 2–3 and Appendix B](https://arxiv.org/pdf/2304.08672v3) sampled at 20 kHz. They removed the free-fall mean, aligned peaks by cross-correlation and placed zero at discernible departure from free fall. Peak errors use a window across trials and propagated input errors where applicable. Figure 2 reports five trials, Figure 3b at least three. Neither the files nor the text specify a digital filter response or exact trigger uncertainty. The samples are 49–51 µs apart. The CSVs start at zero and contain no baseline or independent drift trace. A flat tail is a loaded measurement.

The authors used the diameter and nose displacement over the preceding 50 camera frames (2.5 ms) and quote at most 2.5% speed uncertainty relative to nominal. Per-trial speeds and time shifts are absent. [Records](z3-records.csv) gives the full range from varying U by ±2.5% in both normalization and clock with the published mean held fixed. This is a sensitivity, as are shifts by one sample. Support is required throughout. At 6 m/s the fifth mean spans .258–.283 for speed and changes by at most .0010 for a ±50 µs shift. A 50 µs later start raises the first mean by .063. At 5 m/s the first point is already .271 g, equivalent to .079 in L. Treating it as a constant offset would move every mean by that much without evidence. A residual .01 g would shift all means by .0183, .0081, .0046, .0029 and .0020 in speed order. No correction was applied.

**Upper bound on the between-trial SD of a fifth in L**, conditional on the published pointwise SDs applying to the same aligned trials throughout. For nonnegative integration weights summing to one, the triangle inequality on centered trial vectors gives SD(ΣwᵢLᵢ) ≤ Σwᵢ SD(Lᵢ). Exact errors and confidence intervals are unavailable without covariances, trial histories and systematic errors. A band on a peak does not transfer to a time integral.

|m/s|1|2|3|4|5|6|7|8|
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|2|.0904|.0962|.0828|.0813|.1041|.0853|—|—|
|3|.0434|.0419|.0428|.0365|.0414|.0513|.0412|.0370|
|4|.0296|.0237|.0190|.0192|.0251|.0216|.0213|.0241|
|5|.0269|.0102|.0170|.0286|.0544|.0475|.0542|.0421|
|6|.0329|.0082|.0126|.0182|.0183|.0144|.0145|.0158|

## What the camera sees at 4 m/s

[Movie 2](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/Supplementary%20Movie%202.mp4) looks through a band of disturbed water. The stills match the author's frame numbers with the first frame numbered 0. Use the acquisition rate of 20,000 fps. The dry radius is 81.27 px at half background. The late wet radius is 90.51 px, a ratio of 1.1138. The late nose and top slopes give .83345/.74833 = 1.1138 independently. Changing the threshold to 35% and 65% gives width ratios 1.1140 and 1.1131 and speed ratios 1.1137 and 1.1134. Motion over dry frames 85–135 gives 4.03 m/s. See [calibration](z3-calibration.csv).

The resting strip centre is row 645.10. Dry and wet linear extrapolations cross it at 161.98 and 162.68 frames, with 161.42 for quadratic dry motion. Use 162 and test ±2 frames (±.018 in τ). The three thresholds with those fits give 160.95–163.34. An additional 1 px shift of the level means about 1.3 frames. The force origin is an accelerometer convention. The two clocks have no demonstrated frame-level synchronization.

With the lead's 90.45 px scale, 95 of 97 deep half-width residuals at 50–110° lie within .002 R. Extremes are −.00286 and +.00338 R. Keeping that scale while changing threshold shifts many edges by .3–.4 px. Recalibration removes much of this bias. At half background with the width calibration, the middle 90% of residuals at rows ≥672 are about −.12 to +.13 px. Inside rows 646–657 the edge can be wrong by 9 px or more. The [full threshold sweep](z3-outline.csv) includes these failures.

At frame 273 (τ=.999, measured depth .997 R), compare **horizontal** half-width excess above the exact solid at the same row. The [normal gap and pixel predictions](z3-gap.csv) use the measured nose for vertical registration. A has zero gap.

|Wall angle|Row|Film px|R normal gap / R|R horizontal px|
|--:|--:|--:|--:|--:|
|65°|683|−.06|.0018|.18|
|70°|676|−.04|.0071|.70|
|75°|668|+.04|.0167|1.63|
|80°|661|−.12|.0309|2.94|
|85°|653|−.63|.0505|4.69|

At frame 266 the 70° residual is −.05 px (−.0006 R) at .933 R. At τ=1 the computed depth is .9960 R and the normal gaps are .00706 R at 70° and .07511 R at 90°. The equator lies just .004 R above level, inside the optical band. The deep tests at later times cannot establish its earlier absence. A cavity can appear dark near tangency because [water to air reflection becomes total beyond 48.6°](https://openstax.org/books/university-physics-volume-3/pages/1-4-total-internal-reflection). At frame 1200 the trailing cavity has median gray values 27 and 28 at columns 160 and 320 against 132 outside and 128 in the centre over rows 700–829. This demonstrates edge contrast for a large cavity. A thin, smooth gap next to a dark solid has no such calibration. The film disfavors a dark pocket the size of R. It cannot certify wet contact or a universal .003 R detection limit.

## Above the waterline

![Film and retained water profiles](z3-surface.svg)

Height h and radius are in dry pixels. Rise is the first sustained loss of light just outside the cylinder radius. The ranges vary side, strip and threshold. The calculated heights are the highest retained points. Both omit the tip and fall well below the observed spray. This test cannot determine the height of the wetting front.

|Frame|τ|Visible rise px|A cut|R cut|
|--:|--:|--:|--:|--:|
|185|.207|29 (27–32)|7.8|7.8|
|205|.387|48 (46–52)|20.2|18.0|
|230|.612|70 (66–75)|36.2|27.9|
|250|.792|86.5 (81–95)|46.6|33.5|
|273|.999|103.5 (94–119)|56.8|38.1|

[Dark half-width beyond the wall](z3-profile.csv) at h=20 and 30. Each entry gives film, A, R in px. A dash means that the outer curve ends lower in at least one bracketing snapshot.

|Frame|h=20|h=30|
|--:|:--|:--|
|215|4.41, 3.08, 4.35|3.04, —, —|
|230|6.65, 5.55, 7.85|3.14, 2.50, —|
|240|8.84, 7.57, 11.21|4.13, 3.39, 11.33|
|250|10.86, 9.80, 15.21|4.76, 4.27, 13.91|
|260|12.79, 11.94, 19.34|5.80, 5.13, 16.71|
|273|14.47, 14.47, 24.67|7.28, 6.23, 20.54|

At frame 273 the two sides and three thresholds give 12.89–15.86 and 6.40–7.91 px. The two-frame test within the available model interval changes A by up to .38 and .17 px and R by .81 and .61 px at these heights. At h=40 the film gives 3.71 (2.74–4.77), A 3.19 and R ends below. At h=30 the R total includes 13.52 px of air and about 7.02 px of water. Silhouette alone cannot separate them. Refraction, transparent spray and reflections can all move the edge. Treat these ranges as tests of extraction, without a statistical interpretation.

Define the visible turn at the jet root by a −1 slope on the outer meridian. [Root and rise results](z3-rise.csv) place the calculated turn at (r,h) = (93.1,22.3) for A and (108.0,17.7) for R at frame 273. At those heights the measured radii are 94.2 and 95.6 px. The signed errors are −1.1 and +12.4 px. The measured contour itself rolls back near the strip. Only one of six edge traces has an interior support minimum there. A unique measured tangent point and the actual wall contact remain unresolved. Before τ=.7 both calculated turns are less than 16 px above the strip centre. The late flank favors A under this optical comparison.

## Gravity and residual error

![Mean force and gravity test](z3-force.svg)

One zero-gravity pair covers every initial speed. Its five A values are .92998, .74111, .40343, .21016, .12022. R gives .92998, .75298, .49408, .41930, .39058. The table shows L with gravity minus L without it. This includes changes in the motion of the body and surface.

|m/s|Law|1|2|3|4|5|
|--:|:--|--:|--:|--:|--:|--:|
|2|A|.0171|.0460|.0656|.0861|.1100|
|2|R|.0171|.0468|.0702|.0888|.1065|
|3|A|.0076|.0203|.0290|.0379|.0483|
|3|R|.0076|.0207|.0309|.0389|.0465|
|4|A|.0043|.0114|.0162|.0212|.0270|
|4|R|.0043|.0116|.0174|.0217|.0260|
|5|A|.0027|.0074|.0104|.0136|.0173|
|5|R|.0027|.0074|.0111|.0139|.0166|
|6|A|.0019|.0051|.0072|.0094|.0120|
|6|R|.0019|.0052|.0077|.0096|.0115|

Relative to 4, the measured 2 m/s excesses are .156, .079, .120, .101 and .108. A gives .013, .035, .049, .065 and .083. The first-radius mean increases by .049 against .113 measured. At 3 the measured differences are .045, −.034, .007, .041 and .031. A gives .003, .009, .013, .017 and .021. The mean increase is .013 against .018. Thus A captures part of the late increase. It misses much of the 2 m/s excess and even the sign of the second difference at 3. Passing a tolerance on each curve is a weaker test than explaining the differences.

|m/s|Measured mean|A|R|Point failures through 1|
|--:|--:|--:|--:|:--|
|2|.63539|.54593|.66325|A low 3, R high 4–5|
|3|.54064|.50959|.62629|R high 4–5 and mean|
|4|.52270|.49698|.61356|R high 4–5, mean and late half|
|5|.53775|.49125|.60773|A low 5, R high 4–5|
|6|.54226|.48811|.60456|A low 4–5, R high 4–5|

At 2, the A third error −.12138 exceeds the .11809 allowance by .00329, inside the .01873 numerical variation. Fifth 4 and the mean also lie within one variation of their band edges. The joint 1.15 cut failed there. The 1.00 control changed at most .00321. At 3 the R mean misses by .00455 beyond its band, inside .00699 variation. At 4 the .05 rolling peak 1.03253 passes against 1.05 for both. The .5–1 means are .22242 and .43897 against .26707. Both load the body past 45°. Horizontal mean is zero by symmetry.

## How long can the calculation run?

A and R denote attachment to the moving outlet and release by the Z2 pressure rule. Angles measure arc divided by radius from the nose, expressed in degrees. The A angle is a cut position. R onset is a numerical event near 55.5° at all speeds. The final two columns give the last stored primary times.

|m/s|R onset τ|A cut at 1|R contact at 1|A end|R end|
|--:|--:|--:|--:|--:|--:|
|2|.29691|130.89|59.78|1.0057|2.012|
|3|.29794|130.21|59.04|1.0183|2.012|
|4|.29868|129.93|58.07|1.0218|2.014|
|5|.29912|129.66|58.24|1.0249|2.020|
|6|.29906|129.62|58.38|1.0257|2.018|

All 53 attempted A extensions folded a curved element by 1.05. Every primary R run crossed the .01 cumulative volume defect limit on the next step. The .032 pitch reaches 1.590–1.606 and .020 reaches 2.581–2.607. The fine 5 case stops on a clearance check. The others in those two series hit the volume limit. These failures give no physical release time.

|m/s|1–1.2 measured / R|1.2–1.4|1.4–1.6|1.6–1.8*|1.8–2*|
|--:|:--|:--|:--|:--|:--|
|2|.294 / .499|— / .506|— / .517*|— / .529|— / .543|
|3|.185 / .429|.179 / .426|.176 / .426|— / .428|— / .432|
|4|.157 / .405|.145 / .399|.138 / .396|.137 / .395|.132 / .396|
|5|.223 / .394|.223 / .386|.223 / .382|.232 / .380|.252 / .379|
|6|.267 / .388|.262 / .380|.261 / .375|.262 / .371|— / .370|

An asterisk marks incomplete control coverage, including the two rightmost columns. A dash means no complete measured fifth. R is high throughout the measured overlap. The original force tests end at 1.

## Resolution and conservation

[All forward segments](z3-runs.csv) include 55 starts, 181 continuations to 1 and 107 extensions. Of the 181, 170 reached 1. A folded for the joint cut at 2 m/s, the length change alone at 2 and 3, and the early transition at 2. All six early-transition R cases lost the inner face. The zero-gravity length-only R case exceeded the intrusion check. No failed continuation to 1 contributes scores.

The [signed controls](z3-table.csv) show maximum first-radius fifth changes of .000960 (.032), .000597 (.020), .000103 (cap), .000410 (cap and displacement), .007902 (tank), .001480 (start), .004494 (joint cut), .005582 (late trim), .013645 (transition), .000142 (projection) and .002100 (patch). Six of 50 fifth comparisons reverse direction from .040→.032 to .032→.025. All available last-change tests pass. No asymptotic order is assumed.

Primary stage pressure minima from 2 to 6 are −2.21, −4.92, −8.74, −13.57 and −19.55 kPa gauge. The longer early trim again produces severe startup warnings, reaching −164, −369, −655, −1022 and −1472 kPa. The model has no cavitation response. Retain these controls only as numerical sensitivities.

Through 1, accepted forward runs have maximum cumulative defects .006071 in volume, .010497 in momentum and .012253 in energy or less. Including valid extension samples raises the volume and energy maxima to .00999963 and .013402. Absolute defects per fifth are at most .002025, .003923 and .006941 respectively. In fifth 5 at 6 the wall and momentum impulses are .041535 and .041100 for A, .126329 and .126373 for R. Work and field energy give .041171 and .041394 for A, .124888 and .124912 for R. See [1,097 interval checks](z3-budgets.csv). Maximum residual, body impulse and body work discrepancies stay below 3.25e−14, 7.26e−13 and 8.91e−8. Endpoint trapezoids differ from midpoint impulse by up to .002116.

## Inverse diagnostic only

**A prescribed release history can reach both late targets inside the five bands.** The data were used to select the history. This does not predict when water leaves the wall.

Prescribing only the onset and exposed arc and then allowing full Z2 retreat did not do it. Of 126 requests at each speed, 43 and 36 integrated through 1. The last fifth never fell below .4071 at 5 or .4020 at 6. Many late releases folded or violated clearance. These runs cannot exclude other solutions.

A second scan imposed a lower limit on the wet angle when releasing more panels. Constant limits gave 12 and 17 joint band hits out of 120 requests per speed. Abruptly increasing the limit at .8 failed all 80 refinement attempts. A linear ramp from .75 to .85 gave 33 and 37 completed runs out of 40 each, all within the bands. A local search minimized the larger absolute late error. The selected limits are 80.05°→81.50° at 5 and 75.85°→78° at 6. The actual initial releases occur at (.55092,79.82°) and (.55048,75.82°). The angles at 1 are 81.63° and 78.10°.

|m/s|1|2|3|4|5|Errors 4, 5|
|--:|--:|--:|--:|--:|--:|:--|
|5|.93271|.74850|.41755|.27830|.23548|−.00007, +.00010|
|6|.93188|.74623|.42108|.31568|.26961|+.00006, −.00003|

The first three retain band membership. The third differs from the measured centre by −.04705 and −.05687. The last digits show the extent of fitting. They have no experimental precision. For these histories 7 of 8 unprojected controls at 5 and 5 of 8 at 6 completed. The coarse 5 and coarse, .032 and joint cut 6 exceeded .0001 R intrusion. With Z2 projection all nine settings per speed completed inside all bands. On that series the last two values span .2731–.2785 and .2285–.2357 at 5, .3102–.3159 and .2625–.2699 at 6 to rounding. The largest drift is from changing the tank. The selected unprojected solutions retain tensile pressures below −5 and −6 kPa after release. No physical law for enforcing the limits was supplied or inferred.

[All 1,012 inverse attempts](z3-inverse.csv) include a superseded pilot and 409 completed histories in total. The [2,045 interval checks](z3-inverse-budgets.csv) give maximum absolute momentum and energy differences below .001977 and .006265. Maximum cumulative volume, momentum and energy defects are below .005633, .005526 and .013070.
