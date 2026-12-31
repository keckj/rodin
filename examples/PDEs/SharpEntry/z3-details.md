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

At frame 266 the 70° residual is −.05 px (−.0006 R) at .933 R. At 90° the predicted large gap lies in the optical band near first-radius immersion. The deep tests at later times cannot establish its earlier absence. A cavity can appear dark near tangency because [water to air reflection becomes total beyond 48.6°](https://openstax.org/books/university-physics-volume-3/pages/1-4-total-internal-reflection). At frame 1200 the trailing cavity has median gray values 27 and 28 at columns 160 and 320 against 132 outside and 128 in the centre over rows 700–829. This demonstrates edge contrast for a large cavity. A thin, smooth gap next to a dark solid has no such calibration. The film disfavors a dark pocket the size of R. It cannot certify wet contact or a universal .003 R detection limit.

## Above the waterline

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
