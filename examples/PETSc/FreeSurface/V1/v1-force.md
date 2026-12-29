# The independent drop passes

Slip 35 passes the predeclared test against a separate set of rigid 6 m/s drops. The largest error is the deficit in the second fifth, .1344 with .1603 allowed. The exit of a fast, grazing sphere requires horizontal force and a release law that these vertical data do not measure.

The [authors' record](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V6_rigid_R2223.csv) is associated with [Antolik et al., JFM, §§2–3, Fig. 3b](https://doi.org/10.1017/jfm.2023.820). Use M = .578 kg, R = .02223 m, ρ = 1000 kg/m³, U = 6 m/s. Integrate their mean accelerometer signal in g, multiplied by Mg and divided by ρπR²U²/2. Sources.py clips each linear segment in Ut/R to the interval in question, without shifting contact or adding a gravity offset to the specific force. The five-trial average and its pointwise variation do not give independent errors for these integrals. These are engineering acceptance bands. The hemispherical nose and its continuation differ from the sphere, particularly near the equator.

|Vertical coefficient|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|
|Measured, finite mass|.84680|.80132|.47795|.31562|.26964|.54226|
|Free 35, 4 R|.90133|.66164|.41317|.31927|.28566|.51622|
|Free 35, 8 R|.90306|.66696|.42092|.32790|.29477|.52272|
|Pitch change at 8 R|−.00079|+.00720|+.02202|+.02367|+.02430|+.01528|
|Step change at 8 R|−.00232|−.00250|−.00194|−.00215|−.00211|−.00220|
|Constant-speed theoretical sphere|.93395|.87483|.55301|.28712|.11759|.55330|
|Prescribed 35, 4 R|.90733|.67176|.42062|.32539|.29146|.52331|
|Prescribed 35, 8 R|.90904|.67757|.42820|.33423|.30089|.52999|

For the free calculation the wide-domain mean force was 14.6074 N. The bottom reached .99332 R at Ut/R = 1. The mean lateral coefficient was 5.44 × 10⁻¹⁴. Coefficients use step impulses integrated over the same time bins. The final pitch is .05 R, dr = 2h, step 1/400. Each change subtracts the .06667 R or 1/200 result with the other setting held fixed. See [all allowances and changes](v1-force.csv) and [input protocol](v1-plan.md).

The [corrected Shiffman–Spencer derivative](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/shiffman_corrected_dmdx.csv) is a second comparison. For penetration x and constant U, the added mass m(x) gives d(mU)/dt = U² dm/dx, so the file's ordinate 2(dm/dx)/(ρπR²) is already the force coefficient. Replacing the free body by prescribed motion gives a mean within tolerance, but bins 2, 3 and 5 fail, despite small pitch and step changes. In the last fifth .30089 exceeds .11759 by .18330 with .08 allowed. The model omits sustained drag mechanisms. This disagreement alone cannot invalidate the measured-force pass.

Even in the successful free test the signed normal impulse beyond 45° was −10.69 mN s, and the minimum effective wall pressure was 88.19 kPa absolute at assumed standard ambient. The test did not require a near-vacuum film. The agreement in total load cannot validate a local pressure deficit of 99 kPa.

## Supplemental 60° test

For the [Miloh approximation](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/Miloh1.pdf), R1 read Figs. 2 and 5 and formed B* = C₁′ sin(2α) and L* = C₂′ sin²α − C₁′ cos²α at α = 60°. Their input readings are recorded in [the plan](v1-plan.md). The derivatives as plotted integrate to about twice the masses inferred from Eq. 35. I retained both the literal and half-height readings. The equipotential planar surface is a substantial approximation.

Prescribing 6 m/s to one vertical radius at h = .05 R, 400 steps and minimum radius 8 R, the calculated brake coefficients were .0893, .2071, .2305, .2250, .2085 and lift .6750, .4930, .3363, .2729, .2371. The means were .1921 and .4029. The last pitch and step changes passed. The literal comparison fails three brake intervals and four lift intervals. Halving the targets still fails three brake intervals and all five lift intervals. In particular late lift .2371 exceeds both .0893 and .0447 by more than .08. These are consistency checks against theory. No experimental 60° force pair enters the verdict.

At the W2/W4 pitch and step, the **original** 4 m/s late force fails at minimum radii 4 and 8 R, .361593 and .368437 against .267068. The published pass used a coarser pitch with a four-times-shorter step. The successful 6 m/s test also used that verification configuration.
