# L1 · Verification before free shots

Use donor transport P1b. [Early means](l1-early.md) give the final pass at both component and refinement limits. The [predeclared](l1-plan.md) vertical check gives the following coefficients. Time is in R/V₀. The last column integrates normal impulse past 45° in ρR³V₀.

|h/R|Steps|Peak .05-window mean|Centre time|One-step peak|Steep impulse|
|---|---:|---:|---:|---:|---:|
|.10000|100|1.10212|.085|1.20215|.10483|
|.10000|200|1.11557|.080|1.59296|.10434|
|.06667|100|1.04726|.105|1.09078|.10216|
|.06667|200|1.05492|.090|1.28514|.10192|

The approximately 1.05 peak from the [rigid nose experiment](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/slamming-forces-during-water-entry-of-a-simple-harmonic-oscillator/4E80C056B7CF95B96714AB11BDF938DF) is inside the planned comparison band. Both changes to the final windowed value are below .13125. The raw peaks are sensitive to the step. At the final setting the vertical centre fell .9956 R, reaching steep loading. The peak itself came early. This check gives no independent measurement of the late pressure distribution or oblique ventilation.

P1a missed the still speed limit. Reducing the pressure correction tolerance to 10⁻¹² of local fill (P1b) reduced the observed maximum to 7.03 × 10⁻¹². The hydrostatic check applies the discrete gravitational load using differences of a reference head. The impact runs neglect fluid gravity. In the free balance check (radius 3.5 mm, vertical speed √1000 m/s, tU/R=.2, pitch .12 R, step .005) the largest absolute scaled residuals in mass, horizontal momentum, vertical momentum and kinetic energy were below 2.26 × 10⁻¹³, 1.37 × 10⁻¹⁷, 2.50 × 10⁻¹⁵ and 2.52 × 10⁻¹⁴. Of .29394 scaled work, .08005 went into the projection loss and .05717 into donor mixing. Reconstruction 1 produced a projection gain .02111 with lateral drift. Exclude it.

Freeze donor scheme 0 at outer radius 4 R for shots. Select angular and first radial pitches .15 and .10 R and dimensionless steps .02 and .01. These keep a horizontal crossing of a near-pole element above four steps. The early force tests require finer pitches, so check the effect of spatial coarsening separately. Stop at bottom depth 1.25 R (centre −.25 R) to avoid assigning an outcome after leaving the chart. The outer boundary in angle is at least 2.4 in stereographic coordinates. This is a short-time model.

## Replacement after the horizontal control

The donor flux fails even for horizontal translation tangent to a stationary pool. Its .10 R mean lift is 2.874 N. The cut scheme gives zero mean forces in the same control and at .06667 R. The updated oblique numbers are in l1-early.md. The new vertical windowed peaks at (.10 R, .06667 R) are (1.11675, 1.05210) for 100 and (1.11618, 1.06123) for 200 steps. The finer 200-step raw peak is 1.28218 and the steep impulse .10236. Both retention and ITTC variants pass the two verification comparisons as well. ITTC is applied on the pressure support only. Repeat the shot series as specified in l1-extension.md. Include a separate column for saturated wall area to within the 10⁻⁷ phase bound tolerance.

## Why a second vertical measure changed the decision

P1b, P2 and P3 passed the original peak test. The early peak does not test the mean vertical force once the nose has entered half a radius. The extension records when the public data became available here and when the extra check was added. Keep both tests. The [data file](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V4_rigid_R2223.csv) at 4 m/s contains the authors’ mean acceleration history. Scale the g readings by .578 × 9.81 / (500 π .02223² 4²). Its one-sample maximum through the first radius is 1.07068. The paper’s approximate peak 1.05 remains the target for the computed rolling mean. The separate mean over the second half is .26706757, giving an upper limit .33383446. Integrate the data with linear segments, with no fitted lag. Average each computed step by its impulse. All specified boundaries coincide with step ends.

### Verification of the last slip model

Trial 35 uses the clipped horizontal flux and midpoint momentum. The wall film spreads until it releases or crosses the equator. It can sustain tension. The still test with h=.12 R and initial radial pitch .24 R reached 6.385 × 10⁻¹² in speed and 1.345 × 10⁻¹³ in volume error. The moving balance test gave peak absolute errors 9.49 × 10⁻¹³, 4.05 × 10⁻¹⁷, 2.28 × 10⁻¹⁵ and 6.20 × 10⁻¹⁵ in volume, x momentum, z momentum and water energy. The .10 R horizontal control had zero net impulse.

|Oblique h/R|Steps|Brake N|Lift N|
|---|---:|---:|---:|
|.03333|80|.124322|1.277825|
|.025|40|.111341|1.240299|
|.025|80|.113916|1.233923|

Both separate changes are inside .015876 and .147 N. On the larger 4 R shell the .05 R result fails brake (.142176 N). The .04 and .03333 R short-test meshes give .127655 / 1.332283 and .125313 / 1.289878 N, within both allowances. The short test grades the outer angles sooner than a complete trajectory does.

|Vertical h/R|Steps|Average peak|One-step peak|Mean in second half|Full mean|Signed normal impulse past 45°|
|---|---:|---:|---:|---:|---:|---:|
|.06667|100|1.08270|1.11884|.307329|.513520|−.218749|
|.06667|200|1.02286|1.21124|.305590|.510772|−.218550|
|.05|100|1.04779|1.08401|.321457|.521757|−.171624|
|.05|200|1.02676|1.14472|.326870|.523941|−.159560|

At .05 R and 200 steps the five successive fifths give mean coefficients .90584, .66881, .42122, .32835 and .29549. The measured means are .86945, .80591, .47090, .27179 and .19545. The final fifth is 51% high even though the full mean is only .24% high. The individual fifths are diagnostics. The two acceptance comparisons and both changes pass for this nominal domain. The negative signed impulse means the computed net normal contribution on the steep portion is tensile. The measurement supplies total vertical force and cannot confirm the sign on individual parts of the surface.

