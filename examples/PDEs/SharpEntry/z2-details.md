# Force, geometry and uncertainty over the first radius

## What changed since Z1

The lead's interpretation is supported. In Z1 free 6 on the vertical continuation at 70–75° in the last fifth, the equivalent thickness in the wall support fell from .008420 to .004175, .002077 and .001033 R as n doubled from 80 through 640. The turning load fell from −.00919 to −.00112. The last full support stayed near 58°. A partially occupied wall volume had zero pressure multiplier. The [calculation from the Z1 profiles](z2-status.md) gives no evidence that the exterior water was pulled around the wall by a layer of finite thickness. It cannot locate a microscopic separation line.

In Z2 the water is a connected fitted domain up to an explicit transverse cut. For **free 6** on the cylinder, the exterior free surface at wall arc 110° at τ=1 lies .08403, .08349, .08383 and .08351 R outside the wall for h=.040, .032, .025 and .020. On the sphere it lies .07638 R out at h=.025. At 75° the late ray runs into the pool and reaches the tank. The [layer table](z2-layer.csv) labels this case “tank” and leaves rays beyond the retained end blank. Use the first intersection in normal distance. On the cylinder write arc length as degrees of s/R. There is no bend on the straight section.

![Retained surface and contact geometry](z2-surface.svg)

In fifths 4 and 5 the free 6 cylinder cut averages 101.73° and 120.59°. Wall elements in tension contribute −.14424 and −.18560 to L. The released contact averages 58.52° and 58.07°, with net tensile contributions below .000001 in magnitude. The corresponding attached sphere values are −.13535 and −.13894. Above 90° the spherical wall normal reverses its vertical component, so suction can *add* upward force. The cylinder has zero axial normal there. The attached cut marks the extent retained for calculation. The advancing spray front beyond it is unknown. See the [five-degree pressure integrals](z2-angles.csv).

## Scores on the original clock

Integrate in τ=Ut/R using initial U, without shifting or stretching either record. L is upward force divided by ½ρπR²U². Multiply the rigid records in g by .578 × 9.81, without offset. Integrate their piecewise linear traces and the [corrected Shiffman–Spencer derivative from the same repository](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) using the saved R1 copies. All fifths have width .2. Use the h=.025 series with d₀=.005, tank radius and depth 6, step cap .002 and displacement multiplier .58. The two attached continuations share the lower hemisphere. There is one released trajectory for both.

|Motion and law|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|:--|--:|--:|--:|--:|--:|--:|
|Corrected theory|.93395|.87483|.55301|.28712|.11759|.55330|
|Prescribed 6 attached sphere|.93806|.75852|.41738|.23000|.17383|.50356|
|Prescribed 6 attached cylinder|.93806|.75852|.41738|.22093|.13132|.49324|
|Prescribed 6 released|.93806|.77095|.51287|.43991|.41345|.61505|
|Rigid 6 measured|.84680|.80132|.47795|.31562|.26964|.54227|
|Free 6 attached sphere|.93188|.74623|.41066|.22792|.17189|.49772|
|Free 6 attached cylinder|.93188|.74623|.41065|.21958|.13221|.48811|
|Free 6 released|.93188|.75814|.50180|.42888|.40212|.60456|
|Rigid 4 measured|.86945|.80591|.47089|.27179|.19545|.52270|
|Free 4 attached sphere|.93424|.75246|.41963|.23997|.18764|.50679|
|Free 4 attached cylinder|.93424|.75246|.41962|.23137|.14722|.49698|
|Free 4 released|.93424|.76456|.51143|.44102|.41654|.61356|

![Attached and released force averages](z2-force.svg)

The finest released Z1 prescribed sphere gave .94017, .79894, .53553, .45856, .43147. The Z1 released cylinders gave .93390, .78538, .52363, .44663, .41921 at free 6 and .93617, .79157, .53306, .45864, .43363 at free 4. Both sharp laws stay within the predicted .08 in the first two fifths. The independent sharp release lowers the last fifth by about .017–.018 but still overshoots both rigid measurements. The attachment prediction survives for all three motions and both shapes. In both late fifths the measured central values lie between the two laws in the [paired comparison](z2-law.csv). The free 4 sphere lies only .00781 below the measured fifth 5, less than the cut uncertainty. The bracketing is descriptive. It cannot establish a mechanism or a fraction of attachment.

Apply the frozen Z1 fifth bands max(.08,.2 reference), mean band 15% and extra 4 m/s bands 25%. A band edge within the extended variation is marked uncertain. The [score table](z2-scores.csv) also gives the point verdict, signed errors and all individual changes.

|Reference and prediction|Fifths 1–2|Fifth 3|Fifths 4 and 5|Mean|
|:--|:--|:--|:--|:--|
|Theory, prescribed sphere attached|Pass|Low|Pass, uncertain|Pass|
|Theory, prescribed cylinder attached|Pass|Low|Pass, pass|Pass|
|Theory, prescribed released|Pass|Pass|High, high|Pass|
|Rigid 6, prescribed or free sphere attached|Pass|Pass|Uncertain, uncertain|Pass|
|Rigid 6, prescribed or free cylinder attached|Pass|Pass|Low, low|Pass|
|Rigid 6, prescribed or free released|Pass|Pass|High, high|Pass|
|Rigid 4, free attached, either shape|Pass|Pass|Pass, pass|Pass|
|Rigid 4, free released|Pass|Pass|High, high|High|

All three free 4 calculations reach a .05 rolling mean peak of 1.03253 against 1.05. Their means over .5–1 are .24203, .22242 and .43897 for sphere, cylinder and released against .26707. The first two pass, the third is high. All transmit load beyond 45°. Horizontal mean B is exactly zero by symmetry. For prescribed motion the comparison with the moving rigid instrument is a cross-check at a different mass constraint.

## How early is the agreement?

Use the integral from first touch divided by elapsed time. The disk contribution in the primary first fifth is .00780 from J₀=.00244949. A smaller start improves the test close to contact. Dashes denote time at or before initialization. Z1 uses the final .0025 radial pitch and .000125 cap in z1-early.md.

|Prescribed 6 cumulative L|.005|.01|.02|.05|.1|.2|
|:--|--:|--:|--:|--:|--:|--:|
|Leading disk|.31188|.44106|.62376|.98625|1.39476|1.97249|
|Corrected derivative|.18160|.29808|.44292|.66048|.82061|.93395|
|Z1 sphere released|.28152|.38460|.50819|.70269|.85441|.94017|
|Z2 .04 start .001|.28586|.38699|.51502|.71576|.86014|.93420|
|Z2 .04 start .002|.29085|.39006|.51692|.71674|.86072|.93453|
|Z2 .025 start .0025|.29477|.39315|.51955|.71904|.86270|.93657|
|Z2 .025 start .005|—|.40716|.52826|.72357|.86536|.93806|

The earliest resolved cumulative observation is .18983 at .002 for the .001 start. Differences near contact remain appreciable. Halving .005 at fixed .025 pitch moves the first fifth by at most .00149 and later fifths by at most .000093 across motions and laws. See the [early integrals](z2-early.csv). The startup approximation is adequate for these fifths. It cannot validate an instantaneous entry peak.

[Battistin and Iafrati (2003), pp. 657–661](https://doi.org/10.1016/S0889-9746%2803%2900010-0) give the leading small-penetration sphere coefficient 12√(3τ)/π ≈ 6.61√τ and describe definitely negative pressure in the jet at penetration about .43 R in their constant-speed, zero-gravity solution. The disk row integrates that asymptote. It is inappropriate as a nonlinear first-fifth target. At the first stored prescribed attached state past .43, d=.430733, the wall minimum is −5.985 kPa and the penultimate panel mean is −.13035 ρU². This confirms the sign by .43. The same panel position first becomes tensile at .25361 here and its timing follows the trim transition. The paper does not supply a computed detachment time. I could not read reliable nonlinear force ordinates from Fig. 13 in the [paper copy](https://www.electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Fluids%20and%20Structures/2003%20Volume%2017/5/643-664.pdf#page=15). A secondary source allows a limited numerical comparison below.

[De Backer et al. (2010), pp. 125–126, Fig. 9](https://www.vliz.be/imisdocs/publications/278741.pdf#page=8) identify the solid grey curve as the Battistin and Iafrati result. I read it by eye at the four interior tenths. In a six-pixel-per-point rendering with crop margins 60, 520, 300, 48 points from left, bottom, right and top, the plotting box spans pixels 139–1340 horizontally and 1242–90 vertically. The grey trace crosses the four grid lines near rows 490, 555, 688 and 821. Allow about ±.015 in L for graphical reading. These are secondary readings, with rounding and unknown replotting error. I did not read an exact maximum, the origin, the interval after .4 or a fifth integral from this figure.

|Depth/R|Published curve, approximate|Z2 wall at depth|Z2 mean over ±.005|Z2 range across selected controls|
|--:|--:|--:|--:|--:|
|.1|1.045|1.039|1.039|1.037–1.046|
|.2|.955|.955|.952|.952–.956|
|.3|.770|.764|.758|.750–.781|
|.4|.585|.568|.566|.558–.586|

The prescribed attached sphere follows the early curve closely. The difference at .4 slightly exceeds the reading allowance, where transition sensitivity is already visible. See the [point comparisons](z2-published.csv) for the controls included. The published pressures and the release rule were never fitted to this curve.

## Resolution and model sensitivity

The [plan](z2-plan.md) records method changes during development. The proposed .01 pitch was replaced by a stable three-pitch sequence plus an additional .02 check. The local jet spacing is graded. At prescribed 6 the primary sphere takes 8,189 steps, with reported bounds from 7.73e−7 to .00164 and at most 3,147 potential degrees of freedom in the full-step records. The cap alone has little effect during early rapid motion. Halving the allowed displacement tests that part separately.

|Free 6, h/R|Cylinder 4|Cylinder 5|Sphere 4|Sphere 5|Released 4|Released 5|
|--:|--:|--:|--:|--:|--:|--:|
|.040|.219373|.132117|.228013|.171516|.428771|.402079|
|.032|.219427|.132055|.227798|.172164|.428855|.402093|
|.025|.219584|.132210|.227921|.171888|.428878|.402117|
|.020|.219571|.132205|.227931|.172250|.428897|.401979|

Across the three motions and three solutions the largest absolute fifth changes are .000960 from .032 to .025 and .000602 from .025 to .020. Halving the cap changes up to .000083, halving both cap and displacement up to .000774 on .025. Increasing the radius and depth together from 6 to 9 changes up to .007158. Every specified last-change check passes. The increments reverse sign in several places. Even the .020 change can be larger than its predecessor, as in the spherical fifth 5. There is no demonstrated asymptotic order.

For each observable add the larger of the last two absolute mesh changes, the larger of the two .025 time changes, the width change, the change from .005 to .0025 start and the joint cut change. For the extended variation use the larger of joint or late-only cut changes and add the largest successful transition change, the dry-surface projection change and the longer release patch change. This is a sensitivity estimate. It does not bound unknown errors in the cut model, geometry, dissipation or physical assumptions. It excludes failed calculations. For free 6 the resulting variations for fifths 4 and 5 are .0051 and .0059 on the cylinder, .0196 and .0510 on the sphere and .0055 and .0073 on release. The force differences between the laws exceed these variations by a wide margin. See [all changes](z2-controls.csv).

The paired cut changes early length from .85 to 1.15 local gaps, late trim from .20 to .25 and detached trim from .30 to .33 times relative travel. It shifts any fifth by at most .008141. Changing the late limits alone shifts up to .020077, evidence that early and late changes can cancel. Moving the transition alone shifts up to .027105. In the following prescribed runs the second panel is counted back from the moving end of the attached solution. Its sign is sampled at full steps.

|Transition depth|First negative second panel after .2|Release depth|Attached sphere 5|Attached cylinder 5|Released 5|
|--:|--:|--:|--:|--:|--:|
|.20|.20389|Lost face|.19522|.13139|—|
|.25|.25361|.29788|.17383|.13132|.41345|
|.30|.30256|.34659|.15827|.13137|.41355|
|.35|.35315|.38424|.14672|.13139|.41354|

The primary prescribed release begins at 55.49°. Requiring three thicknesses of contiguous tension instead of two delays this to .32418 R at 57.32°, changing fifth 2 by about .00210 and neither late fifth by more than .00005. The two free primary releases occur at depths .29813 and .29809 for 6 and 4 respectively. These onsets depend on the artificial outlet. The sign of the late effect is more robust than the time of separation.

## Mass, impulse and energy

The [equations and signs](z2-methods.md) use the body force upward and liquid momentum upward. Quantities below use units ρR³, ρR³U and ρR³U². Cut totals include the common start. The resolved work starts at d₀. Actual depth and downward speed at τ=1 are in R and U. Pressure impulse includes the analytic start.

|Motion and law|Depth|Speed|Impulse N s|Cut mass|Cut momentum|Cut energy|Work|
|:--|--:|--:|--:|--:|--:|--:|--:|
|Prescribed 6 sphere|1|1|.05214|.07111|.10001|.19684|.78854|
|Prescribed 6 cylinder|1|1|.05107|.06815|.10127|.19341|.77233|
|Prescribed 6 released|1|1|.06368|.12461|.14406|.23283|.96367|
|Free 6 sphere|.993121|.991199|.05153|.07095|.09943|.19540|.77513|
|Free 6 cylinder|.993153|.991485|.05054|.06811|.10073|.19211|.76018|
|Free 6 released|.992325|.988009|.06259|.12294|.14196|.23028|.94096|
|Free 4 sphere|.996812|.998500|.03498|.07073|.09928|.19574|.79126|
|Free 4 cylinder|.996846|.998793|.03430|.06790|.10060|.19241|.77591|
|Free 4 released|.996014|.995312|.04235|.12313|.14217|.23106|.95789|

The cut carries substantial energy. For example, the following values compare wall integration with independent field differences in the last fifth of free 6. The bottom and gravity terms matter in the impulse comparison.

|Law|Pressure impulse|From momentum|Work|From energy|
|:--|--:|--:|--:|--:|
|Sphere|.054000|.052063|.053520|.054114|
|Cylinder|.041535|.041100|.041171|.041394|
|Released|.126329|.126373|.124888|.124912|

Across the accepted series the maximum absolute cumulative defects are .005975 in volume, .013844 in momentum and .017489 in energy, within .01, .02 and .02. The worst fifth defects in momentum and energy are .003719 and .007336 or less. See [all 760 intervals](z2-budgets.csv). The cumulative impulse computed a second way by endpoint trapezoids differs by at most .002091. The free-body impulse discrepancy is below 1e−8. The corresponding body energy difference reaches 2.89e−8 with explicit midpoint. This exceeded an extra 1e−8 debugging assertion, so that quantity is reported directly. The predeclared liquid energy and impulse gates are unchanged. The balances do not cover the idealized time before initialization.

## Pressure warnings and geometry at intermediate stages

**The alternate early trim violates the −99 kPa warning level.** No primary calculation triggers it. The minima below are in kPa gauge. Each trajectory includes its common prefix. The two attached shapes and release reach the same minimum for a given motion at the primary setting. Changing the trim before .2 affects all three branches.

|Motion|Primary full steps|Primary all stages|Longer early cut full steps|Longer early cut all stages|
|:--|--:|--:|--:|--:|
|Prescribed 6|−16.57|−19.74|−1158.37|−1473.07|
|Free 6|−16.40|−19.55|−1152.54|−1471.87|
|Free 4|−7.34|−8.74|−514.95|−654.88|

At the most negative prescribed full step, τ=.00501023, the minimum is on the terminal panel with just one negative panel behind it, spanning .268 thicknesses. At the worst midpoint τ=.00501131 the terminal minimum has two behind it spanning .563 thicknesses. Neither meets the three-panel and two-thickness rule. In the common prefixes no negative patch touching the penultimate panel at a full step spanned even .28 thicknesses. See [full-step candidates](z2-warnings.csv) and [midpoint warnings](z2-midpoints.csv). The very small gaps and high speeds at initialization make the pressure near the artificial boundary unreliable. With no cavitation physics the excursions cannot be interpreted as physical absolute pressures. They were retained in the sensitivity study, without clipping. The pressure extrema depend much more strongly on the cut than the fifth averages.

Replaying all 188 accepted records gave 935,433 field evaluations including midpoints and re-solves at contact changes. All originally stored columns matched with maximum absolute difference zero. The largest linear residual was 3.25e−14 or less. In these [stage checks](z2-stages.csv), the smallest radial clearance of the detached faces sampled above the equator was .06352 R. There is no indication of contact with the cylinder extension. Below the equator, inner trace points can lie inside the sphere by up to 5.94e−5 R near moving contact, compared with 4.80e−6 R at the less frequent saved curve nodes. The explicit projection control reduces the overshoot to roundoff on the primary mesh. The largest change in a primary fifth is .000142.

These checks limit what can be inferred. There is a resolved response to retaining a turning layer within this family of truncated sheets. Unknowns include how a full uncut jet would develop, the physical onset of separation, the role of air or cavitation and the experimental contact history. No fitting or mixing of the laws was used.
