# Does moving detachment downstream fix the steady load?

**No.** Each row uses a measured pair from [Hsu & Perry](z5-sources.md). The last six columns are calculated, using pitch .01 R and outlet 10 R. Cp uses cavity pressure as zero. Negative drag is the part of the integral below that pressure.

|σ|Angle °|Drag|Negative part|Minimum Cp|At °|Momentum drag|Peak speed error|
|---:|---:|---:|---:|---:|---:|---:|---:|
|.042|77.7|.2370|−.0618|−.261|68.1|.2367|.0148|
|.049|78.0|.2381|−.0630|−.266|68.4|.2369|.0175|
|.050|76.2|.2532|−.0519|−.233|67.4|.2527|.0178|
|.060|77.0|.2517|−.0562|−.247|68.0|.2502|.0215|
|.083|80.0|.2378|−.0743|−.303|69.4|.2342|.0283|
|.126|81.3|.2484|−.0799|−.326|70.5|.2442|.0325|

The first two miss nearby .278–.280, the next two miss .283–.287 and the last two miss about .30–.32. The .265 low belongs to a smaller sphere with no angle marks. Even that low exceeds the first four predictions by at least .0118. No atmospheric clipping was applied.

At σ=.050, Cp starts at 1.050, falls to .162 at 45°, −.174 at 60°, then recovers from its minimum to −.029 at the last wall sample. The minimum is about −6.76 kPa relative to the air in the cavity at 7.62 m/s. A direct free-angle control at this σ gives 58.71°, minimum −.0021 and drag .32945 at pitch .02. Imposing 76.2° at the same pitch and outlet reduces the positive part by .025 and adds −.052 from tension. This is a substantial pressure trough where a thin separated layer might change the outer flow.

**All fixed angles fail the S4 smooth pressure test.** A delay requiring tension was precisely the hypothesis. Treat these as diagnostics of that imposed wake. In the first four rows changing .02 to .01, radius 24 to 48 or outlet 10 to 16 changes drag by less than .0007 at a time. At .126 extending the outlet shrinks its wake radius from 1.00 to .27 R and shifts drag by .0056. The last three fine rows also miss the .02 speed test. [Every solve](z5-steady.csv) · [Wall samples](z5-wall.csv)

**Reading and outlet checks.** At .01 pitch the four corners of each ±.3°, ±.002 reading box give drag ranges .2337–.2408, .2345–.2414, .2496–.2565 and .2481–.2551 for the first four pairs. These remain low even allowing .004 on drag. The two higher-σ ranges are .2347–.2415 and .2449–.2524. This samples the corners only. A supplementary .005 grid changes each central drag by less than .0003. The peak wake error grows to .018–.035. In all six central cases on both meshes the worst panel is at the outlet, where a unit axial derivative meets prescribed speed above one. Removing the two end panels from the diagnostic leaves a maximum below .016. The full error is retained. The integrated load appears much less sensitive than the velocity there. Direct trapezoids differ from the wall quadrature by less than .00004 over all 63 runs.

## What the measured-angle rule predicts

|U m/s|Re/1000|Limit °|Cut first reaches limit τ|Opening τ|Initial wet °|Wet at 1 °|Post-opening minimum kPa|
|---:|---:|---:|---:|---:|---:|---:|---:|
|2|88.9|84.18|.522|.549|84.19|84.27|−1.09|
|3|133.4|82.31|.506|.530|82.33|82.57|−2.24|
|4|177.8|80.98|.495|.518|81.00|81.09|−3.73|
|5|222.3|79.93|.486|.509|79.96|80.23|−5.53|
|6|266.8|78.75|.474|.498|78.83|79.13|−7.48|

These are calculations, with initial Re inferred at the assumed viscosity. The resolved negative strip has 6–7 panels and spans 2.01–2.38 gaps. The predicted opening at 5 and 6 precedes the fitted Z3 times by .042 and .052. The full angle sweep gives opening times of .482–.539 at 5 and .471–.526 at 6. Even the latest precedes the fitted .55. No angle ramp was used.

|U|Measured 4 / 5|Computed 4 / 5|Sensitivity 4|Sensitivity 5|Measured / computed mean to 1|
|---:|---:|---:|---:|---:|---:|
|2|.373 / .303|.323 / .305|.307–.348|.274–.339|.635 / .566|
|3|.313 / .226|.286 / .259|.266–.313|.227–.293|.541 / .536|
|4|.272 / .195|.279 / .251|.256–.308|.218–.285|.523 / .528|
|5|.278 / .235|.280 / .252|.255–.310|.219–.286|.538 / .527|
|6|.316 / .270|.287 / .260|.260–.318|.226–.293|.542 / .529|

The seven offsets all pass every fifth at 5 and 6. The computed rise from 5 to 6 in fifth 5 is .0075 at the centre, .0070–.0076 at common offsets, against .0343 measured. The angle band alone is broad enough to reverse this small computed difference if varied independently. At 4 the .05 rolling maximum is 1.033, the late half .2846, and the maximum contribution beyond 45° is .115. These pass.

All 35 primary runs cover the requested intervals. The central value at 2 in fifth 3 is .4701 against .5905, low by .0022 beyond tolerance. At 3 it runs high in fifths 7 and 8. At 4 it runs high from fifth 6. Even the smallest result in fifth 11 is .2368 against .1372, above the .2172 upper limit. In fifth 8 the measured rise from 4 to 5 is .0848. Keeping one offset at both speeds gives a fall of .0046–.0056 for every offset. The larger bath also gives a fall of .0048 at the centre. This comparison of speed dependence is descriptive. There is no new acceptance test on the difference. The 2–4 data were outside Z3’s inverse search. All other rigid records have the incomplete 29.64 mm nose. With the inferred join at 48.58°, the rim interrupts attachment well before these smooth limits. [Z4](z4-final.md) reports 5/5, 9/9 and 13/13 passes with pinning at 2, 4 and 6. They give no independent late smooth-wall test.

## Which misses survive the original checks?

On the main mesh 35 of 44 measured fifths pass at the central angle. Including resolution checks, 33 pass, 5 run high, 3 are marginal and 3 lack a control. All five means through 1 pass. At 2 the .0022 excess miss lies inside a .0046 sensitivity sum. At 3 the sixth and seventh are marginal. The eighth exceeds tolerance by .0172 against .0143 numerical sensitivity. At 4 the sixth through ninth fail even allowing the sum. The eighth, for example, has error +.1151 against .080 allowed and .0137 sensitivity. At 4 the last two and at 5 the last one lack the .032 control. The .025 wide tank also loses the last one at 4. Each interruption is a volume stop. These are point comparisons with the published mean. Trial variation and the assumed band can still matter.

**Balances.** Across 35 main trajectories the largest absolute volume, momentum and work defects were .00861, .01045 and .01046 or less. Linear residuals were below 3.4×10⁻¹⁴. Body impulse, body work, ring and sampled pressure integral checks differed by at most 7.3×10⁻¹³, 6.3×10⁻⁸, 9×10⁻¹⁶ and .00368 in their respective units. Intrusion was below 2×10⁻¹⁶ R. In fifth 8 at 4 the wall gives .07945 impulse, the liquid budget .07825. These give force coefficients .253 and .249, both above .218. [Per fifth](z5-budgets.csv) · [Per run](z5-runs.csv)

Only the alternate cut produces a −99 kPa warning. At step 15 near τ=.005012, well before opening, stage minima reach −164 to −1472 kPa from 2 to 6 m/s. These startup pressures are implausible. The central fifths shift by at most .0045. Keep these shifts as sensitivity tests. The 35 main runs stay above −19.56 kPa including the midpoints.

## Supplementary domain and mesh checks

At 4 m/s, keep pitch .020 and change the outer boundary. The last column uses a cylinder approximating the bath. The numbers are computed central loads. The tolerance limit uses the measured mean plus .08.

|Fifth|Upper limit|6 R|9 R|Bath|
|---:|---:|---:|---:|---:|
|6|.2366|.2478|.2390|.2355|
|7|.2251|.2495|.2388|.2345|
|8|.2178|.2533|.2405|.2357|
|9|.2174|.2579|.2432|.2374|
|10|.2124|.2629|.2464|.2398|
|11|.2172|.2683|.2497|—|

The volume limit stops the central bath case at 2.005. Its sixth now just passes, and 7–10 remain high. Only +2° and +3° pass both 8 and 9 in the bath. With +3° the eighth drops to .2040 and all ten available fifths pass. No bath run at 4 reaches the eleventh within the volume limit. At 9 R even +3° still gives .2157 and .2195 in the last two. The central 3 m/s eighth falls from .2736 on the main grid to .2558 in the bath, just under .2565. At 2 m/s all three bath angles miss fifth 3. At 5 and 6 every available force at the angle endpoints passes across the [checks](z5-edges.csv). The 5 m/s bath lacks fifth 10 for the centre and −3°.

At 6 R the difference between pitches .018 and .020 stays below .00033 per fifth for central angles at 4, 5 and 6. At 4 the .018 mesh also completes −3° but loses +3°. Every .016 trial with the original cap loses the detached face at opening, even in the bath. There is no demonstrated continuum limit for this release.

The five .016 replays at 6 R show why. The first step opens a gap at all interior nodes. On the second update the first six interior nodes remain outside the wall. The two nearest the cut and the tip cross inside. The tip is 1.12–1.67×10⁻⁵ R inside, about .25–.37 μm. The single connected face model removes the whole strip up to this last collision. The .001 cap leaves the same pattern in all five cases. This numerical stop cannot be read as physical rewetting.

## Secondary test from wall slip

|m/s|First threshold τ|Arc °|Nonnegative / tested panels|L in fifth 4|L in fifth 5|Last usable τ|
|---:|---:|---:|---:|---:|---:|---:|
|2|.791|89.87|13/24|.296|.230|1.006|
|3|.800|89.79|14/25|.248|.168|1.018|
|4|.804|90.02|15/25|.231|.147|1.022|
|5|.813|89.37|15/26|.224|.137|1.025|
|6|.815|89.46|15/26|.220|.132|1.026|

The threshold first occurs near the join to the cylinder, when the cut is already at 111–113° of arc. [Replays](z5-layer.csv) find nonnegative pressure somewhere in every candidate strip at all 783 full states with a threshold crossing. Each strip has at least three panels. The lack of a continuous tensile path prevents opening. All five remain attached and fold soon after τ=1. At 2 m/s the third and fourth are marginal and the cut control fails before the fifth ends. At 5 the fifth runs low. At 6 the fourth and fifth run low. The first five at 3 and 4 pass. In total 21 of the 25 computed fifths pass directly. Treat the other 19 fifths as unavailable. This test combines an instantaneous estimate of a shear zero with an assumed gas access rule. Failure cannot distinguish these assumptions or rule out viscous delay.

## How much of S2 drag comes from the grid?

These are prescribed A calculations at σ=0. The first three rows come from [S4](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S4/s4-table.csv). The next two were withheld from the old line. The final row checks time at .05.

|Pitch|Step|Drag 7–10|Old line|Pressure part|Film part|Pressure extent °|Wet equivalent °|
|---:|---:|---:|---:|---:|---:|---:|---:|
|.100|.0125|.40089|.40091|.34464|.05625|60.07|85.36|
|.075|.0125|.38041|.38035|.35857|.02183|58.61|82.04|
|.060|.0125|.36799|.36802|.36065|.00734|58.97|79.75|
|.050|.0125|.36029|.35980|.35921|.00108|58.43|78.02|
|.045|.0125|.35750|.35569|.35860|−.00109|58.52|77.13|
|.050|.00625|.36023|.35980|.35312|.00711|58.18|77.94|

**Computed.** The .06 repeat matches S4 history and rings byte for byte. All four new runs pass the [checks](z5-pitch.csv). Unit means at .045 are .35810, .35742, .35700. All spans are below .00111. No angular port load or rear pressure remains after 2. At .045 the signed film correction is negative. The combined wall impulse never pulls. Halving the time step moves about .006 between stages while changing total drag by −.000068.

Of the .01048 drop from .06 to .045, .00798 comes from the first 45°. Axial force per area on the first 15° drops from 1.055 to 1.036 in dynamic pressure units. Pressure extent stays close to the smooth angle. Wet area alone would suggest a misleading match to the photographs.

**Inferred.** The old line .31869 + .82220 h predicts the new values to .00050 and .00182. Successive slopes are .819, .828, .769 and .558. A first-order trend explains much of the change, with flattening on the last pair. Actual chart and outer radii vary with pitch. S4’s separate domain effects reached .0052, larger than the last .00279 refinement. There is no clean asymptotic order here.

|[Fit](z5-fits.csv)|Zero pitch|Fraction of .06 excess over .309 removed|
|---|---:|---:|
|Old three|.31869|84%|
|All five|.32070|80%|
|Last three|.32531|72%|
|Last pair|.33240|60%|
|Quadratic, all five|.32702|69%|

The two new grids directly remove 18% of the .059 excess over .309. Removing most of it requires extrapolation. The all-five line would remove only 46–58% of the .06 gap to measured .265–.287 and would still sit .034–.056 high. Those measurements have positive σ. Even the smooth solver rises from .3088 at zero to .3251 at .04 at fixed .02 pitch. Grid refinement alone gives no agreement with the tunnel.

## What transfers to oblique entry?

Use the [S3 dimensions](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S3/s3-methods.md) and ν=10⁻⁶ m²/s for scale estimates. A 7 mm steel sphere at 13–58 m/s spans Re=91,000–406,000. A 52.4 mm rubber ball at 13–16 m/s spans 681,000–838,000. Both upper ranges exceed the frozen interpolation. A 99 kPa margin to vapour pressure divided by dynamic pressure falls from 1.17 at 13 to .77 at 16 and .059 at 58. An air path to the atmosphere gives a different cavity pressure. The low speed entry test cannot distinguish these limits at high speed.

Track pressure, local slip, contact, access to air and force by surface sector. Check numerical sensitivity of the front load. Oblique motion and spin give different advancing and receding sides. Rubber changes curvature and speed during impact. Surface condition and wetting can change either edge. A single polar limit or opening time cannot be carried over from these tests. No free ball or steel trajectory was run.
