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

## What the measured-angle rule predicts

|U m/s|Re/1000|Limit °|Cut first reaches limit τ|Opening τ|Initial wet °|Wet at 1 °|Post-opening minimum kPa|
|---:|---:|---:|---:|---:|---:|---:|---:|
|2|88.9|84.18|.522|.549|84.19|84.27|−1.09|
|3|133.4|82.31|.506|.530|82.33|82.57|−2.24|
|4|177.8|80.98|.495|.518|81.00|81.09|−3.73|
|5|222.3|79.93|.486|.509|79.96|80.23|−5.53|
|6|266.8|78.75|.474|.498|78.83|79.13|−7.48|

These are calculations, with initial Re inferred at the assumed viscosity. The resolved negative strip has 6–7 panels and spans 2.01–2.38 gaps. The predicted opening at 5 and 6 precedes the fitted Z3 times by .042 and .052. No angle ramp was used.

|U|Measured 4 / 5|Computed 4 / 5|Sensitivity 4|Sensitivity 5|Measured / computed mean to 1|
|---:|---:|---:|---:|---:|---:|
|2|.373 / .303|.323 / .305|.307–.348|.274–.339|.635 / .566|
|3|.313 / .226|.286 / .259|.266–.313|.227–.293|.541 / .536|
|4|.272 / .195|.279 / .251|.256–.308|.218–.285|.523 / .528|
|5|.278 / .235|.280 / .252|.255–.310|.219–.286|.538 / .527|
|6|.316 / .270|.287 / .260|.260–.318|.226–.293|.542 / .529|

The seven offsets all pass every fifth at 5 and 6. Their central fifth 5 values differ by only .0075 against .0343 measured. The angle band alone is broad enough to reverse this small computed difference if varied independently. At 4 the .05 rolling maximum is 1.033, the late half .2846, and the maximum contribution beyond 45° is .115. These pass.

All 35 primary runs cover the requested intervals. The central value at 2 in fifth 3 is .4701 against .5905, low by .0022 beyond tolerance. At 3 it runs high in fifths 7 and 8. At 4 it runs high from fifth 6. Even the smallest result in fifth 11 is .2368 against .1372, above the .2172 upper limit. The series at 4 should fall below the faster records but stays close to them. The 2–4 data were outside Z3’s inverse search. All other rigid records have the incomplete 29.64 mm nose. With the inferred join at 48.58°, the rim interrupts attachment well before these smooth limits. [Z4](z4-final.md) reports 5/5, 9/9 and 13/13 passes with pinning at 2, 4 and 6. They give no independent late smooth-wall test.

**Reading and outlet checks.** At .01 pitch the four corners of each ±.3°, ±.002 reading box give drag ranges .2337–.2408, .2345–.2414, .2496–.2565 and .2481–.2551 for the first four pairs. These remain low even allowing .004 on drag. The two higher-σ ranges are .2347–.2415 and .2449–.2524. This samples the corners only. A supplementary .005 grid changes each central drag by less than .0003. The peak wake error grows to .018–.035. In all six central cases on both meshes the worst panel is at the outlet, where a unit axial derivative meets prescribed speed above one. Removing the two end panels from the diagnostic leaves a maximum below .016. The full error is retained. The integrated load appears much less sensitive than the velocity there. Direct trapezoids differ from the wall quadrature by less than .00004 over all 63 runs.
