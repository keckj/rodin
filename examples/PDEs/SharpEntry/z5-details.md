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
