# Does Rodin reproduce the published rebounds?

**At the nominal settings Rodin retains too much tangential speed. The normal error has no comparably clear direction.** All 18 Fig. 7 launches rebound at N=4, .20 R water and 100 µs on the first attempt. Only 13 and 16 agree with both readings to ±0.04. The tangential result depends strongly on where the true angles lie in their colour bins.

[All 18 markers, V2, A and B](rebounds/q10-table.csv) · [Plan](ReboundPlan.md) · [Method and column definitions](ReboundMethod.md) · [All attempts](rebounds/q10-all.csv)

![Measured speed ratios with reading limits, nominal Rodin ratios and residuals under refinement](q10-rebounds.svg)

## Errors at the colour angles

Errors are computed minus measured, in unsquared speed ratios. The [Fig. 7 readings](https://www.nature.com/articles/ncomms10551/figures/7) allow ±0.04 per ratio and ±5% in W, the ratio of water density times squared incident normal speed to shear modulus. Fig. 7 leaves the rubber and density of each symbol unknown. The primary calculation uses 12.3 kPa and 937 kg/m³. Each marker counts once. The three named checks are separate.

|Component|Mean|Sample SD|Mean absolute error|Positive|Above +0.04|Within ±0.04|Below −0.04|
|---|---:|---:|---:|---:|---:|---:|---:|
|Tangential et|+0.0713|0.0681|0.0765|14|12|6|0|
|Normal en|+0.0265|0.0730|0.0619|11|7|8|3|

The [planned rule](ReboundPlan.md) requires a mean beyond ±0.04 and at least 12 errors of that sign. Only et qualifies. Even moving every et reading up by 0.04 leaves a positive mean of +0.031 and 12 positive errors. Removing any one marker leaves the mean between +0.064 and +0.077 for et and between +0.019 and +0.034 for en. Fitting the next 2 ms of flight gives +0.071 and +0.025. The three largest tangential excesses are at 15 (+0.204), 05 (+0.191) and 14 (+0.179).

## Dependence on W and angle

|Mean signed error|Count|et|en|
|---|---:|---:|---:|
|W below 5|7|+0.055|+0.049|
|5 ≤ W < 15|3|+0.080|+0.029|
|W at least 15|8|+0.082|+0.006|
|Incidence below 30°|11|+0.065|+0.039|
|Incidence at least 30°|7|+0.081|+0.007|

The normal excess is concentrated in the three 11.5° readings, where it averages +0.134. The largest mean tangential excess is +0.146 in the three 34.5° readings. The angle pattern is uneven. Log W and angle have correlation 0.892, so the slopes change when the other variable is included.

|Slope of signed error|et|en|Maximum shift from ±0.04 readings|
|---|---:|---:|---:|
|Per doubling of W alone|+0.009|−0.014|±0.018|
|Per 10° alone|−0.002|−0.041|±0.035|
|Per doubling at fixed angle|+0.049|+0.019|±0.040|
|Per 10° at fixed W|−0.091|−0.074|±0.073|

These are descriptive fits at the plotted coordinates. The last column allows independent reading shifts at fixed W and angle. The uncertainty of the launches is additional.

[Belden et al.](https://www.nature.com/articles/ncomms10551) give approximate power trends for **squared** ratios, with departures near transition. Fitting the same 18 points in both series gives the following exponents.

|Square|Paper trend|Measured fit|Reading range including W|Rodin fit|
|---|---:|---:|---:|---:|
|et²|−1/3|−0.453|−0.584 to −0.336|−0.364|
|en²|−1/2|−0.370|−0.510 to −0.243|−0.405|

Both calculated slopes fall within the corresponding chart ranges. The tangential reference power lies just outside the fitted reading range. The slopes capture the decrease without establishing agreement marker by marker.

## What depends on the assumed launch?

The [full bracket](rebounds/q10-sensitivity.csv) changes one physical input at a time. Angle and rubber changes keep W fixed, so the launch speed changes too. All 18 markers have outcomes at both ends of each bracket. The last column counts markers within both reading limits.

|Scenario|Mean et error|Positive et|Mean en error|Positive en|Both|
|---|---:|---:|---:|---:|---:|
|Nominal|+0.071|14|+0.027|11|2|
|Angle −3°|+0.154|18|+0.044|13|0|
|Angle +3°|−0.019|6|−0.027|7|1|
|920 kg/m³|+0.076|15|+0.029|11|3|
|1,080 kg/m³|+0.038|12|+0.009|9|2|
|28.5 kPa|+0.067|14|+0.036|11|2|
|97.2 kPa|+0.071|14|+0.056|13|3|

The nominal tangential bias **does not persist across the entire bracket**. Only 05, 14 and 15 stay more than 0.04 high in et under every listed scenario. Only 02 and 05 do so in en. Taking the low and high result for each marker gives outer ranges for the means of −0.019 to +0.154 for et and −0.062 to +0.095 for en. These bounds describe the tested scenarios only. There is no basis to pick the best input for each marker.

The smaller angle raises et in all 18 cases. At the larger angle the mean approaches zero, but 10 tangential and 15 normal errors still exceed 0.04 in magnitude. At the smaller angle, the last loaded face for 05 is close to the end of the water mesh, at 22.54 R of 24 R. Only 0.29% of its normal impulse comes after the centre passes 20 R. Excluding that marker leaves the mean tangential error there at +0.150.

**Changing the rubber at fixed W can matter.** The two [planned checks](ReboundPlan.md) both use 937 kg/m³. The triplets below give the computed ratios for 12.3, 28.5 and 97.2 kPa, in that order.

|Marker|en|et|
|---|---|---|
|03|0.460, 0.487, 0.476|0.622, 0.622, 0.596|
|10|0.442, 0.438, 0.425|0.491, 0.476, 0.417|

Both alternatives stay within 0.04 of nominal on 03. The −0.074 tangential change on 10 prompted the [additional 32 launches](ReboundSensitivity.md). At matched time steps, 28.5 kPa changes en by over 0.04 once. Every et change stays within 0.04. At 97.2 kPa the counts are four and five respectively.

For 1,080 kg/m³, markers 17–18 required 50 µs. At 28.5 kPa, 18 required 50 µs. At 97.2 kPa, 11–15 required 50 µs and 16–18 required 25 µs. Those entries therefore include a numerical change relative to the primary series. The [nominal controls](rebounds/q10-controls.csv) at the same steps separate it. For example, the mean et error at 97.2 kPa is +0.071 against +0.090 for 12.3 kPa on the same step schedule. The [summary table](rebounds/q10-stats.csv) also gives the subsets resolved at 100 µs.

## V2, A and B

**V2 is high in normal return but is not clearly an outlier.** At W = 10.32 and 31.9°, the three markers within a factor two in W and 6° are 10, 12 and 13. The film's et = 0.475 is above one and below two (range 0.437–0.647). Its en = 0.573 exceeds all three central readings (0.420–0.511). The lower film limit 0.533 overlaps the highest marker's upper limit 0.551. Widening the window to a factor 2.5 and 9° includes 07–14. Both film values lie inside their ranges, 0.351–0.716 and 0.298–0.633 respectively. The three nearest markers are smaller balls. None identifies the film.

|Case and observable|Measured|N=4|N=8|
|---|---:|---:|---:|
|V2 et, 16–28 ms|0.475 (0.439–0.517)|0.572|0.601|
|V2 en, 16–28 ms|0.573 (0.533–0.650)|0.523|0.521|
|A et, near departure|0.825 ± 0.04|0.883|0.906|
|A en, near departure|0.700 ± 0.04|0.677|0.652|
|B full contact, ms|15 ± 2|17.90|18.25|
|B time to 99% impulse, ms|Unmeasured|15.40|15.05|

The [V2 film](SolidShots.md) shares the tangential excess. Its normal error is negative. The N=4 near-departure en is 0.530, before the flight fit. The fitted N=4 exit is 11.911 m/s at 29.62°, within 0.006 m/s and 0.01° of the earlier [V2 control](BallComparison.md). The measured exit is 10.749 m/s at 36.89°.

A leaves at 14.21 m/s and 12.10° on the coarse grid, within the broad 13.36 m/s ±8% and 13.34° ±2° reconstruction bands. It fails the component test on et. The finer result is 14.55 m/s at 11.36°. B skips on both grids. Its measured wave time of 24 ms gives a measured contact ratio of 0.625. Dividing the calculated spans by that same time gives 0.746 and 0.760. The full spans miss the timing test even though most impulse has arrived by 15–16 ms. B has no measured exit components. No input was fitted on any of these shots.

## Contact times

Of the 74 launches, 36 contact spans lie within the conditional group range, 30 are long and 8 short. See the [timing comparison](ContactTimes.md) for all three endpoint definitions, extensions, retries and the four compatible launches.

## What changes with refinement?

Markers 01, 03, 05, 07, 10, 12, 15 and 18 span W = 0.49–45.17 and angles of 11.5–40.5°. Compare the same eight in every row. Their coarse tangential error is already larger than the mean for all 18.

|Calculation|Mean et error|SD|Mean en error|SD|Both within ±0.04|
|---|---:|---:|---:|---:|---:|
|N=4, .20 R, 100 µs|+0.094|0.076|+0.035|0.073|0/8|
|N=4, .20 R, 50 µs|+0.107|0.082|+0.050|0.077|0/8|
|N=8, .15 R, 50 µs|+0.126|0.073|+0.015|0.040|1/8|

All eight finer tangential predictions rise relative to the first row, by +0.007 to +0.064. Only 01 passes both limits at N=8. At a fixed 50 µs the mean change from the two mesh refinements together is +0.018 in et and −0.035 in en. The actual ball mass rises from 96.33% to 99.06% of the smooth sphere's mass. This comparison does not separate solid resolution, mass and water pitch or establish convergence.

Time resolution matters at the upper end. In 18, N=4 at .20 R gives et = 0.359, 0.426 and 0.451 at 100, 50 and 25 µs. The N=8 value at .15 R and 50 µs is 0.423. Contact endpoints can also move. At 05 the 50 µs N=4 run has 21 later touches after the first qualifying departure. Using the last touch moves et by less than 0.0001 and en by 0.003. Three of the original 18 have later touches. In those three the largest shift from using the last touch is 0.014 in et and 0.007 in en, rounded up.

## Checks and limits

The [attempt log](rebounds/q10-all.csv) contains 285 runs. There are 230 resolved departures including controls, 35 shorter records without a resolved departure and 20 numerical failures. Every requested case has a complete result. The failed histories supply no speed or timing estimate. Six retries lost their launcher records. Their endpoint times and force histories survived and are marked as recovered.

I recomputed all 230 pairs from the individual face impulses, mass and gravity. The largest discrepancy from the velocity ratios was below 8 × 10⁻¹¹. Relative water volume drift stayed below 10⁻¹³ on those runs. The smallest sampled local solid volume ratio was 0.262. The conservation checks do not imply small discretization errors.

Both allocations provided seven usable NUMA domains with 24 physical cores each. [First allocation](rebounds/q10-placement-2134851.csv) and [second allocation](rebounds/q10-placement-2134940.csv) logs verify the requested affinities for all 285 runs and local anonymous pages in every sample. The 18 primary runs took 665–2,054 s each on one core. The eight finer runs took 2,830–13,189 s on six cores each. Across all 11 fine runs average use was 1.13–2.16 cores and throughput 0.036–0.195 water intervals per second. See the [reproduction notes](ReboundReplay.md).

The film's tangential discrepancy recurs across the published set under the nominal assumptions. The normal discrepancy varies substantially between markers. The chart does not identify a unique cause or support tuning one physical parameter from V2.
