# What the steel images can resolve

**A frame shift near numerical exit is much too small. The published montage leaves appreciable tracking and scale uncertainty.** I keep the paper's Table 1 velocities as the observations. The checks below use public illustrations as a consistency test. They cannot reconstruct the original tracking.

## Definitions

[Lyu, Yun and Wei, §§2–3](https://html.rhhz.net/jmsa/html/20210410.htm) give velocities as positive speeds and the incidence and rebound angles as positive inclinations below and above the horizontal. In [Fig. 1a](https://html.rhhz.net/jmsa/html/PIC/jmsa-20-4-714-1.jpg) the velocity arrows start at the still-water line. The paper sets zero time at first touch and defines duration in the discussion of Fig. 10 through departure from the static surface. It gives 1.5 and 2.5 ms for W1 and W2. W1's centre stays above that plane. I use the first upward crossing by the bottom, consistent with that description. The exact optical feature, threshold, interpolation, smoothing and time window for Table 1 are unspecified. Section 3.3 describes curves for cases 5 and 6. It supplies no estimator uncertainty for the first four exit velocities.

The stated <0.5% error concerns sphere mass, diameter and density. It cannot be transferred to speeds and angles. Rounding to two decimal places would give ±.005 m/s and ±.005° alone. The paper describes one 1280 × 400 side view at 10 kHz with 10 μs exposure. A 0.1 ms frame and a 10 μs exposure are different averaging times. During the exposure the ball moves about 0.51, 0.47 and 0.39 mm at the three reported outgoing horizontal speeds.

## Tests against the exit convention

|W|Rodin ms|Horizontal speed excess m/s|Change 0.1 ms before / after m/s|Reported speed minus its x component m/s|Differential displacement needed per frame mm|
|---|---:|---:|---:|---:|---:|
|2|1.865|2.934|+.023 / −.002|.056|.293|
|3|2.059|3.154|+.029 / −.003|.077|.315|
|4|2.397|6.921|+.024 / −.002|.110|.692|

Computed values use the fine mesh with smaller steps. Even the sign of the earlier shift increases the excess. This tests the local convention on the numerical trajectory only. The W2 duration difference is over six camera frames. A systematic bias in the *difference* between two positions could matter in a one-frame estimate. A fixed offset cancels, and a fit over ten intervals would require ten times the end-to-end discrepancy. An angle convention or the reported rounding cannot bridge this gap. Spin, motion out of plane, refraction at the waterline and track visibility through the W4 curtain remain unmeasured.

## Independent reading of the illustrations

I read the centres horizontally to the nearest pixel in the [Fig. 2 composite](https://html.rhhz.net/jmsa/html/PIC/jmsa-20-4-714-2.jpg). See e1-readings.csv and Readings.py for the approximate positions. The first interval is 0–1 ms. The last is 2.5–4 ms for W2 and W3 and 3–4.5 ms for W4. Treat ±3 pixels at each centre as a reading scenario including occlusion. The drawn 50 mm bars span about 101 pixels (allow ±1). These are analyst choices, with no claim to a statistical coverage level.

|W|First / last secant using bar, m/s|Last / first in pixels per ms|Reading range for ratio|Rodin ratio|
|---|---:|---:|---:|---:|
|2|61.39 / 55.12|.898|.826–.977|.938|
|3|59.90 / 50.50|.843|.772–.922|.889|
|4|66.83 / 48.18|.721|.662–.786|.837|

The W4 first secant would be at least 63.2 m/s, above the 56.51 m/s horizontal launch even allowing the indicated errors. This is inconsistent with a decelerating track under a single literal bar calibration and aligned frames. Do not silently substitute the last bar speeds for Table 1. A common magnification cancels in the ratio. The computed ratio uses the first millisecond of travel and horizontal speed at exit, assuming continued horizontal flight at that speed. In W4 even the high illustrated ratio times the *launch* speed gives 44.39 m/s versus the computed 45.56 m/s, assuming nonincreasing horizontal speed and a last interval representative of flight. W2 and W3 do not separate by this test. Unknown panel shifts, timing, spray and the choice of exit frame preclude a precise correction. This test concerns re-reading the montage. The calibration used by the authors remains unknown.

[Fig. 6](https://html.rhhz.net/jmsa/html/PIC/jmsa-20-4-714-6.jpg) labels cavity lengths 114.8, 134.7 and 172.6 mm. Computed horizontal travels to exit are 104.2, 111.5 and 120.6 mm. Cavity ends and sphere centres differ in that figure. Interpreting W2's cavity length as travel over 2.5 ms gives less than the reported outgoing horizontal speed on average. Hence these lengths and the labelled cavity depths cannot safely be used as sphere displacements. The W4 picture suggests a longer interaction worth resolving with calibrated frame coordinates.
