# What survives the change of nose?

The trailing body of the stiff printed assembly has a larger late signal than the rigid aluminium impactor at 4–6 m/s. The difference survives early normalization, two oscillation checks and modest timing changes. It is compatible with a wetting effect. The available trials cannot isolate wetting.

## Mass and the acceleration scale

[Antolik et al.](https://arxiv.org/pdf/2304.08672v3), Table 1, §§2–3 and Appendix A, give .578 kg for the small rigid impactor. The .592 kg in Figs. 2 and 3d refers to the low-stiffness assembly. The 21,600 N/mm instrument has solid acetal plates. The body weighs .514 kg and the carrier .033 kg. Add the printed .029 kg or aluminium .126 kg piece and typically .040 kg for the stiff flexures. The inferred totals are .616 and .713 kg. Half the flexure mass on each side gives nose fractions .133 and .251. The authors use individual masses in their plots. The [data files](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) give no individual masses. Keep .12 and .24 as labels.

Multiply the lead's stiff values by 1.041 or 1.204 for those typical masses. Aluminium fifth 1 at 3–6 becomes .892, .935, .995, .963 against rigid .914, .869, .931, .847. The apparent systematic early deficit disappears. [All original and rescaled fifths](z4-records.csv)

## Late averages over .6–1

Values use nominal masses and the initial speed. The stiff columns are scaled **body deceleration**, a proxy for water force. The next two columns are the printed minus rigid difference after normalizing to the same 0–.4 average, and after independently smoothing both over one printed period. The last two give upper bounds on trial SD of each raw average.

|m/s|Printed|Rigid|Matched early|Smoothed|SD printed|SD rigid|
|--:|--:|--:|--:|--:|--:|--:|
|2|.342|.338|+.004|+.005|.102|.093|
|3|.315|.269|+.030|+.043|.094|.039|
|4|.352|.234|+.103|+.115|.157|.022|
|5|.351|.257|+.083|+.094|.022|.042|
|6|.366|.293|+.058|+.076|.073|.018|

Matching the early average removes any constant multiplier. Matching only the late values at 4–6 would require .409, .450 and .492 kg, below even the body mass. With .592 kg, independent ±2.5% speed and ±50 µs start perturbations still leave at least .083, .057 and .030 difference on the tested grid. At 3 the fourth fifth alone gives no robust excess. At 2 the mean difference is small and the fourth fifth changes sign relative to the faster cases. A positive late-to-early ratio difference persists at 3–6 on supported timing grids. Shifting window zero earlier would require missing pre-impact data.

The camera speed and the accelerometer zero use different procedures. Section 2.2 reports 20 kHz sampling, free-fall subtraction, peak cross-correlation and zero by visible departure. No per-trial alignment, pre-zero trace, filter response or exact offset is available. These perturbations test sensitivity only. At 5 the rigid signal starts at .271 g. Its equivalent coefficient .079 is comparable with the contrast. It cannot be used as a known baseline.

Given common aligned trials, the SD of a weighted average is bounded by the same nonnegative weighted sum of pointwise SDs by the triangle inequality. Covariances and individual traces are absent. Figure 5 reports at least three trials for peak errors. The contrast at 5 exceeds the sum of the two SD bounds, but the contrasts at 3, 4 and 6 do not. This comparison gives no significance level.

## Oscillations and matched stiffness

The undamped two-mass estimate √(k/μ)/(2π), with reduced mass μ, gives 2.774 and 2.020 kHz. A harmonic plus slow trend fitted to the aligned means gives 2.720–2.870 and 2.080–2.135 kHz. Fitted amplitudes are .13–.26 and .15–.47. An integral over a few cycles can retain a phase-dependent contribution. The printed late window covers 4.03 to 12.76 periods.

In the paper's linear undamped axial model, the coefficient of net force is y + y″/ω² for scaled body deceleration y and physical time derivatives. This follows by eliminating the spring displacement using the body equation. Using endpoint slopes to correct the integral gives printed .342, .312, .349, .351 and .370. At 5 it moves the fourth and fifth individually by about −.020 and +.019. Smoothing and the oscillator correction are diagnostics. The high-stiffness assembly also has lower bending modes. Its in-water transfer function and damping are unmeasured here. [Frequency, window and sensitivity results](z4-ringing.csv)

Stiff aluminium truncates early. Compare the three records from .6 to the last common time capped at 1. The two corrected columns use the local slope calculation. For stiff aluminium at 5 the interval covers only 1.56 cycles.

|m/s|End|Printed|Metal|Rigid|Printed corrected|Metal corrected|
|--:|--:|--:|--:|--:|--:|--:|
|2|.867|.363|.413|.357|.363|.417|
|3|.770|.339|.314|.328|.324|.300|
|4|.819|.371|.257|.268|.362|.244|
|5|.765|.375|.192|.285|.370|.245|
|6|1|.366|.223|.293|.370|.225|

Only 6 supplies both complete late fifths for the stiff aluminium control. At 4–6 the contrast persists even at common stiffness. The nose mass, mass fraction and oscillation frequencies still differ. The paper associates the printed nose with larger cavities in some runs and proposes roughness and wettability. No matched contact angles or release histories are supplied. [Matched windows](z4-paired.csv)

## Distance to the two Z3 calculations

Average the two absolute errors over fifths 4 and 5, using .616 kg for the printed proxy. Distances to [Z3](z3-final.md) release are .133, .077, .069, .049 at 3–6 m/s. Distances to attachment are .106, .163, .171, .190. The printed signal is closer to the released curve than the rigid record is at all four speeds. It is closer to release than to attachment only at 4–6. The same ordering holds at .592 kg. This comparison uses rigid .578 kg calculations for both proxies and cannot identify separation on either surface.
