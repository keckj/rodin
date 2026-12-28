# Rebound comparison plan

Use [the 18 paired candidates](rebounds/ratios.csv) in file order. No marker is identified with a film or counted twice in the primary statistics. Water density is 1,000 kg/m³. W is water density times squared incident normal speed divided by shear modulus. Use U = √(W G_kPa) / sin β. Use the published radius group and colour centre. Each row has the same conservative chart allowances, ±5% on W and ±0.04 on each **unsquared** ratio. These are centre-reading limits from the digitization of [Belden et al., Fig. 7](https://www.nature.com/articles/ncomms10551/figures/7), separate from the population incident uncertainties of ±1.09 m/s and ±1.75° and possible symbol misclassification.

|ID|W|R mm|β degrees|en|et|Fine|
|---|---:|---:|---:|---:|---:|---|
|01|.4925|26.2|11.5|.7573|.9115|yes|
|02|.5395|26.2|11.5|.6581|.8863||
|03|1.6757|20.1|24|.5198|.5437|yes|
|04|2.3792|48.8|24|.5561|.5915||
|05|2.7611|48.8|11.5|.4832|.7531|yes|
|06|3.9204|20.1|29.5|.5468|.5592||
|07|4.7734|26.2|24|.6327|.7159|yes|
|08|5.2799|20.1|24|.5623|.6845||
|09|9.9044|20.1|24|.4223|.7119||
|10|12.3527|20.1|34.5|.4199|.4368|yes|
|11|15.2589|20.1|40.5|.2981|.3548||
|12|15.1131|20.1|29.5|.4368|.5623|yes|
|13|18.7586|20.1|29.5|.5111|.6471||
|14|22.7312|20.1|34.5|.4199|.3509||
|15|26.2535|20.1|34.5|.4343|.3528|yes|
|16|30.0318|20.1|40.5|.3469|.3608||
|17|36.2173|20.1|40.5|.2328|.2998||
|18|45.1699|20.1|40.5|.2740|.2679|yes|

### Unknown inputs

Choose 12.3 kPa and 937 kg/m³ for every primary row, as for V2. The individual rubber is hidden. Report the implied speed for each of 12.3, 28.5 and 97.2 kPa on every row. Rerun 03 and 10 at both alternatives at fixed W, angle and density. Call the change small only if both ratios stay within 0.04 of the nominal values. On every row run separate lower and upper angle scenarios at β ± 3° holding W fixed, then separate density scenarios at 920 and 1080 kg/m³, the overall Fig. 7 limits. Give all outcomes, including failures. These are one-factor sensitivity ranges. They cannot bound simultaneous changes. Reported radius-group intervals are ±0.8, ±0.8 and ±0.9 mm in ascending order. Use the centres.

Keep the same ball, constitutive law, contact, water and numerical controls as the [V2 input study](SolidShots.md), with radius, density and elastic units set consistently in both phases. Standard P1, N=4, .20 R water, 100 µs maximum, 12.5 µs material cap with logged subdivision on rejection, zero spin, 2 mm start, slip, 6 Pa s, 64G volume penalty, donor, seed zero, rounding one, height correction and suction off. Repeat the indicated cases with N=8, .15 R and 50 µs. A paired refinement tests their combined effect. Keep the primary results visible. For a failed integration or unresolved departure, try halving the water step successively at fixed pitch or extending the duration respectively. Report those separately. Do not select by exit agreement.

### Decision

Use the first resolved free departure after wetting. Require a positive vertical velocity and at least 2 ms unloaded with the lowest point clearing the still plane. Track later touches separately. Use the velocity at the end of the last loaded interval before that departure. Divide upward and horizontal velocities by the magnitudes of their incident components. Keep the short free-flight fit and its window as a check. Allow at least 30 ms at the reference size and rubber, scale the duration with R√(ρs/G) to allow larger balls time to leave, and keep a 15 ms floor. Never assign a zero ratio to a failure or a continuing entry.

A row passes only if it rebounds and both absolute errors are ≤0.04. A whole-set pass needs all 18. Compute signed error as Rodin minus measured, mean, sample SD, mean absolute error, sign count and slopes against log W and angle. Label a directional bias beyond reading error only for a mean beyond ±0.04 with at least two thirds of resolved cases of that sign. Test sensitivity to missing cases and to input brackets. Compare log-log slopes of **squared** ratios with −1/2 normal and −1/3 tangential using identical rows. No fitted correction.

Additional cases use R = 26.2 mm, G = 12.3 kPa and 937 kg/m³. V2 uses 21.32 m/s, 31.9°, the 16–28 ms film fit, and shared-camera ranges en .533–.650 and et .439–.517. A uses 16.35 m/s, 15.6°, en .700 and et .825, each ±.04. B uses 13.2 m/s, 24.2°, skip and 15 ± 2 ms, with 24 ms wave time. B has no measured exit components. Compare V2 with all Fig. 7 markers within a factor two in W and 6° of incidence. Report ranges and ranks and check a wider window. Call it clearly outside only for a separated interval beyond reading allowances. Do not treat these as matched specimens.

### Timing

Run the [74 Fig. 5 launch scenarios](rebounds/times.csv) at their recorded nominal group, colour and inferred U with the same cheap settings. The chart allows ±4% in q = G_kPa/U², ±2% on derived speed and ±2% in contact to wave ratio. Report contact from first through last load, total loaded time and 99% of cumulative absolute contact impulse. Use the full span as primary. Fig. 5 gives ratios. Compare dimensional times using the entire corresponding [observed wave-time range](rebounds/waves.csv), with ±5% reading allowance on its endpoints. This is a conditional consistency check for the modes covered by the wave chart, never an individual measured wave time for mode 2. B supplies the independent absolute-time test. Compare Fig. 7 scenarios with Fig. 5 only where size, rubber, angle bin and q are consistent. No nearest-point substitution across groups.

## Launch records

The [input table](rebounds/settings.csv) lists every planned launch. The reference number is the one-based row of the chart file, or the name of the separate test. Letters n, a, b, l, h, m, s and f mark the nominal run, lower and higher angle, lower and higher density, 28.5 kPa, 97.2 kPa and finer run respectively. The letter t marks the timing series. R is in mm, G in kPa, density in kg/m³, angle in degrees, U in m/s, pitch in units of R, step in µs and end in ms.

The chart files record readings from [Belden et al., Figs. 5 and 7, Nature Communications 7, 10551 (2016)](https://www.nature.com/articles/ncomms10551) and [supplementary Fig. 2 and p. 18](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s1.pdf). The timing series uses the density groups of Fig. 4. Inferred settings and marker pairings carry the limits above.
