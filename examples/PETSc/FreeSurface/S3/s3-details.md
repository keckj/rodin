# What changed under refinement

## Soft ball

All [96 histories](s3-shots.csv) reached 30 ms. Only vent has a confirmed departure for A or B. Every V2 has a fold before the fit. There was no selection by shot agreement. The [plan](s3-plan.md) names off and vent as primary from the S2 release control. Z4 tested total force on an inferred sharp cap. It supplied no release measurement for a smooth ball.

### Vent

The Belden estimates are from the S1 transcription. A uses velocity ratios at departure. B uses the span from the start of the first loaded step through departure. N4 and minimum outer radius 4 R apply except where marked. Changes use the two finest successive pitches.

|Setting|Step μs|A horizontal|A upward|B ms|
|---|---:|---:|---:|---:|
|Target| |.825 ±.040|.700 ±.040|15 ±2|
|.10|50|.8743|.6602|18.700|
|.10|25|.8803|.6487|18.300|
|.0625|50|.8669|.6747|20.150|
|.0625|25|.8789|.6557|19.075|
|.05|50|.8635|.6789|20.200|
|.05|25|.8751|.6648|19.400|
|.0625, 8 R|25|.8870|.6235|19.375|
|.0625, N6|25|.8822|.6473|18.775|
|Range of four| |.0154|.0232|1.125|
|Allowed| |.0200|.0200|1.000|

* A horizontal satisfies all numerical limits. Of the four scored settings only .05 R at 50 μs is in band. The others exceed .865. The comparison straddles the boundary. A upward exceeds the range limit. Enlarging the domain alone changes it by −.0323. The independent ball changes it by −.0084.
* B is long at every setting. At .0625 R the shorter step gives −1.075 ms, larger in magnitude than either pitch change to .05 R (+.050 and +.325 ms). The 8 R and N6 changes are +.300 and −.300 ms. The timing comparison fails the numerical test. Time to 99% of absolute impulse at .05 R and 25 μs is 15.175 ms. Substituting it for 19.400 ms would change the observable.
* With unchanged density, N6 has mass 69.413 g versus 67.998 g on N4. The comparison includes that change in the represented ball volume. At .0625 R and 25 μs the N6 maximum vertical compression for A vent is 44.45% versus 40.86% on N4.

### Geometry and load at .05 R and 25 μs

Times are in ms from initialization. The plane event uses the lowest node. Velocity components in m/s refer to confirmed departure only. An asterisk marks load at cutoff. Depth and compression are maxima. The last two columns give cumulative losses at 30 ms in percent of initial ball kinetic energy.

|Shot and law|Plane|Last load|Contact|Horizontal, up|Depth mm|Compression %|Projection %|Mixing %|
|---|---:|---:|---:|---|---:|---:|---:|---:|
|A off|16.177|30*|—|—|11.37|41.0|3.46|11.56|
|A vent|16.050|16.825|16.475|13.781, 2.923|11.34|41.3|3.57|10.54|
|A bound|17.551|30*|—|—|11.76|37.8|4.28|16.35|
|A on|17.690|30*|—|—|11.56|37.4|4.28|16.46|
|B off|16.456|30*|—|—|18.35|21.6|5.66|22.83|
|B vent|16.416|19.675|19.400|8.233, 3.562|18.34|21.7|5.54|22.73|
|B bound|17.391|30*|—|—|18.63|21.5|6.49|24.95|
|B on|17.391|30*|—|—|18.63|21.5|6.49|24.95|

Off has **small but nonzero** late impulses. The A and B bottoms are 40.86 and 49.39 mm above still water at 30 ms. The sums of support magnitudes divided by step duration are .229 and .034 mN. Terminal lifts are +.176 and +.026 mN, entirely from the film at recorded precision. The observed loaded spans reach 29.65 and 29.725 ms. All 48 A and B histories with off, bound or on end loaded. None meets S1's 2 ms gap. The calculation does not establish a physical contact duration for these cases.

For A vent the .0625 to .05 change at 25 μs reduces mixing from 10.83 to 10.54%. Halving the step alone at .05 increases it from 10.01 to 10.54%. For B vent these comparisons give 24.38 to 22.73% and 21.28 to 22.73%. On joint refinement from .0625 and 50 μs the A vent mixing fraction rises from 10.36% while B falls from 23.31%. The [ledger](s3-energy.csv) uses the accepted pressure and film loss. At .05 and 25 μs A vent loses .325 J in projection and .958 J in mixing from 9.089 J initially. For B vent these are .328 and 1.346 J from 5.924 J.

### V2

The accepted geometry shows distinct radii on every one of the 32 histories. The first fold occurs at 3.450–5.700 ms, well before the 16–28 ms window after tangency. In all 32 cases the extra endpoint probes detect it .050–.450 ms before the existing water samples. The maximum separation reaches .4523 R in the diagnostic continuation with on at .05 R and 50 μs. Neither an upward turn nor a completed optical fit after the fold can score V2.

|Law at .05 and 25 μs|First endpoint fold ms|First water sample ms|Depth mm|Compression %|Last load ms|Projection %|Mixing %|
|---|---:|---:|---:|---:|---:|---:|---:|
|off|5.300|5.525|27.98|25.8|20.550|8.35|21.91|
|vent|5.300|5.475|27.93|26.0|15.650|8.36|21.70|
|bound|5.225|5.425|29.50|26.2|30*|9.15|23.60|
|on|5.150|5.350|29.09|27.0|30*|9.28|23.68|

All quantities after first fold in this table are diagnostics through 30 ms. The [energy table](s3-energy.csv) also gives the last step before each fold. A single outer radius omits liquid intervals beneath an overhang. Computing these shots requires resolving the moving material triangles, keeping separate pressure and velocity on disconnected liquid pieces, conservative fluxes as pieces split and reconnect, and verification of small cut cells and work transfer. S2's crease test addressed only the interval geometry. No such solver was developed here.

The solid minimum J exceeded .6537 and the smallest dual capacity ratio was .00009884. Only V2 needed local cut changes, 738 including trial activations. At most 20 coupling iterations were used. No extended solve or material bisection occurred. The largest absolute scaled combined energy residual across the soft histories was below 1.14e−10. The histories show no S1-like energy gain.

## Steel at .04 R and .010

Measured speed and angle are from the L1 transcription. Computed speed in m/s and angle in degrees refer to the first rising bottom return. Times in ms start at tangency. Last speed is at the final observed load. An asterisk means the load persisted to cutoff. Only vent confirmed release. See the [steel records](s3-steel.csv) for components, depth and terminal loads.

|Shot|Measured speed, angle|Law|Plane speed|Plane angle|Plane ms|Last speed|Last ms|
|---|---|---|---:|---:|---:|---:|---:|
|W1|56.81, .94|off|57.383|1.012|1.575|57.373|2.293*|
| | |vent|57.384|1.014|1.577|57.384|1.600|
| | |bound|57.276|1.026|1.661|57.259|2.379*|
| | |on|56.357|.957|2.070|56.339|2.788*|
|W2|50.86, 2.68|off|53.467|2.410|1.798|53.455|2.518*|
| | |vent|53.466|2.406|1.799|53.466|1.843|
| | |bound|53.253|2.406|1.858|53.230|2.577*|
| | |on|51.243|2.356|2.302|51.218|3.022*|
|W3|47.42, 3.26|off|49.316|3.377|2.168|49.305|2.884*|
| | |vent|49.313|3.373|2.169|49.313|2.207|
| | |bound|48.925|3.352|2.261|48.905|2.977*|
| | |on|44.527|3.344|3.008|44.504|3.725*|
|W4|38.75, 4.32|off|42.861|4.141|2.794|42.852|3.536*|
| | |vent|42.856|4.136|2.795|42.856|2.838|
| | |bound|41.907|4.082|3.014|41.890|3.756*|
| | |on|34.571|4.140|4.608|34.562|4.939*|

W1 and W3 primary speeds are high by .573–.574 and 1.893–1.896 m/s against .500 and 1.124 allowed. Both angles are within .30°. These are single-setting comparisons. Reported W1 and W2 durations are 1.5 and 2.5 ms. The W2 off last observation is the imposed cutoff. It cannot confirm that duration.

The unlimited film changes W2 to within the speed allowance but misses the angle by .324°. It puts W4 below the speed band. W4 on reached depth 1.102 R, crossed the plane and was still loaded at the overall τ = 80 limit. The tensile controls failed the S2 release test. Their shot comparisons do not change their role.

### Comparison made after scoring

On the nominal grid the measured speeds of W1, W3 and W4 lie 44%, 60% and 50% of the way from on to either off or vent, rounded to the nearest percent. W2 is .383 m/s below on, the slowest of the three. All four measured angles are outside the three computed angles. Relative to the nearest endpoint, the differences in W1–W4 order are −.017°, +.270°, −.084° and +.179°.

This compares values at the plane. Off and vent passed S2's controlled release test. On failed it and has only one steel grid. The percentages locate the measurements within the computed speed ranges. They supply no film coefficient.

## Steel refinement

Both primary laws give the same direction of change. Finer pitch brings the speed closer to measurement. Halving the time step moves it slightly farther away at either pitch. Increasing the radius alone brings it closer. These changes are small compared with the discrepancy.

The table gives plane speeds and changes in m/s. Start at .04 R and .010. Pitch alone uses R/30. Step alone uses .005. Joint uses both. Wide raises the minimum radius from 4 R to 8 R at the start setting. Range covers the four crossed settings. [All signed changes](s3-changes.csv) include the second pitch and step comparisons.

|Shot and law|Start|Δ pitch|Δ step|Δ joint|Δ wide|Range|Joint speed|Joint angle|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|W2 off|53.4666|−.0227|+.0009|−.0197|−.0479|.0236|53.4469|2.4044°|
|W2 vent|53.4663|−.0228|+.0010|−.0193|−.0416|.0238|53.4470|2.4011°|
|W4 off|42.8605|−.1783|+.0100|−.1675|−.1750|.1882|42.6931|4.1387°|
|W4 vent|42.8560|−.1758|+.0113|−.1640|−.1722|.1872|42.6920|4.1354°|

The speed ranges and radius changes satisfy .3775 m/s for W2 and .897 for W4. All off and vent plane speeds exceed the measurements by more than .755 and 1.794 m/s respectively. The largest plane angle range is .0053° or less and the largest radius change is .0557° or less against .15° allowed. All primary plane angles are within .30° of the measurements. Settling here refers only to these tests.

### Plane and last load on the joint refinement

|Shot and law|Plane ms|Last load ms|Plane m/s|At last load m/s|Release confirmed|
|---|---:|---:|---:|---:|---|
|W2 off|1.8073|2.5266|53.4469|53.4381|No, cutoff|
|W2 vent|1.8079|1.8492|53.4470|53.4467|Yes|
|W4 off|2.8374|3.5784|42.6931|42.6864|No, cutoff|
|W4 vent|2.8380|2.8761|42.6920|42.6917|Yes|

All 12 steel runs with vent confirmed release. None of the other 20 did. For vent, scoring at last load also gives high speeds and passing angles on W2 and W4. The largest change between events is −.0102 m/s on wide W4 vent. The larger differences seen with off on the wide domain, −.0797 and −.0663 m/s, end under load.

### Work on the water

The S2 figures of about 52% and 38% are **projection plus mixing** as fractions of wall work. The entries below separate the losses through the whole crossing step. Both laws round to the same tenths of a percent except as shown. The [ledger](s3-energy.csv) also gives the full history and the last observed load in J.

|Shot|Projection, start → joint|Mixing, start → joint|Combined, start → joint|
|---|---:|---:|---:|
|W2|4.4% → 3.1%|47.2% → 44.2%|51.6% → 47.3%|
|W4|2.6% → 1.7%|35.2% → 33.0–33.1%|37.8% → 34.8%|

Halving the step alone raises mixing to 48.5% for W2 and 36.0% for W4. Pitch alone lowers it to 42.8% and 32.2%. At 8 R it reaches 52.0% and 39.9%. No share of the speed error can be assigned to these losses from the comparisons.

## Verification

The [audit](s3-audit.txt) covers all 128 attempts. All completed their specified windows and passed the ledger tests. W2 and W4 off and vent reproduced all S2 rows byte for byte through the crossing. Velocity reconstructed from impulse differed by at most 2.88e−11 m/s. The largest scaled combined energy residual was below 7.70e−9. No pressure, film or mixing step gained more than 1e−9 in scaled units.

All 157,007 sampled CPUs matched their assignments. Repeated samples counted 4,755,491,288 local and 151,039 remote anonymous page observations. Median usage was .99977 CPU per worker. Domain medians across the mixed workloads ranged from .848 to 1.488 steps/s. The final two steel runs finished with return code zero after the workstation reboot. Their individual records and node-local copies match. The aggregate batch log lacks the last vent completion line. The audit uses the case records.
