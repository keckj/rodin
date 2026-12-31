# S3 plan before launch

The targets, S1 outcomes and S2 steel returns are known to the lead and to me. No fitting. Z4 passed the individual force intervals on an inferred cap. That evidence permits this test. It gives no measured release time on a smooth ball.

Use skipping-ball-soft at e48296086. Keep S2 dual pressure, donor remap, scheme 35, both impulse stages, slip, ρ = 1000 kg/m³ and gravity 9.81 m/s². Test **off** (no net tension) and **vent** (also needs positive pressure) as co-primary because both passed controlled release. Report **bound** (99 kPa deficit) and **on** (unlimited film tension) as controls even if closer. Never choose by shot agreement. Use the existing chart, first radial pitch 2h, minimum outer radius 4 R unless varied.

## Soft ball

Use the S1 N4 P1 ball, R = 26.2 mm, density 937 kg/m³, shear modulus 12.3 kPa, viscosity 6 Pa s, 2 mm initial clearance, no spin. Keep the 12.5 μs substep cap and S1 tolerances. Use the existing S6 continuation and capacity guards throughout, including the 240 iteration maximum and 1e−6 U mismatch limit. Run to 30 ms from initialization.

|Shot|Speed m/s|Down °|Belden target from S1|
|---|---:|---:|---|
|V2|21.32|31.91|Horizontal .475 [.439,.517], upward .573 [.533,.650]|
|A|16.35|15.6|Horizontal .825 ±.040, upward .700 ±.040|
|B|13.2|24.2|Loaded span 15 ±2 ms|

Cross h/R = .10, .0625 and .05 with 50 and 25 μs for all four laws. Attempt .05 as long as allocation permits. At .0625 and 25 μs separately double the requested radius to 8 R and replace N4 by an independently generated N6 P1 ball, for each shot and law. Hold all other inputs fixed.

Use S1's nonzero wall impulse and first loaded interval start. Departure is the end of the last loaded step before at least 2 ms unloaded, with upward speed at that endpoint and positive bottom clearance somewhere in the gap. Report first departure and final observed load separately. Use the departure velocity for A and elapsed loaded span to departure for B. Also give time to 99% of absolute impulse, maximum depth below the original plane and maximum vertical compression 1−span/(2R). For V2 fit straight lines to 25 equally spaced centre positions 16–28 ms after ballistic tangency, interpolating in time. Normalize by incident horizontal and downward components. A fit during loading is a trajectory comparison only.

Check for multiple ray intersections every step, including accepted endpoints. Count distinct corrected radii over 1e−11 R apart. Probe reversed faces too. Starting at the first fold keep only diagnostics. No fitted or departure score using that part. Keep errors and terminal states. No extrapolation across stops.

## Steel

Use R = 3.5 mm and mass 1.397 g from tangency. Speeds are in m/s, angles in degrees. References are Lyu, Yun and Wei as transcribed for D1/L1.

|Shot|In|Down|Measured out|Up|
|---|---:|---:|---:|---:|
|W1|58.58|1.04|56.81|.94|
|W2|58.41|2.60|50.86|2.68|
|W3|58.66|3.69|47.42|3.26|
|W4|56.69|4.53|38.75|4.32|

Start steel alongside soft shots. Run all four laws at h/R=.04 and Δτ=.010 with τ=tU/R. For W2 and W4 off and vent add 1/30 at .010, .04 at .005 and 1/30 at .005. Add 8 R at .04 and .010. Interpolate velocity at the first rising bottom return to still water. Compare with velocity at the end of the last loaded step (S2 support sum above 1e−10 in ρR³U). Continue until above the plane with 2 τ free of load, or 12 τ beyond return, with overall limit 80 τ. Mark unconfirmed endpoints censored. Compare like events only. Quote energy through the complete crossing step as in S2 and at the record end.

## Decisions and checks

Use the finest attempted adjacent pair of pitches crossed with both steps. For each law and observable require all four records and the same event, with range ≤.020 per soft ratio or 1 ms for B. For steel use the L1 speed tolerance max(.5 m/s, 10% of measured speed loss) and .30° for angle. Limit the numerical range to half each tolerance. Require the separate radius and ball checks where applicable within the same numerical limits of their matched run. Give signed joint, step and pitch changes. A settled set inside the measurement band passes, wholly outside on one side misses, otherwise undecided. Give no shot verdict on missing, inconsistent or unsettled comparisons. W1 and W3 give single-setting differences only. Keep the two primary results separate if they differ.

Retain the solver's invalid state and chart stops (centre ≤−.25 R). Keep every attempt. Permit handling repairs only after exact replay of all accepted steps. Check finite histories, water and work residuals below 1e−7 scaled, body and coupled residuals at most 1e−6, film residual at most 1e−10 and pressure, film and mixing losses each ≥−1e−9 per step. Withhold scores on failure. Give projection and mixing separately in J and fractions of initial kinetic energy, plus fractions of wall work for steel. Check impulse against recoil, and work against energy with gravity, material and exports included. Record placement and throughput by allowed NUMA domain. Checksum the archive after comparing scratch copies.
