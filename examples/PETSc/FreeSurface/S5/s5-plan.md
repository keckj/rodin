# S5 plan before computation

Start at 84cbbc5e0 on skipping-ball-soft. S3 is known. At .05 R, 25 μs it gave .8751 and .6648 for A and 19.400 ms for B. Plane return was at 16.416 ms from initialization and 99% impulse at 15.175 ms from first load. The S4 and Z5 submerged drag trend is known too. Freeze S3 targets and tolerances. No fit or choice by agreement.

## Inputs and events

Use S3 soft vent only, Rodin P1, S2 dual pressure, both stages, donor transport, scheme 35, slip. Water density 1000 kg/m³, gravity 9.81 m/s². Keep 26.2 mm, 937 kg/m³, 12.3 kPa, 6 Pa s, bulk penalty 64 G, zero spin and 2 mm clearance. A starts at 16.35 m/s down 15.6°, B at 13.2 m/s down 24.2°. Keep 30 ms, 12.5 μs material cap, S1 continuation, capacity guard, 240 iteration ceiling, 1e−6 U mismatch, S3 fold probes and all stops.

Use nonzero absolute support impulse. At the last loaded endpoint before at least 2 ms unloaded require upward velocity and bottom clearance somewhere in the gap. A uses that velocity divided by incident horizontal and downward speed respectively. B keeps the S3 span from first loaded step start through this endpoint. Also give time from that start to 99% of absolute impulse and to rising return of the lowest node to still water. Give the return clock from launch separately and a plane-to-plane duration by interpolating both crossings. Check for late load and residual water. Diffuse coverage alone cannot establish visible last touch.

Only primary source evidence can change B's definition. Disclose any switch since S3 in the first table. If ambiguous, give conditional results for each definition, mark unobservable events and withhold a pass.

## Comparisons

Use h/R = .0625, .05, .04 and 1/30, initial radial spacing 2h, angular chart at least 2.4, grading 1.16 past 1.6 and radially. Record actual extents. At .05, 25 μs, minimum radius 4 R, N4, change pitch, step (12.5 μs), minimum radius (8, 10, 12 R) and ball (N6, N8) separately. Include a second step halving, a wider angular chart and separate radial resolution as diagnostics. Check S3 repeats. Use independent solid meshes at unchanged density.

Combine 12 R, N6, .04 and 1/30 crossed with 25 and 12.5 μs. At the finest joint point change radius to 10 and 8 R, mesh to N4 and N8, and include .05 at the finer step and 6.25 μs at .04 as checks. Run slow cases concurrently. If timing prevents 1/30, use .05 and .04 with the same checks, documented before scoring. Preserve stops. No substitution for a failed comparison.

## Decision rule

|Observable|Target|Numerical limit|
|---|---:|---:|
|A horizontal|.825 ± .040|.020|
|A upward|.700 ± .040|.020|
|B duration|15 ± 2 ms|1 ms|

Use the joint fine result (12 R, N6, 12.5 μs) without extrapolation. Estimate numerical error by summing absolute changes in pitch, step, radius and mesh. Use the larger of the two last-pair pitch changes and of the two step changes on the crossed set. Use 10 to 12 R and the larger of N4 to N6 and N6 to N8 at joint fine settings. Include a floor of one fine step on timing. Report earlier increments, angular and other diagnostics separately. This estimates sensitivity on tested grids. It is no bound on the continuum error.

Keep S3's four-point span and separate domain and mesh limits at these refined settings. Require the error estimate within the same numerical limit. Require complete, eligible records and a common event. With those checks, pass if the estimate with its error and the checked values are all inside the inclusive measured band. Fail if all lie outside on the same side. Otherwise undecided. Use unrounded numbers.

## Checks and interpretation

Retain S3 finite, positive capacity, positive J and fold checks. Require scaled water and work residuals below 1e−7, body and coupled residuals at most 1e−6, film residual at most 1e−10 and each step loss at least −1e−9. Verify sector sums against recoil. Report pressure, film and mixing separately. Compare the first 45° by wall normal from forward horizontal, the remaining sectors and the total impulse through departure at matched inputs. Inspect changes of local loads as well as impulse. No measured pressure map is assumed.

Test successive signed slopes against step, radius, solid and radial changes. A trend on a rigid sphere alone cannot identify a dominant first-order term. If isolated, derive a correction and prove its energy property before implementation. Require S2 controls and Z4 cap qualification before any corrected shot.

Use job 2137241 on kraken-c10. Detect physical cores per allowed domain and bind CPU and memory before initialization. Check placement and rate. Work under node-local /tmp, archive in /hoyt/keckj/splash-soft/s5. Leave the shared job running.
