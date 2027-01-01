# F2 plan before runs

**After seeing F1, the lead changed the acceptance criterion.** Replace exact sub-cell impulse by demonstrated convergence of impulse and timing as pitch and step decrease. Premature impulse must vanish. Keep conservation, energy inequality, nonnegative pressure with vent, physical comparisons and no fitting. Drop sharp tracking of separate liquid pieces. Start from 6fecddbf0. I know the F1 failures, the prior comparisons and the V2 measurements.

## First decision

Use F1 face pressure, one water amount and velocity per tetrahedron, implicit donor transport and capacity correction. Save every step. Set density, length and speed to one, with no gravity for these two prescribed tests.

1. Close a .25 gap between a column of length 1 and a plane. Start the column at speed 1 toward a stationary wall. Also check the F1 frame with the wall advancing into still water. Slip sides, zero pressure at the free end. The exact impulse per area jumps from 0 to 1 at .25. Run through .5. Start with h = 1/8, 1/16, 1/32 and 1/64, Δt/h = .25 then .125. Extend if needed. Refine in the direction of travel and check the transverse treatment separately.
2. Drive a spherical cap of radius 1 into still water. Start at clearance .125, finish at penetration .0625. Use at least four pitches from .125 down, refining both radius and depth at the same two Courant numbers. Use a sector with reflection for the rotationally symmetric case. Compare the S2 vent sphere on the same initial path and clocks. Report domain and support differences. This short approach is separate from the free Z4 validation.
3. Record cumulative normal impulse, total before contact (all steps ending by first touch), first resolved load, median impulse time, final impulse and integrated absolute cumulative error. Count the impulse on the following interval as post-contact. For the cap use successive differences at common physical times and timing of a fixed fraction of the final impulse. No exact post-contact cap load is assumed. Report adjacent log error ratios over log pitch ratios and step effects. Check the size and time of the pre-contact signal separately. A pulse narrowing at fixed premature impulse still fails. Check grid phase and extend ambiguous trends.
4. If the original update fails, diagnose it and repeat with a volume-matched plane in mixed cells and wall pressure only on reconstructed contact. Check transfer separately if fractions are diffusing or being redistributed. Retain the failed cases. Require a common limit under time and pitch refinement, no persistent missing impulse, and vanishing early load. Do not equate any finite pitch error with failure. Stop here only on demonstrated failure after remedies.

## If contact converges

Build the fixed background mesh cut by material triangles, including small supports, free surface, gravity, moving window, nonlinear S3 material and vent coupling. Recheck F1's exact pressure, piston, split and reconnect, crease and work tests, plus folded N4 and N6. Keep unit-scale balance tolerance 1e−10 for F1 controls and the S3 coupling and ledger tolerances. Compare the actual accepted loads and work.

Keep the [F1 physical gates](https://github.com/keckj/rodin/blob/skipping-ball-fold/examples/PETSc/FreeSurface/F1/f1-plan.md). Use Z4's inferred 22.225 mm sharp rim, 29.64 mm radius and .537 kg at 2, 4 and 6 m/s. Check every complete fifth, both means, pitch, step, tank and budgets. Then check early E1 oblique braking and lift. Report S4 submerged drag without a pass threshold. Compare A vent on the S3 grid with saved A. Diagnose failures and try alternatives without using exit data.

Only after these tests, cross .0625 and .05 R with 50 and 25 μs for both N4 and N6 V2 vent. Keep S3 timing, 25 positions from 16 to 28 ms after ballistic tangency, fitted intercepts, ratios and .020 stability checks. Save vertices, triangle wetness and sheet at each output. Measure any shift in first fold at matched settings against S3's 1.15 ms advance.

## Supplemental contact checks after the first four pitches

Removing the void share in transport moved the column error from late to early impulse. A geometric transfer now gives promising results for a plane along grid faces. Before using it on a general background mesh repeat the same column at fixed Courant on similar tetrahedra, including a half-layer phase shift and tilted internal faces. Keep the same plane wall, incoming speed, analytic contact and exact impulse. Use the horizontal normal from symmetry. Compare first-face coverage, midpoint coverage and the plane integral over the face prism. Use Courant 1/16 and 1/32 to test the small step limit. Check the cap to finer pitch for accumulation of any transfer or timing error. No physical tolerance changes.

## Moving window check after stationary tank results

The fixed tank and reconstructed column show promising convergence with the plane integrated over each face prism. Now repeat the exact impact in a horizontally moving window. Periodic sides keep the geometry and physics unchanged. Tangential translation must leave the normal impulse, its timing and horizontal momentum unchanged in the limit. Test smaller full Courant numbers and both reconstruction and transfer if this fails. This checks the moving window needed for oblique motion before any launch.

## Z4 controls after the free recoil pilot

Score h≈1/16 at Δτ=1/96, radius and depth 6, against the 27 measured Z4 intervals. Check n=12 and 24 at the same step, 1/192 at n=16, tank 9 at n=16. Check gross losses under joint refinement. Keep the Z4 comparison for fraction water including the loss ledger. Also report the raw mechanical energy defect used for the lossless potential flow model. Neither force nor dissipation may be rescaled.

## Supplemental contact decision after seeing the half-speed result

At the smaller step 1/16, the advancing wall and counter-moving water together give a premature impulse near .12 at h=1/64. A narrowing pulse still fails. Treat results with the any-touch mask as diagnostic until that is resolved. Test the centroid (one-point face quadrature), full support and the planar normal from symmetry. Compare all frames and the shifted grid, and check a further step reduction. Apply a surviving rule to the cap and physical gates in order. Keep the existing late-time runs and do not infer a score from an ineligible rule.

## Full wall support for qualification

Choose the full owner test because the pressure multiplier acts over a whole face. Apply it when the initial filling of that tetrahedron is at least 1−1e−12. This is the existing fractional tolerance. Keep the reconstructed plane in transport. Retain all of the centroid and any-touch comparisons. Compare full support at exactly the Z4 primary and independent settings. If it passes, follow with E1 then S4 then A. Use no measured force to adjust the rule.

## Supplemental A transport test

At speed ratio 3.58 and n=64 the unsplit moving window at Δt/h=1/8 gives median .4307. Two and four transfers per pressure interval restore .2529. At 1/6 the unsplit window misses the entire event. Four transfers restore .2539. Keep the full support rule and angular extension. For A split the water movement into ceil(UΔt/(.225hR)) equal intervals, where h is relative pitch. This is the horizontal travel close to 3.58/16 pitch in the converging window. Recompute the fraction plane on each. Keep the pressure, film, material, output clocks and comparison bands unchanged. Report the single-transfer A series too. Use the existing .10 R 25 μs run where this prescription gives one.

## V2 outputs after passing A against S3

Use the A full support vent rule with the same displacement limit on each transfer. Follow the true triangular boundary through positive-volume folds. S3 discarded folded states because its ray chart could not represent them. Here test each accepted state for multiple ray intersections, including rays through reversed facet centres. Compare corrected radii with the same 1e−11 threshold. Save the actual positions, triangle wetness, film, pressure, water mesh, fractions and interface planes at every output. The V2 interpretation of a fold is geometric. Score a folded state only if the material, mesh, work and fluid checks still hold. Compare N6 minus N4 at each matched setting. The S3 comparison is .0625 R at 25 μs. Keep the S3 ballistic clock, intercepts and .020 checks. No change to the incident velocity, release, material or film law.
