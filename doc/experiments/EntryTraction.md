# Does a tangential load account for the missing braking?

## Optional split step

Run PETSc_Entry in skip mode with suction off. Append `cf 0.0045` for quadratic drag or `ratio 0.12` to make the applied load proportional to normal pressure. The coefficient is nonnegative. Omitting both arguments or passing zero leaves slip free. This is a diagnostic on a coupled material and water trajectory. It cannot be used for a prescribed trajectory.

For an accepted compressive cut with normal impulse λ, use the moved triangle pinned across any local remesh. Count its area once, sharing it between positive cuts in proportion to λ. Take post-transfer velocities on their free components. Apply a simultaneous tangential impulse at the end of the step, leaving its positions and normal impulse fixed. The next step advances the changed velocities on both domains. The splitting error includes an interval of delay in the pressure response. There is no resolved viscous boundary layer.

The trace at each witness is water velocity minus material velocity, projected off the accepted normal. To use one moment arm about y, extend the material triangle's fitted y rotation from the material witness to the water witness. For vertex arms r relative to the triangle centroid and vertices with velocity v the angular rate is Σ(eᵧ × r)·v / Σ|eᵧ × r|². Use its transpose to distribute a zero-resultant couple to the material vertices. Thus a tangential impulse on the ball has the water witness's moment about y. Symmetry supplies any reaction in the suppressed y component.

## Passivity

Let D be the relative trace, M the diagonal masses and s = Dv the slip. Request J parallel to s, of magnitude ρ Cᶠ A Δt |s|²/2 or μλ. Apply −DᵀJ, so the resulting slip is s′ = s − D M⁻¹DᵀJ. Here inverse mass is zero on fixed components. At every nonzero s bound the reduction along its initial unit direction by summing only the positive contributions at every vertex from every neighbouring requested impulse. Where this sum exceeds |s|, multiply each contributing impulse by at most |s| divided by the sum. Take the smallest bound from all affected witnesses. This conservative cap may limit the law before sticking, but guarantees s·s′ ≥ 0 even for overlapping stencils. Zero initial slip requests zero impulse.

The kinetic increment is −Σ J·(s+s′)/2 ≤ 0. Check the actual velocity increment against that expression, force balance, y torque balance and minimum signed slip. Report requested and applied magnitudes to expose limiting. In traction.csv, ix and iz are the half-body tangential impulse, turn is its moment about the origin around +y and work and change are the predicted and actual energy increments. The normal ledger cuts.csv remains separate. History includes both impulses. All dimensional outputs use SI. Reported backspin is positive around −y and includes deformation.

## Coefficients

For the requested smooth screen use .0045. The rough values .00645 and .00897 use the 8 ft and 2 ft immersed calico planks in [Froude's tests](https://en.wikisource.org/wiki/Page%3AEB1911_-_Volume_24.djvu/1002). Convert the mean resistance per area at 10 ft/s in fresh water to a dimensionless coefficient using dynamic pressure. Those towing measurements provide only a scale for a wet fabric. The textile, length, velocity and transient wetting need not transfer to the ball. The separate .06, .12 and .18 pressure ratios test sensitivity and have no inferred material meaning.

## Repeat checks

Use a fresh directory per run. With a half mesh as first argument the V2 controls use `skip .20 100 30000 21.32 0 2 6 12.5 -1 1 0 0 31.9 off`. For A replace 21.32 and 31.9 by 16.35 and 15.6, and for B by 13.2 and 24.2. Compare the disabled histories column by column excluding the wall clock, and compare cuts.csv byte for byte with the unilateral solution. The three 301-row comparisons passed. A shorter 2000 µs V2 run checks zero, .01 and .5 for both laws. Zero must leave the traction ledger absent. For positive coefficients check every allowed slip, work and torque residual, and reconstruct cumulative impulse by adding traction.csv to the sum of cuts.csv at each step. Multiply half-body loads and work by two when reporting the full shot.

## Result on the three fixed shots

At N4, water spacing .20 R and 100 µs, a mass-centre fit at 25 half-ms stations from +16 to +28 ms gave the following V2 exits. Angles are upward. The graph-based A comparison uses first dry velocity. B has no measured exit components, so use the time of last load and the time to 99% of scalar normal impulse, in ms from nominal tangency.

| Law | V2 vx, vz (m/s) | V2 speed (m/s), angle | A horizontal, vertical retention | B last, 99% |
|---|---:|---:|---:|---:|
| Off | 10.350, 5.883 | 11.905, 29.61° | .883, .677 | 17.93, 15.33 |
| Quadratic .00897 | 10.171, 5.846 | 11.731, 29.89° | .877, .676 | 18.03, 15.43 |
| Ratio .06 | 9.096, 5.532 | 10.647, 31.31° | .853, .676 | 19.13, 15.63 |
| Ratio .12 | 8.505, 5.317 | 10.030, 32.01° | .832, .681 | 19.63, 15.83 |
| Ratio .18 | 8.261, 5.233 | 9.779, 32.35° | .806, .686 | 19.43, 15.93 |

The V2 film outline gives 8.597 and 6.453 m/s. The pressure law can match the speed but takes away vertical impulse. The .12 case delivers 74% of its requested scalar traction on V2 and nearly all of it on A. The measured B contact lasts about 15 ms. The unfitted screen provides no coefficient that improves all three comparisons. Keep the term disabled by default.
