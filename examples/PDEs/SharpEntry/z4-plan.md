# A fixed edge on the larger rigid nose

I have seen the lead's cap fifths and the printed versus metal comparison in the brief, and the Z2 and Z3 results. No cap run has started. No load or measured release time enters the integration.

## Geometry and event

[Antolik et al. v3](https://arxiv.org/pdf/2304.08672v3), Fig. 3b and §3.2 identify the incomplete rigid nose, radius 29.64 mm, mass .537 kg. The authors stop the plot when the rim would reach still water. Appendix A gives 44.45 mm for the flexible body and describes rigid noses screwed directly into the body. Fig. 3a is a model schematic. Assume a direct sharp join at radius 22.225 mm. This gives θₑ = asin(22.225/29.64) = 48.576° from the pole and height 1−cos θₑ = .338371 R. Check the figure cutoff. Neither rounding nor actual detachment is measured here.

Solve Z2 free vertical entry with ρ = 1000 kg/m³, g = 9.81 m/s² and initial U = 2, 4 and 6 m/s. Use initial U throughout τ = Ut/R and L = 2F/(ρπR²U²) for upward water force F. The attached calculation ends when the retained sheet first reaches the rim. Use the Z2 moving cut as the contact proxy. Report its time bracket and test the trim dependence. Run the Z2 pressure test on every pre-edge state including the start. Report the first trigger, if any, separately. Pin at θₑ regardless. No adjustable dry arc or retreat, and no contact on the straight dry side.

Launch the inner face continuously from the wall trace at the rim. A short numerical seed may be needed to resolve the first advancing strip. Shrink it with resolution and test its length. At the pinned endpoint transport potential with the body velocity using zero pressure. Seek finite tangential outflow at the mixed boundary junction. Use one-sided trace derivatives away from the corner and test the endpoint treatment. Integrate all pressure panels with interior quadrature, retain signed pressure, track the end contribution and pressure extremes under refinement. Reject folded meshes and incursions beyond .0001 R. Record any numerical repair before scoring.

## Tests

Use the [Z2 equations](z2-methods.md) and Z3 settings. Primary pitch .025 R, controls .040, .032 and .020. Halve the .002 step cap alone and with the .58 displacement multiplier. Vary tank radius and depth 6→9 R, start .005→.0025, retained length .85→1.15 gaps, late trims .20/.30→.25/.33 and transition depth .25→.20, .30 and .35. Include the disk impulse in fifth 1. Check residual below 1e−7, cumulative volume, momentum and energy defects below .01, .02 and .02 in Z2 units including outflow. Check interval and body budgets. Flag pressures below −99 kPa. Continue to loss of validity or bottom. Keep every failure.

Independently integrate the published mean accelerations at [2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) with linear interpolation on the original clock. Use every complete fifth. Report the primary comparison through 1 as in Z2 and separately all available later fifths and the full overlap mean. Require |error| ≤ max(.08,.20 measured) per fifth and ≤15% on the mean. Require last pitch, time and tank changes ≤ max(.05,.10 measured) per fifth. Sum absolute control changes by family and flag close decisions or missing coverage. Horizontal load vanishes by symmetry. The Z2 hemisphere peak and late-half values do not apply to this shape.

Only if 4 and 6 pass the first-radius and measured extension tests, run unchanged energy-corrected S2 water on a separate allocation. No ball launch. Audit the smaller noses independently for assembly mass, oscillations, trial scatter, finite support and timing. Separate trailing-body acceleration from net water force.
