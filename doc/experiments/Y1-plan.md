# Y1 protocol before computation

Can the four changes recover the whole rigid entry force history with a stable spatial and temporal limit? A single late value cannot answer this. R1's separate changes suggest about .28 in the last fifth under additivity. This is an estimate. I expect interaction because the moving mesh sets the relative flux and contact changes the flow. I will report the signed difference from that estimate, without using it to choose any input.

## Prescribed comparison and omissions

Start from skipping-ball-combine 12bc551c3. Use PETSc_Lyu, Rodin fitted tetrahedral P1 water, vertical translation from tangency at 6 m/s, no spin, shear or tension, R1 reference scaling, horizontal pitch .10 R, layer 1 R, 200 equal steps to one radius. Keep R1 stabilization, centroid transfer quadrature, crest and geometry repairs. First run centralMaterial, nominal vertical pitch .05 R and side distance 4.5 R. Then remove exactly one at a time.

|Change retained in combination|Independent reason|Omission with other settings held|
|---|---|---|
|Central momentum transfer|The skew mass flux with the square-root mass midpoint transports kinetic energy without the symmetric donor loss. Check the actual balance and stability.|material (R1 original donor, including its time discretization)|
|Half vertical pitch|The displaced near-surface layer may be thin in depth. Resolve depth separately at fixed surface sampling. The ratio itself is a sensitivity.|.10 R vertical|
|Wider tank|Impermeable side walls constrain radial outflow. Increasing their distance tests confinement. No particular finite width is an open boundary.|3 R side|
|Material surface velocity before repair|The material boundary advects with the fluid. Its tangential parametrization is not unique. Treat this choice as a sensitivity to relative mesh transport.|central (R1 redistribution)|

Keep floor depth 4.5 R in the five runs. Measure changes as full minus omission. Compare with the corresponding R1 changes at the central or original donor baseline. These five tests alone cannot identify all interaction orders.

## Refinement and recoil

At 4.5 R cross horizontal pitches .10 and .075 R with **fixed** nominal vertical pitches .05, .025, .0125 R and 200, 400 steps. Reuse the initial run. Report all fifths and signed single-axis changes. Check a third box at 6 R side at the initial setting and finest setting, keeping floor at 4.5 R to isolate width. Report actual mesh sizes. Prefer the same 3D half-domain throughout. Use a further symmetry reduction only after a matched 3D comparison in all bins, meeting the refinement limits. Record failed prefixes, mesh or solver stops and any missing pairs. Never extrapolate missing intervals.

Use the same solver with free translation for both 4 and 6 m/s, initial speed U, physical radius R = .02223 m, mass .578 kg and gravity 9.81 m/s². Use the existing half-body mobility with mass scaled by the cube of the radius ratio. At model radius r = .0035 m multiply gravity by R/r for body and liquid, divide viscosity and tension by R/r and scale time by r/R at unchanged speed. Compare at the initial setting, the finest setting and its three separate resolution neighbours. Record actual depth and check the impulse with body momentum including weight. The model sphere approximates the measured hemispherical nose up to the equator.

## Frozen comparisons

Use the [Antolik et al. records and corrected Shiffman–Spencer derivative](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) as tabulated by R1. Integrate linearly in Ut/R, without shifting contact or adding a gravity offset to the measured specific force. Divide measured Mg times the signal in g, and computed impulse per interval time, by ρπR²U²/2 with ρ = 1000 kg/m³ in consistent units. Positive L is up and B is backward. Free motion uses initial U throughout. The measured scatter and incident speed uncertainty do not define the engineering bands.

|Comparator|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|
|Sphere theory|.9339538|.8748300|.5530061|.2871210|.1175898|.5533001|
|Rigid 6 m/s|.8467968|.8013230|.4779515|.3156154|.2696384|.5422650|
|Rigid 4 m/s|.8694490|.8059064|.4708945|.2717857|.1954473|.5226966|

Retain R1's separate prescribed comparisons to theory and 6 m/s measurements. Score free runs against measurements at their speed. Require absolute error ≤ max(.08, .20 times reference) in each fifth, ≤15% in radius mean and |mean B| ≤ .03. At the finest point require each last horizontal, vertical and time change ≤ max(.05, .10 times reference) in each bin. Use the same change limits for the last width check. Retain the 4 m/s V1 checks on the .05-wide rolling peak 1.05 and [.5,1] mean .26706757, levels within 25%, separate changes below 12.5% of target and loading beyond 45°. Retain R1's approximate JMSE early readings as context only.

## Energy and decision

For each accepted step test the transpose of the actual pressure constraint against the velocity correction in the mass metric. Compare work from the moving boundary with kinetic change at fixed masses, accounting separately for the free-body kick, gravity, other applied loads, stabilization, projection and transport. Check cut and body impulses and mass. Give signed and absolute sums and worst gains. Use S2's full-domain scales ρR³, ρR³U and ρR³U². Require each projection and transfer loss ≥ −1e−9 per step and absolute ledger residuals below 1e−7. Check decreasing gross projection and active mixing losses on joint refinement from .10/.025/200 to .075/.0125/400. Identify terms at roundoff separately. Net cancellation cannot excuse an energy source.

A resolved bin miss refutes agreement for that comparison. A failed refinement or energy check, incomplete coverage or unmatched controls preclude a pass. A theory miss alone does not establish a measurement miss. Only a joint vertical pass allows 60° at unchanged settings against both R1 Miloh scales, L limits as above, B levels max(.04,30%), changes max(.025,15%), mean 25%. Only after that pass repeat frozen W1–W4 in order with R1 inputs and settings recorded before launch. No soft shot, fitting, film or author contact.

Use only job 2136770 via on.sh, project splash-combine, node /tmp and a dedicated y1 archive. Enumerate permitted physical cores by usable NUMA domain and bind CPU and memory before each worker initializes. Inspect placement, load and throughput. Preserve failures and release only this allocation after archive verification.

## Cost check before the symmetry trial

The first 142 of 200 steps took 1126 s on the half-tank. The finest 400-step cases increase the number of columns and layers and the condition number may increase. To check affordability, test a 90° sector with slip symmetry on x = 0 as well as y = 0. Both horizontal axes will use the existing transverse grading beyond 1.2 R. This changes the far mesh and mirrors one diagonal pattern. Test the combined effect against the unreduced .10/.05/200 result in all five bins before using this sector. Require each absolute difference within the smaller R1 refinement limit across both references. Compare the width control at 3 R as well if available. Preserve the unreduced omission results. A symmetry-imposed zero lateral force is a constraint, so report the unreduced check separately. If used, keep the same sector on both ends of each refinement difference, and add the .10/.025/200 free controls for the joint loss check.

## Supplemental geometry controls after the first fine failures

The quarter tank misses the frozen tolerance at both widths. Exclude it. The original 3D half-tank grid is running. At .10/.0125/200 the first step fails the surface-moment guard. The reflected pre-repair mass is .0156279373 kg and becomes .0156872968 kg under relaxation. The initial value was .0156279375 kg. This motivates a zero-motion mesh control with the same tank and sphere at tangency.

Test an opt-in repair criterion only as a separate series. For each column tetrahedron let q0 be the mean ratio in the undeformed grid, and qcube that of the same tetrahedral subdivision of a cube. Limit the existing grading factor in the target mean ratio to q0/qcube. This measures distortion relative to intended aspect ratio and makes a stationary reference mesh admissible. Keep the existing mass, contact, inversion, momentum and energy tolerances. Check zero motion before and after the change. Do not mix this series with the primary tests or use it to reverse their failure.

For cost, test the full 3D half-tank with the same grading in x as in y outside 1.2 R. This keeps both signs of x and both tetrahedron orientations relative to the impact point. Compare with uniform x at the initial setting and 3 R walls, holding the original repair fixed. Require both comparisons within the original refinement bands before using this grading for longer supplemental trajectories. If feasible repeat the complete matched comparisons with the geometry control. Keep the original data and mark any time-censored coverage.

## Supplemental recovery after the inversion stops

The initial-shape change preserves a resting tank but some moving meshes still invert. For those supplemental attempts only, invoke R1's carried retreat if the ordinary trial has an inverted cell immediately before measurement. Material motion already bypasses the meridional slide. Keep all other treatments, including full pressure and moment checks. Expect identical accepted histories up to the first failed step. Require exact agreement except for timing and retain every failed prefix. This tests geometric continuation separately. It cannot change the primary verdict. Do not retry a pressure or surface moment failure by changing any tolerance.

## Completion check with transverse grading

The original 4.5 R half-tank at .075/.0125 has completed only 22/200 and 41/400 steps in roughly 6000 s. The remaining allocation may not cover both calculations. Use the already checked x grading for a supplemental comparison with the **original** repair target. At .075 R repeat .025 and .0125 R vertical spacing at both time steps, the finest 6 R box and the matching free tests. Include the .10/.0125 horizontal neighbours and the .10/.025/200 control for the energy comparison. Compare common completed bins to the original half tank. These runs separate the grading change from the initial-shape change. Neither replaces a failed or incomplete result.
