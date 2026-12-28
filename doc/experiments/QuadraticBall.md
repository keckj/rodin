# Does a quadratic ball pass the fixed-load check?

**The dry checks pass. The loaded ball still depends on the mesh.** Rotating N=6 by 22.5° changes the attack history by 22.26% with the triangulated contact surface. Repeating the pressure integral on the curved surface gives 15.08% in attack and 10.34% in outgoing momentum. The required limit is 5% on both. Use the specified N=12 linear fallback for the water study and keep its orientation uncertainty visible.

## What changes in the element

The default remains the P1 ball. The alternative uses Rodin's 27-node tensor quadratic displacement and geometry with a constant pressure multiplier on each hexahedron. Each multiplier fixes the integrated volume of one brick. The additional penalty on local volume change stays at 64 times the shear modulus. A small error in the integrated volume can coexist with a large local error.

The half-ball contains 2N³ bricks. The core half-width is 0.42 radii. Quadratic nodes sample the same radial map to the sphere. The reference gradient comes from Rodin's H1 element and a 3 × 3 × 3 Gauss rule. This rule integrates the reference volume exactly for the quadratic map. The nonlinear stress and the row-sum mass use that same rule. The input check requires positive nodal masses, distinct nodes, matching pressure supports and positive determinants at every quadrature point. The half mass follows the discretized volume. It is never fitted.

The accompanying tetrahedral mesh provides indexing, visualization and the linear surface used by contact. Pulling each of eight subcubes from its lowest numbered vertex gives 48 tetrahedra per brick and 24N² triangles on the curved half of the boundary. All solid volume terms use the quadratic map, including the viscous diagonal used for the contact iteration. Material self-contact still uses the triangle and edge checks. The integration sites do not certify positivity everywhere inside a brick or prevent a curved face crossing between samples.

### Pressure check

A shared face centre supplies a quadratic velocity that is zero on the other faces. Its flux tests the jump of the two constant pressures. Free exterior faces also test the constant level. I checked conditioning numerically on the actual undeformed meshes. Form the scalar stiffness plus lumped mass matrix H in radius units, and the pressure mass D of brick volumes. Let B be the derivative of the volume constraints with displacement in rows. Apply the symmetry restriction to the y component. The reported number is the square root of the smallest eigenvalue of D⁻¹ᐟ² Bᵀ H⁻¹ B D⁻¹ᐟ², using three copies of H. This is a discrete inf-sup test in the reference configuration. It does not prove a uniform bound after impact. The material solver also checks the pivots of each new pressure factor.

## Tests without water

All values below are computed for R = 26.2 mm, density 937 kg/m³ and G = 12.3 kPa. The two orientations are 0° and 22.5° about the transverse axis. Eigenpair residuals are below 7 × 10⁻⁹. The last column gives the single-core time for the unrotated wall test on Kraken.

|N|Half nodes|Pressures|Inf-sup, both|Mode Hz, 0° / 22.5°|Vertical rebound m/s, 0° / 22.5°|Time s|
|---:|---:|---:|---:|---:|---:|---:|
|4|1,241|128|.9036|58.723 / 58.697|1.7546 / 1.7584|16|
|6|3,925|432|.8923|58.681 / 58.675|1.7553 / 1.7561|67|
|8|9,009|1,024|.8880|58.672 / 58.670|1.7540 / 1.7546|200|
|10|17,261|2,000|.8858|58.670 / 58.669|1.7531 / 1.7537|502|
|12|29,449|3,456|.8843|58.669 / 58.668|1.7524 / 1.7528|1,137|

**Patch.** Stretch vertically by two, contract each horizontal axis by the inverse square root of two and impose the exact nominal traction using oriented curved-face integrals with three Gauss points per direction. Opposing contributions on internal faces cancel. In ten steps of 5 µs without viscosity, peak kinetic energy is below 2.0 × 10⁻²⁸ J per half across all ten tests.

**Free mode.** Excite the degree-two mode at 0.001 m/s without viscosity. The traction-free incompressible sphere gives 2.665622189 √(G/ρ)/(2πR) = 58.66785 Hz. Fit a sine of free amplitude and known initial phase over 40 ms at 25 µs. Frequency error falls from +0.094% to +0.0032% on the unrotated meshes.

**Wall.** Launch at 5 m/s and 32° down, without gravity or friction, with normal penalty 400 G/R, sixth-degree triangle quadrature and viscosity 6 Pa s. Run for 20 ms at 10 µs. Horizontal speed stays at 4.24024 m/s. Maximum nodal penetration ranges from 0.94 mm at N=4 to 0.60–0.61 mm at N=12. The largest drift in kinetic plus stored plus dissipated energy is below 4 × 10⁻¹² J per half. This is a compliant wall test.

## Fixed pressure history

Use the signed Q3f pressure from the N=4 water archive at 22 m/s, 32° down, without spin. It is a reconstructed pressure on material directions, smoothed with width 0.18 in chord distance and two time intervals. The 594 coefficients in time apply for 50 µs each. There is no refit after rotating the mesh. Gravity acts here. The pressure rotates with the current normal and acts on the current area. This test measures sensitivity to discretization under a common pressure. The resultant can change.

Use 6 Pa s and a 5 µs cap, Anderson depth six, 160 iterations and a relative stage tolerance of 10⁻¹⁰ with a unit floor in wave-speed units. Halve rejected intervals down to 1/1024 and return at aligned ticks. The primary replay uses degree-two triangle moments. A separate diagnostic evaluates the same pressure at 3 × 3 Gauss points on each native quadratic surface patch with current midpoint tangents. Only the pressure integration changes. The coupled water solver uses the triangulated surface.

Compare the major mass-axis angle on 101 equally spaced samples from 4 to 9 ms after first wetting, or 4.2 to 9.2 ms from release. This is a different angle from the film chord. For momentum use twice the simulated half mass times the two velocity components at 29.70 ms from release, in N s. Divide each Euclidean difference by the norm on the finer or unrotated reference. Require both errors at most 5% for both rotations and both refinements of a pair. A partial history can reject a pair on attack, but cannot supply an outgoing momentum.

![Changes in angle and momentum when the load is held fixed and the mesh is rotated](q9-rotation.svg)

The N=4 triangulated runs give (0.7285, 0.2249) and (0.7685, 0.2261) N s in 53 s apiece. Their orientation differences are 15.05% on attack and 5.25% on momentum. At N=6 and 8, rotation changes attack by 22.26% and 10.71%. Comparing N=6 with N=8 would look promising at 0° with 2.31% error. It gives 31.02% at 22.5°.

I stopped the remaining six triangle runs after about 3,780 seconds each. In the last 21 minutes, N=6 at 22.5° had advanced just 0.023 ms. Both N=6 meshes had points with more than eight times the original volume. The table gives the last time from release, number of rejected attempts and extreme sampled local volume ratios over the entire saved prefix. None of these runs gives a momentum at the common endpoint.

|N|Time in ms at 0° / 22.5°|Rejections|Local volume at 0°|Local volume at 22.5°|
|---:|---:|---:|---:|---:|
|6|13.500 / 12.268|2,719 / 3,006|.111–8.216|.097–8.206|
|8|10.054 / 11.001|913 / 1,004|.266–2.761|.326–3.770|
|10|3.591 / 4.230|573 / 604|.237–4.420|.374–1.964|

The curved pressure test allows more full comparisons. The following momenta are for the whole ball. Timings are seconds on one physical core, with both orientations shown.

|N|Momentum at 0°|Momentum at 22.5°|Rotation error in attack|Rotation error in momentum|Seconds|
|---:|---:|---:|---:|---:|---:|
|4|(.5706, .3460)|(.5950, .3723)|16.27%|5.37%|63 / 58|
|6|(.4424, .4685)|(.5081, .4576)|15.08%|10.34%|383 / 354|
|8|(.4120, .5006)|(.4629, .5064)|5.26%|7.90%|1,400 / 1,223|
|10|(.3951, .5427)|(.4325, .5576)|3.46%|6.00%|5,380 / 4,290|

In the curved test, N=6 against N=8 gives 4.51% and 6.39% errors in attack, 6.80% and 9.70% in momentum. Moving from N=8 to 10 reduces the attack differences to 1.90% and 0.30%, while momentum still differs by 6.77% and 8.43%. Even the N=8 unrotated case reaches local volume ratios from 0.414 to 1.650 while relative error in integrated brick volume stays below 1.1 × 10⁻¹². The variation between surface rules is itself significant. It does not identify which part of the coupled model accounts for the film discrepancy.

The last archived N=12 curved-pressure histories end at 6.118 and 8.850 ms, both before the 9.2 ms end of the angle window. They cannot complete a comparison. The N=12 dry checks above finished. No triangle-pressure N=12 run was attempted after the finer triangle runs stalled.

## Coupled checks of the opt-in path

These are exploratory V2 computations with the quadratic volume and triangular skin. All use the nominal viscosity and modulus, 2 mm release gap, 21.32 m/s, 31.9° down, zero spin, unilateral slip, donor transport and no height correction. The .20 R water uses 100 µs, the .15 R water 50 µs. The material cap is 5 µs for both N=6 and N=8. N=4 uses 12.5 µs, so comparison with that row also changes the cap. No material trial failed in these five runs. The outputs are 16–28 ms mass-centre slopes and elapsed seconds on one physical core.

|N|.20 R speed and angle|Seconds|.15 R speed and angle|Seconds|
|---:|---:|---:|---:|---:|
|4|11.181 m/s, 29.26°|831|—|—|
|6|11.669 m/s, 29.06°|4,671|11.369 m/s, 28.66°|4,455|
|8|11.743 m/s, 29.77°|12,044|11.889 m/s, 28.61°|10,760|

All five are unrotated. Their exit angles do not show whether a rotated mesh would agree. These checks do not replace the two-orientation test or enter the material sweep.

## Reproducing the tests

Run the mesh generator from the FreeSurface example directory. Each line in the companion file gives one brick in pressure-label order with 27 zero-based vertices, x fastest. The standalone executable requires the Q3f binary pressure moments in the run directory only for replay.

```sh
python3 QuadraticBall.py a4 4 0
python3 QuadraticBall.py b4 4 22.5
PETSc_Ball a4.mesh patch-half 5e-6 10 0 0 64 0 0 6 a4.hex
PETSc_Ball a4.mesh mode-half 25e-6 1600 .001 0 64 0 0 6 a4.hex
PETSc_Ball a4.mesh oblique-half 10e-6 2000 5 400 64 0 6 6 a4.hex
PETSc_Ball a4.mesh replay-half 5e-6 5940 22 0 64 0 6 6 a4.hex
PETSc_Entry a4.mesh skip .20 100 30000 21.32 0 2 6 12.5 -1 1 0 0 31.9 off q2 a4.hex
```

The rebuilt N=4 executable reproduces the four standalone histories exactly apart from elapsed time. The P1 patch still runs without the companion file. Missing, repeated and surplus connectivity and invalid material options were rejected. Both example targets build and the three edited C++ files pass the Rodin style check.
