# Z1 protocol before force calculations

Can the vertical force be distinguished from its spatial and temporal discretization errors over the first radius? Start at a662670f6. Use only Rodin on job 2137241. Keep wall motion, the two shape choices and the two public speed references independent of the outcome.

## Equations and method selection

Scale length by R = .02223 m, speed by the initial U, density by 1000 kg/m³, time by R/U. Height z is positive up, depth d and body speed V positive down. Use incompressible inviscid axisymmetric water without swirl, initially at rest below z = 0. With G = 9.81 R/U²,

    div(r u) = 0,    D_t u = −grad p − G e_z,    d' = V,
    V = 1 (prescribed) or M V' = M G − L π/2,    M = .578/(1000 R³).

Impose slip and no penetration on the wet solid. Use weight 2πr throughout, zero radial velocity and zero axis flux at r = 0. No shear, surface tension, film or contact angle model. Compare a sphere and the same lower hemisphere continued vertically by a cylinder. Use the same mass for both. The paper describes a [hemispherical nose](https://doi.org/10.1017/jfm.2023.820). Cylinder continuation is the specified idealization.

Test Rodin MMG P1 level-set conformation first. Require preservation of liquid volume and constant-field kinetic energy (including an unresolved thin wall layer) under reconstruction. A missing layer, a failure, or a gain above the energy threshold rules out direct repeated transfer by interpolation. Record the test and its limitations. The fallback is a body-fitted meridian with fixed connectivity in translation, a conservative water fraction, and a Rodin P1 pressure impulse. It avoids transferring a velocity between unrelated triangulations each step. Use angle from the lower pole and normal distance with a graded exterior and vertical lines above the cylindrical shoulder. Integrate the metric in the two coordinate directions. Check both unit sphere impulses with the same weighted stiffness. Use a hydrostatic far reservoir and vary its distance. Check conservation on moving control volumes including open boundary flux.

For the fallback let P denote pressure impulse and m the lumped liquid mass. Use the difference of P across a dual face times its vector area to kick the two adjacent supports, with mass weights. The paired normal velocity is the same weighted average. Use the wall projection of P for the body, including simultaneous recoil. Check the transpose numerically. Use a positive stiffness bounding the kinetic response, a unilateral pressure solve for capacity and a conservative donor remap. Identify the work of gravity, far pressure, any volume slack and the effect of replacing full face velocity by wet flux. Measure projection loss from work less kinetic gain, and mixing from the actual mass transfers. Record both signs, absolute sums, worst gains and independent residuals. Do not equate the clipped transport flux with the power adjoint.

Use atmospheric gauge zero at connected or trapped gas (immediate venting), allow separation at zero compressive pressure with no adhesion and retain spray until it leaves the domain. Test air inertia separately with a stagnation pressure scale ½ρ_air U² (ρ_air = 1.2 kg/m³) on the exposed leading face. This is a scale test only. Test jet removal by discarding dilute outgoing spray at the wall beyond 45° with less than 10% fill and no pressure, counting removed mass and energy. Test separation by venting the wall at the equator where downward motion ceases to displace liquid normally, as a limiting early release. Treat an inactive control as such. Score no treatment by its proximity to data.

## Sequence and comparisons

1. Hydrostatic rest, full-space added mass 2π/3 and equipotential half-space π/3 in ρR³ (dipole odd in z), remesh and transfer checks. Give errors and orders. Separate outer truncation.
2. Prescribed 6 m/s to .2 in τ = Ut/R. At least four near-wall pitches near .04, .02, .01, .005 and two time steps per pitch. Include an independent time change and matched spatial comparison. Wagner's paraboloid condition gives a² = 3τ and disk half-space mass 4a³/3, hence L ~ 12√(3τ)/π. Compare early integrated values, not the singular derivative at first contact. The [axisymmetric Wagner formulation](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/gravity-effects-in-twodimensional-and-axisymmetric-water-impact-models/F9E04114491659ABAD99F02DAD4E6D34) is an asymptotic check. Also integrate the corrected Shiffman–Spencer record. Save z1-early.md before radius runs.
3. For each shape, prescribed 6 and free 4 and 6 through τ = 1. Refine both coordinate pitches and time. Test separate last changes, domain width and closure sensitivities. Estimate bin uncertainty by the sum of absolute last space, time and width increments, reporting reversals and larger preceding changes. This is an empirical resolution estimate, not a rigorous bound. Large or growing changes, incomplete intervals, nondecreasing gross active losses under joint refinement or failed balance checks preclude a convergence claim. If a band edge falls in the estimated range flag the comparison as unresolved. Report actual recoil depth and momentum.

## Frozen Y1 scoring

Use R1 copies of [Antolik et al. data and the corrected derivative](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862). Integrate piecewise linearly in τ without time shift. Multiply the accelerometer signal in g by .578 × 9.81 with no gravity offset. Scale upward force and impulse per elapsed time by ρπR²U²/2 using initial U.

|Reference|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|
|Sphere theory|.9339538|.8748300|.5530061|.2871210|.1175898|.5533001|
|Rigid 6 m/s|.8467968|.8013230|.4779515|.3156154|.2696384|.5422650|
|Rigid 4 m/s|.8694490|.8059064|.4708945|.2717857|.1954473|.5226966|

Compare prescribed separately with theory and measured 6, free with the corresponding measurement. Require absolute error ≤ max(.08,.20 × reference) per bin, ≤15% in radius mean and |mean B| ≤ .03 (zero by axisymmetry). Require each last spatial, time and width change ≤ max(.05,.10 × reference) in each bin. At 4 m/s also require the rolling .05 peak 1.05 and [.5,1] mean .26706757 within 25%, individual changes below 12.5% of target and loading beyond 45°. Y1's approximate JMSE readings 1.04, .95, .76, .59 (±.03 at .1 through .4, different speed and radius) are context only. These allowances are engineering choices.

Use full-domain scales ρR³, ρR³U, ρR³U². Require each projection and transfer loss ≥ −1e−9 per step and absolute balance residuals below 1e−7. Check decreasing sums of absolute projection and active mixing losses on matched joint refinement. Log failed attempts and never fill missing bins. A resolved bin miss refutes agreement with that reference only. Keep numerical resolution, physical model sensitivity and experimental uncertainty separate. No oblique or 3D calculation or shot.

## Before entry, after the first static test

Use prescribed laboratory rest at the outer radial face (zero disturbance normal velocity), with relative inflow, atmospheric support in gas and a width check. Use the same hydrostatic pressure difference for the force and volume predictors in full liquid. Scale that difference by the square of the smaller adjacent fill in the transition since the mobility can grow inversely with fill. The pressure face flux and its transpose use full area. Fraction upwinding applies to advected volume, with the corresponding recoil term solved simultaneously. Use n = 40, 80, 160, 320 intervals to the equator and first radial pitch 1.6/n, outer radius 6, radial growth 10% or less. Start the early comparison with step caps .001 and .0005, reducing for outflow CFL. Keep failed prefixes.

## Supplemental refinement before the control runs

At cap .00025 the early first-bin increments increase through .005. Add n=640 (first radial pitch .0025, angular pitch .00245437), cap .000125 and .00025 plus its width and one-coordinate neighbours. Compare once more at n=320 and .000125 for the joint spatial change at fixed cap. Use the same law, tolerances and scoring. Keep the .005 closure and grading controls. Include the larger of the last joint spatial change and sum of separate coordinate changes in the resolution estimate to guard against cancellation.
