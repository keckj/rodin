# Why braking and lift can move separately

**The direction of the water impulse is the constraint.** A nearly correct exit angle alone gives no such constraint. At a given angle a faster exit also has a higher vertical velocity. I therefore compared both momentum components, the orientation of the loaded surface, and the change in each component at fixed motion.

[Plan](E1-plan.md) · [Initial force audit](E1-early.md) · [Measurement](E1-measurement.md) · [Histories reduced to endpoints](e1/e1-table.csv) · [Sector totals](e1/e1-zones.csv) · [Single changes](e1/e1-changes.csv) · [Matched paths and refinements](e1/e1-pairs.csv)

![Brake and lift accumulated during entry, turn and recoil](e1/e1-impulse.svg)

## How steep must the loaded front be?

Let n point out of the sphere. A compressive impulse j on the half-tank contributes (B,L) = 2j(nₓ,−n_z) after reflection. Summing the forces over a fixed pressure pattern and rescaling them cannot change B/L. With only compressive forces below the equator, B/L is a lift-weighted average of nₓ/(−n_z). The observed velocities therefore constrain where load must be supported. The [initial audit](E1-early.md) also bounds direct shear and line forces.

For a maximum penetration dR and contact at or below still water, −n_z ≥ 1−d. Hence the tilt towards the rear is at most acos(1−d). At the numerical depth W2 needs at least one pressure-bearing point 0.171 mm **above** still water to reach the central experimental ratio by compression alone. In W3 and W4 the depth alone permits the target direction. In all three cases the numerical surface already rises well above the plane. A shortage of force at high tilt can coexist with plenty of height.

|D1 fine, smaller step|Depth/R|Maximum tilt below water|Target tilt|Largest recorded tilt|Highest witness, mm|Forward cuts above water, B in mN s|
|---|---:|---:|---:|---:|---:|---:|
|W2|.395|52.75°|56.19°|68.21°|.789|4.267|
|W3|.582|65.29°|59.97°*|81.47°|.860|4.911|
|W4|.760|76.12°|67.52°*|86.43°|.867|3.547|

The asterisks use vertical momentum change without the unreported weight impulse. The witness is the water point at the beginning of a loaded step. Its height and the normal at a swept contact can refer to different instants. Here forward means nₓ > 0, including some belly and side cuts. The [sector totals](e1/e1-zones.csv) use the dominant component instead.

### Best redistribution on the recorded support

Freeze normals, times and supports on each D1 trajectory. Let cᵢ be the impulse available per unit peak pressure, twice the triangle area times the duration in the half-tank, prorated at exit. Divide one face's area among its simultaneous cuts in proportion to absolute load. This counts a whole loaded triangle even for a point contact. Alternatively let cᵢ be the actual full impulse at that cut. A multiplier k then allows any reassignment between zero and k cᵢ, including discarding load entirely.

At unit cap, fill cuts in decreasing order of nₓ/(−n_z). At fixed lift this maximizes brake, since exchanging equal lift towards a steeper normal increases brake. Stop where the cumulative B/L first falls to the desired ratio, taking the necessary fraction of the last cut. The target lift divided by the accumulated lift is the smallest feasible k. Smaller caps would require more lift on the unit envelope, where the best ratio is already lower. The calculation checks all active normals have negative z and checks the intersection numerically.

|Fixed support|Least possible peak effective pressure, MPa|Last tilt filled|Least possible maximum factor on individual impulses|
|---|---:|---:|---:|
|W2|12.68|51.26°|5.46|
|W3|5.85|51.66°|2.40|
|W4|7.99|59.33°|3.48|

These are conditional requirements, with the same vertical proxies as above. The two columns optimize different quantities. Neither determines a physical peak pressure. Admitting new wet area or a different path changes the feasible set. Even nearly identical impulses can involve different faces at vanishing load. The coarse W4 repeats, for example, have 7.36–7.38 mm² mean loaded area. The area estimates should be read at that level of precision or worse.

## Where the water model can change the direction

The implementation lives in `examples/PETSc/FreeSurface`. The W2 and W4 comparisons use one 1.397 g rigid sphere of radius 3.5 mm, first touching flat water at rest. The density and shear modulus used for nondimensionalization do not give this sphere any compliance. Water density is 1000 kg/m³. The comparison starts at contact and includes gravity. The nominal launches are those of [Lyu, Yun and Wei, Table 1](https://html.rhhz.net/jmsa/html/20210410.htm). No extra incident spin, flight drag, wave, impact offset, surface treatment or camera correction has been inferred.

* **Contact and release.** `Basin.cpp` uses each moving P1 triangle and an analytic sphere. Four equally spaced stations include the end of the step. A gap below −10⁻⁴ h adds a supporting plane with a barycentric witness. `Impact.cpp` and `RigidContact.cpp` couple pressure, unilateral normal load and recoil. They update the cut set after solving the velocity problem, with a projected gap tolerance of 10⁻⁵ h. The local pressure response uses a finite neighbourhood, followed by global pressure solves. The final geometric check allows 10⁻³ h. Changing facets or time steps can change the normal distribution, especially on thin fronts. The default allows compression only at the interface, even though water pressure inside is not clipped to positive values. No rear push of appreciable size was found in the steel histories. A pressure deficit on the receding rear could pull backwards. A pull on the front instead pushes the sphere forwards.
* **Water, air and the sphere surface.** The three-dimensional, reflected half-domain has P1 vector velocity, lumped mass and P1 pressure on tetrahedra. Velocity may have curl. There is no irrotational constraint. The predictor uses explicit bulk viscosity (0.001 Pa s), gravity and a linearized surface energy (0.072 N/m) with open-edge conormals removed. Slip on steel gives no resolved no-slip boundary layer. There is no roughness, contact-angle dynamics, entrainment, turbulence closure, two-phase gas pressure, acoustic compressibility or evolving vapour cavity. Tangential traction, spin, separation and ventilation can change the front or wake pressure indirectly. Symmetry excludes asymmetric spray and off-plane spin. The water can rise and overturn, but the fitted surface cannot break into detached jets, trap resolved air or rejoin after splash. No separate jet removal occurs in the contact region.
* **Pressure and time integration.** A backward Euler velocity projection couples water and sphere with gravity split around the sphere update. Prescribed runs use zero inverse mass and impose translation, with water gravity retained. Pressure stabilization adds the variance of the element gradients relative to the lumped projection, weight one, and its matching mass flux. This can change short wavelength pressure at the advancing edge. The global pressure and edge-flux solves use 10⁻¹⁰ relative tolerance. Nodal continuity is checked to 10⁻¹⁰ in scaled mass. D1 shear, when requested, acts after transfer with torque and a local no-reversal limit. This splitting is another source of uncertainty.
* **Surface geometry.** In `Motion.cpp` the base mesh follows the local water normal speed. It relaxes horizontal drift tangentially towards the original columns over h divided by launch speed. The interior starts from relaxation towards vertically stretched columns and receives six harmonic smoothing sweeps. Where the norm of the sum of incident area vectors divided by the sum of their norms is below .9, crest rounding moves the vertex towards the local centroid by up to 35% of the displacement. This can change pile-up. The element quality treatment is a separate operation. It targets shape .32 with far-field grading. It first fixes mobile surface vertices for two passes, then restricts changes to the tangent plane, using the radial direction within 1+h of the centre in radius units and the surface normal farther away. Starting at pass eight it permits normal motion to prevent bad elements. The `repair` diagnostic retains that tangent restriction. Contact projection, local backtracking, crossing prevention, moment correction and their retries still operate. Thus even this treatment cannot guarantee exact surface kinematics.
* **Transport and conservation.** The default conserves volume and horizontal first moments between shifts with tolerance 5 × 10⁻¹² in scaled units. The vertical first moment can relax during contact. A graph correction matches edge mass flux to actual mesh motion. Subcycled donor transfer mixes velocities. Momentum redistribution and an energy cap follow. A sharper velocity field need not support a steeper pressure resultant. There is no MMG remeshing in this moving box. Thin sheets can instead suffer pinching, smoothing or local retreat, and low positive element quality can persist.
* **Box, resolution and supports.** `Lyu.cpp` advances the window one horizontal pitch at a time, copies the overlap, adds undisturbed water ahead and attenuates velocities and displacements with a cubic envelope in the last 1.5 R. It may repair outgoing tetrahedra. The open region exports mass, momentum, vorticity and energy. Side and floor distances are 3 R with an x extent rounded up to full pitches on either side. Slip walls truncate the pressure field. Depth of the fine layer, vertical anisotropy, tetrahedral orientation, initial grid alignment, effective distance to the taper and lateral confinement can change the front and sheet. No averaging over mesh phases or manufactured roughness was used.

## Water alone

The [frozen test](E1-plan.md) drives the sphere at (30,0,−10) m/s for 10.5 μs with 2.25 R nominal wall offset, h/2 vertical spacing and .30 R fine layer. Its disk expands on all sides. In the small-slope paraboloid approximation, put a² = 3RWt, x relative to the translating pole and b² = a²−x²−y². Differentiating the negative displacement potential twice at a fixed laboratory point gives

    p = ρ [(3RW + 2Ux)²/b − 4U² b] / (3πR).

Integrate p and xp/R over the disk and average in time. Polar Gauss quadrature with r = a sin θ and t = T s² reproduces the planned analytical means 0.10584 N and 1.470 N to better than 10⁻¹¹ N at orders 48, 96 and 192. The substitutions handle the edge singularity and startup. See [Scolan and Korobkin](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/) and [Moore et al., §4](https://people.maths.ox.ac.uk/~howison/papers/3DObliqueImpactAccepted.pdf).

|h/R|Steps|Brake, N|Lift, N|Brake error|Lift error|Half stabilization B / L, N|
|---|---:|---:|---:|---:|---:|---:|
|.075|10|.06861|1.1005|−35.2%|−25.1%|—|
|.075|20|.07913|1.1583|−25.2%|−21.2%|.08144 / 1.1800|
|.050|10|.06869|1.0415|−35.1%|−29.1%|—|
|.050|20|.07939|1.0888|−25.0%|−25.9%|.08093 / 1.0923|
|.050|40|.08399|1.1185|−20.6%|−23.9%|.08457 / 1.1314|
|.0375|20|.07268|1.0554|−31.3%|−28.2%|.07267 / 1.0552|
|.0375|40|.07886|1.0859|−25.5%|−26.1%|.07900 / 1.0877|

**No resolved pass.** The limits are ±30% for brake and ±20% for lift, with changes smaller than 15% and 10% of the analytical means on refinement. The base fails lift on every grid. Half stabilization passes the component limits only at .075 R with 20 steps. On the last grid at 40 steps both components are low by about a quarter, yet B/L ≈ .0726 against .0720 analytically. This differs from the selective lack of brake in the skips. The last pitch change at 40 steps and the last time change at .0375 R are each within the refinement allowances. Their opposite signs argue against extrapolating a correction. The final disk radius spans just eight horizontal pitches on the finest grid and the penetration is only 1.6 vertical intervals.

For a check on the approximation **after** the primary comparison, I integrated the positive part of [Scolan's modified Logvinovich pressure, Eq. 13](https://www.sciencedirect.com/science/article/pii/S2092678216302801) on the same disk with the axes exchanged. The means are .07987 and 1.12835 N. Orders 96 and 192 differ by less than .000002 and .000008 N. This is a second estimate for the paraboloid. The paper describes limits on experimental horizontal-force resolution. Finite-slope effects could plausibly account for much of the difference from the leading formula. I kept the original score. Neither analytical approximation validates wake closure or steep contact on W2–4.

## What moves the free shots?

D1 tests the same launch on two meshes and two time steps. W2 uses h/R = .15 or .10, Δt = 2.5 or 1.25 μs. W3 and W4 use .1875 or .125 and 3 or 1.5 μs. The fine vertical pitch is h/2 through .45 R for W2 and .75 R for W3–4. In order W2–4 the horizontal velocity spans are .139, .329 and .534 m/s. These are comparison scales from four calculations. Larger modelling sensitivities are possible.

I checked the existing D1 `layers` rows with a .06 local shear cap and launch spin divided by speed over radius of −1, 0 and +1. The horizontal velocity errors span +2.45 to +3.54 on W2, +2.74 to +4.40 on W3 and +6.69 to +8.73 m/s on W4. Thus a particular spin with large shear can exceed the numerical span, but the sign depends on the input. Neither the spin nor such a shear law is established for these shots. At zero spin this cap increases the errors. Fixing the side and floor velocities decreases errors by .024, .042 and .054 m/s. Moving the walls from 3 to 4.5 R increases errors to 3.154, 3.859 and 8.121 m/s. The latter is a large sensitivity for W4 in the wrong direction.

E1 repeats W2 and W4 on their coarser grids and larger steps. Both control builds reproduce the D1 exits to 10⁻¹⁰ m/s. The table gives **gain in brake divided by mass** in m/s. Positive values reduce excess exit speed. The last column is the change in mean brake in mN for the prescribed reference at .075 R with 20 steps. See [the full comparisons](e1/e1-changes.csv) for lift, angle and reference limits. Each change uses the unaltered control from the same build, except that changing midpoint diffusion uses the otherwise identical midpoint control.

|Change|W2|W4|Reference ΔB/T, mN|
|---|---:|---:|---:|
|Cut tolerance divided by four|−.010|−.028|+.104|
|Eight sweep stations|+.002|+.015|+.010|
|Vented opening contacts|−.00005|+.00049|0|
|Unvented opening contacts|+.022|+.355|−.178|
|Bulk viscosity off|−.00015|−.00038|−.002|
|Surface tension off|+.00004|−.00024|−.0003|
|No crest rounding|−.191|−.588|0|
|Round only tangentially|−.152|−.444|0|
|Half column relaxation rate|+.028|+.456|−.121|
|Tangential quality correction throughout|+.325|+2.127|0|
|Bounded height moment|+.073|+.183|+.006|
|Half outgoing layer thickness|−.043|−.245|+.00007|
|Double fine layer depth|−.002|+.010|−.016|
|Half vertical pitch|−1.222|failed|−5.841|
|Half pressure stabilization and associated flux|+.038|+.177|+2.305|
|Midpoint transport with unit diffusion|+.060|+.148|+.006|
|Remove midpoint diffusion|−.839|−1.783|−.356|
|Reduce midpoint diffusion by gradient recovery|−.237|−.653|−.276|

### Does releasing too soon lose a rear pull?

The two opening tests apply the existing `WetPatch` diagnostic to the rigid sphere. Initially touching water faces within .001 h have fixed opening planes, merging coincident rows. The most negative multiplier is −99 kPa times the initial associated face area and the step duration. The cap comes from the earlier atmospheric to vapour pressure difference used in the water separation tests. The joint solve retains the unilateral swept constraints. In `sealed` the solver removes pulling faces reachable from the free boundary by edge adjacency around pure compression, excludes the symmetry edge as an air source and repeats the solve. In `bound` it suppresses venting. This is a stress test of the available contact patch. Neither case describes a new water bridge across a finite gap or models cavitation dynamics.

Under the unvented assumption pulling contacts contribute signed (B,L) of (−.078,−.157) and (−.208,−.461) mN s. Their rear part with nₓ < 0 supplies only +.00020 and +.00090 mN s of brake. With venting those rear contributions are zero. The small total gains under the unvented assumption include changes in compression and trajectory. They cannot be attributed directly to a missing rear force.

### Does dissipation remove the brake?

In the fine, smaller-step D1 histories the water volume changes by as much as .71%, 1.05% and 1.20% relative to the starting box through the final frame. After subtracting the logged window exchanges to exit, the absolute residual is below 5 × 10⁻¹⁷ m³ in each. The corresponding kinetic budgets below are full-domain joules up to crossing. Positive loss columns give magnitudes. Projection includes the relative contact work, pressure work and backward Euler corrections to water and ball.

|Shot|Ball energy loss|Projection loss|Donor mixing|Mixing within 2 R during contact|Net transfer loss|Projection + transfer loss|
|---|---:|---:|---:|---:|---:|---:|
|W2|.362|.023|.257|.250|.256|.280|
|W3|.616|.041|.428|.413|.426|.467|
|W4|.787|.049|.542|.521|.540|.589|

Mixing is part of transfer. Net transfer includes the subsequent balance correction. The sum in the last column excludes energy exported by the moving window, the predictor and other external work. It is not a closed-tank energy error. The large near-field mixing motivated the independent variation of transport. Removing midpoint diffusion takes its mixing loss to roundoff yet decreases braking and moves both exit angles outside ±.30°. Reducing it by gradient recovery also decreases braking. The experiments reject the simple prediction that reducing these losses restores the missing impulse.

### Which part of the change in brake is caused by motion?

Restricting the quality correction to tangents after pass eight was the only change in the initial screen that increased braking above the original spans on both shots. At the base step it increased penetration from .374 to .389 R and from .701 to .775 R. Exit moved from 1.755 to 1.879 ms and from 2.175 to 2.518 ms. Above-water forward brake went from 4.380 to 5.222 mN s and from 4.253 to 6.970 mN s. The remaining horizontal excesses were 2.658 and 5.328 m/s. The independent reference showed identical forces with and without this change on both .075 and .05 R grids at 20 steps.

![The free paths and the sign reversal of the change in brake at fixed motion](e1/e1-paths.svg)

To separate the response at fixed motion from the response to motion, I replayed **each** free path with **each** water treatment. P prescribes the original coarse D1 path. T prescribes the deeper path from tangential repair. Each step uses the saved displacement divided by the recorded time interval. The sphere receives no recoil. Force integrals stop at the crossing for the imposed path. Position differences stay below 5 × 10⁻¹⁶ m. The two diagonal replays reproduce both impulses from their corresponding free shots within .0005 mN s per component. The tiny differences can include the changed contact iteration. This test is internal to the solver.

|Change, mN s|W2 ΔB|W2 ΔL|W4 ΔB|W4 ΔL|
|---|---:|---:|---:|---:|
|Both free|+.454|−.012|+2.972|−.165|
|Change repair on P|−.319|−.622|−.504|−1.643|
|Change repair on T|−.361|−.724|−.555|−1.867|
|P to T with original water|+.815|+.712|+3.527|+1.702|
|P to T with tangential repair|+.773|+.610|+3.476|+1.478|

For example, the W4 brake gain is reproducible either as −.504 + 3.476 or as 3.527 − .555 mN s. The path change dominates **in this numerical experiment**. The increase in forward load above the plane at prescribed P is also instructive. It is +2.571 mN s for W4, while total brake falls. Raising the front alone is an inadequate explanation. Pressure moves between different orientations and regions.

### Could direct spin or air loads close the gap?

A perfectly smooth sphere with normal-only contact has (ω × Rn)·n = 0. Rotation cannot directly change its normal velocity. The [high-spin experiment](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/ricochet_Miloh.pdf#page=3) estimates peripheral speed about .9 of translation under deliberately imposed spin. This supplies a scale for a stress test. Lyu's actual spin is unknown. For |ω|R at most the launch speed, assuming still ambient water and ignoring local jet speeds, the surface speed is at most twice launch speed. Re-evaluating the [ITTC correlation](https://ittc.info/media/5516/03.pdf#page=27) at that upper speed on the same recorded area-times gives at most .302, .423 and .547 mN s of direct brake, even directing it all backwards. D1's .06 cap applied to the original scalar loads allows .610, .966 and 1.249 mN s. Spin-dependent separation and changes in pressure remain outside these estimates.

For air take ρ = 1.2 kg/m³, ν = 1.5 × 10⁻⁵ m²/s and the entire projected disk exposed to launch speed throughout the computed interval. At Re = 26,500–27,400 a generous coefficient of one exceeds the smooth-sphere curve in [Morrison, Fig. 1](https://galileo.phys.virginia.edu/classes/109N/more_stuff/Applets/Projectile/DataCorrelationForSphereDrag2013.pdf). The resulting impulses are .147, .164 and .178 mN s. Required coefficients would be 27.9, 26.9 and 54.4. This excludes ordinary direct aerodynamic resistance under the stated assumptions. Air cushioning at first touch, cavity ventilation, spray loading and uncertainty about flight intervals are different questions. There is no demonstrated coefficient for such a correction on these shots. I introduced no fitted drag, spin, skin or wetting term.

## Relation to the other experiments

The supplied `birk.py` and `crit.py` evaluate a simplified analytical pressure model and a full-immersion criterion. The lead reports W2–4 exit speeds of 54.14, 50.99 and 45.77 m/s. The proximity to D1 is interesting because those calculations lack the finite element transport and repair operations. Their assumptions about wetting, force and duration differ. The arbitrary change in wetted height in that comparison is a sensitivity only. I used neither the 1.5 factor nor the pressure law as a correction to Rodin. The independent threshold comparison uses the published high-speed relation.

Q8's finer contact-line calculation raised the rear sheet but reduced late braking in V2. In Q10 the 18 nominal tangential ratio errors averaged +.0713, falling to −.019 for the +3° launch scenario. For the eight refined shots all computed tangential ratios rose, with water grid, material grid and actual mass changing together. C1 reports no joint speed and angle match from the tested Lycra mechanisms. The nominal soft-ball trend is compatible with several explanations. The steel and rubber calculations have not been shown to share a cause.
