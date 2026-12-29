# The late vertical force stays too high

At .10 R and 200 steps the vertical force agrees with both published curves in the first .4 R. Over .8–1 R it is about twice the [rigid drop result](https://doi.org/10.1017/jfm.2023.820). Eliminating the donor term in the momentum transfer removes an identifiable numerical loss and reduces that force. It also worsens the second interval and reduces the backward force at 60°. The [individual tests](r1/r1-checks.csv) require agreement throughout entry.

![Drag, backward and upward loads, and late angular pressure](r1/r1-force.svg)

## Comparisons fixed before the trajectories

See [plan](R1-plan.md), [public data and uncertainty](R1-sources.md) and [input values](r1/r1-reference.csv). Penetration d is measured in radii from tangency. Backward B and upward L are divided by qπR² with q = ρV²/2. For the vertical test drag equals L. The measured row uses five rigid-hemisphere trials at nominal 6 m/s with Vt/R as the abscissa. SD here is the bin mean of pointwise deviations. It is not a confidence interval. Uncertainty in speed alone gives about 5% in ordinate and 2.5% in depth. The [constant-speed curve](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/shiffman_corrected_dmdx.csv) is an added-mass derivative for a sphere. Neither finite recoil nor the hemisphere geometry is modelled in the prescribed test. The two references differ by .152 late, almost the combined .160 allowance.

|Vertical drag|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|
|Sphere model|.934|.875|.553|.287|.118|.553|
|Rigid measured|.847|.801|.478|.316|.270|.542|
|Mean SD|.033|.008|.013|.018|.018|.018|
|Fitted base|.907|.783|.641|.591|.551|.695|
|Central|.853|.649|.567|.533|.473|.615|
|Change to base from .15 R|−.074|−.001|−.033|−.045|−.058||
|Change to base from 100 steps|+.026|−.002|−.003|+.003|−.00005||

The final pitch change exceeds .05 in the last bin. The small final time change would be misleading by itself. Spurious mean vertical-entry B is +.0046 against a .03 limit. The largest single-step drag is 1.859 at endpoint d = .105. A .05 R moving mean peaks at 1.064. An early peak alone would conceal the sustained excess. As a secondary check the averages over ±.05 R around .1, .2, .3, .4 are .976, .935, .771, .670. The corresponding visual readings from the longer black curve in [JMSE Fig. 7](https://www.mdpi.com/2077-1312/7/5/122#fig_body_display_jmse-07-00122-f007) are approximately 1.04, .95, .76, .59 (±.03 by eye). That calculation uses a different speed and radius. These point readings do not extend to the last interval.

### Oblique translation at 60° below horizontal

I found a usable pair of force components in [Miloh's analysis](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/Miloh1.pdf). Its approximate free-surface condition and the factor-of-two ambiguity documented in [the source checks](R1-sources.md) limit the inference. I found no matching experimental record with both forces against depth. [Suh, Go and Rhee](https://www.up.pt/arquivoweb/paginas.fe.up.pt/_icem20/proceedings_icem20/data/papers/19885.pdf) report torque-derived drag for a circular path. The historical [ONR discussion](https://www.onr.navy.mil/media/document/recent-contributions-basic-hydroballistics#page=21) does not give a usable pair of ordinates.

|60° coefficients|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|
|---|---:|---:|---:|---:|---:|---:|
|Literal Miloh B|.042|.172|.319|.458|.581|.314|
|Fitted B|.075|.210|.257|.255|.257|.211|
|Literal Miloh L|.547|.643|.489|.283|.089|.410|
|Fitted L|.676|.609|.546|.498|.469|.560|
|Fitted along-path drag|.623|.633|.602|.558|.535|.590|
|Fitted cross-path lift|.273|.123|.051|.028|.012|.097|

The last interval has too little backward load and too much upward load against the literal curves. Halving the targets changes late B to .290 and L to .045. That brings this B interval inside the band, with L still far outside it. Both force directions must pass. The [comparison tables](R1-details.md) also give both interpretations in along-path and cross-path axes. See [the full time series](r1/r1-curve.csv).

## Pressure and separation

The normal pressure estimate sums signed normal impulses of the swept contact constraints, reflects the half-domain, then divides by the interval duration and the exact spherical band area. The area is 2πR²(cos θ₁ − cos θ₂), halved for one fore or aft sector. Dry areas contribute zero. This estimates mean traction on the sphere. It is sensitive to the location of discrete loaded triangles. Multiplication by 18 kPa converts the coefficients below to pressure. Using each constraint's actual normal recovers B and L within 10⁻¹⁰ in each complete interval.

|Late pressure / q|0–10°|10–20°|20–30°|30–40°|40–50°|50–60°|60–70°|70–80°|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Vertical|1.106|1.493|.892|.932|.576|.090|0|0|
|60° front|.803|.994|1.126|1.206|.930|.636|.431|.099|
|60° rear|.712|.524|.312|.181|.038|0|0|0|

Angles are from the downward pole. I estimate geometric separation by the outermost closest point of a final interface triangle within .001 pitch of the sphere in each 30° azimuth sector. The loading edge uses the outermost positive swept normal impulse. A thin or disconnected sheet can touch outside the loaded region. Neither diagnostic identifies a zero of viscous wall shear. No measured pressure or separation data enter the score.

At .8–1 R, vertical median geometric edges span 65.9–70.6° over the six sectors, compared with 51.3–56.6° for the positive load. In oblique entry the leading and trailing sector medians are 78.6° and 34.4° geometrically, 72.7° and 27.8° under positive load. All six sectors were occupied throughout these two late bins. See [pressure](r1/r1-pressure.csv) and [angular extrema, medians and coverage](r1/r1-separation.csv) for each depth interval, pitch and step.

## Isolating numerical causes

The coarse vertical comparisons use .15 R and 100 steps. The [matched table](R1-details.md) gives both angles. With explicit donor transfer the late drag is .610. Changing only to the square-root mass midpoint with donor diffusion retained gives .610. Holding that midpoint and removing the symmetric diffusion gives .517. With the recovered smooth limiter it is .519. Half pressure stabilization gives .607, half horizontal relaxation rate .584, no rounding .619, tangential repair .599, twice the number of sweep stations .609, meridional slide .616, vented opening .609 and the unvented tensile bound .566.

For the energy comparison use the two half-domain ledgers and divide the losses by qπR² times travel distance. In the planned .10 R, 200 step vertical run the transfer loses .1044 in late drag units, almost all from donor mixing. Total recorded projection and transfer loss is .1115. Removing symmetric diffusion gives zero mixing and .0102 combined loss. Drag decreases by .079, less than the change of loss, because the flow also changes. Only the matched change of scheme establishes the size of the force response. The residual after subtracting these losses includes changes of water kinetic energy and other work. It cannot be interpreted as a correction to the pressure.

### Equation check

The skew edge flux integrates the difference of φⱼ ∇φᵢ and φᵢ ∇φⱼ dotted with the water mass flux relative to mesh motion, including the pressure subscale. For affine a on a tetrahedron of volume V, the consistent P1 mass matrix gives ∫φⱼ a = V(4ā + aⱼ)/20. The centroid approximation omits V(aⱼ − ā)/20. I added that term before antisymmetrization. Its row sums vanish by partition of unity, so the nodal mass law is unchanged. An independent four-point quadrature on a skew tetrahedron agrees to 2.23 × 10⁻¹⁶, including constant and varying fields.

With the corrected integral and donor transport (integrate), late vertical drag changes from .5515 to .5508 at .10 R and 200 steps. With central transfer (galerkin) it changes from .4726 to .4694. Late B/L with the latter are .210/.387. Taking the material surface speed before crest and geometry repair instead of redistributing tangentially gives .497 vertical and .269/.480 oblique with the original donor. All fail on both references. The quadrature error is real and too small here to account for the force error.

### Finite box

At fixed .10 R, 200 steps and floor depth 4.5 R, increasing the side distance from 3 R to 4.5 R reduces late vertical drag from .551 to .505. Late oblique B/L changes from .257/.469 to .242/.425. Confinement and, in oblique motion, the location of the taper therefore matter. The vertical test has no window shift. No infinite-domain extrapolation follows from this pair.

### Surface motion and opening

Starting from central alone at .10 R and 200 steps, changing the surface motion to material before repair gives .406 late vertical drag. Changing only to E1’s unvented tensile bound instead gives .373. That latter calculation allows pull on previously touching facets down to the vapour-pressure limit, including those connected to the outside. Its mean pressure coefficient is −.269 over 60–70° and −.230 over 70–80° in the late interval. Its last oblique forces are .194/.311. Neither change passes. Unvented tension is a limiting case. No evidence here establishes whether those exterior-connected patches sustain tension in the experiment.

The wider box also reduces late vertical drag with central transport, from .473 to .429. Late B/L becomes .196/.349. Removing donor diffusion and increasing the wall distance thus have separate measurable effects. The residual is still substantial.

### Shallow control

The [circular-entry reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/) gives .10584 N backward and 1.470 N upward. At .0375 R with 160 steps, base gives .09242/1.22056 N and central .09318/1.23324 N. Both pass the original shallow bands including the separate pitch and time comparisons. The original shallow width leaves only .742 R minimum trailing clearance. Halving the taper width at unchanged walls increases the minimum to 1.496 R over the three controls. The fine result .09244/1.22070 N still passes. The nearly identical early forces do not establish that a short wake suffices on a longer trajectory.

### What the pressure and spacing tests isolate

On the original donor, admitting tension even on exposed patches lowers late drag from .5515 to .4472. The compressive and tensile contributions are +.5833 and −.1361. With the connectivity test that releases exposed pulling patches, they are +.5838 and −.0321, giving .5517. The late oblique B/L then returns to .257/.469. In that treatment, pull at polar angles of 60° or more contributes less than .0001 to the vertical test. Under the unvented bound it contributes −.0769. Thus the large sensitivity depends on allowing tension at the exterior. It does not justify applying a pressure subtraction to the unilateral result.

With equal horizontal resolution, halving only the nominal vertical pitch decreases late drag from .5515 to .4637 on donor and .4726 to .3859 on central. Oblique late B/L falls to .237/.438 and .183/.351 respectively. Neither pitch choice satisfies both steep tests. Equal pitch was selected for the earlier shallow test. These results do not support generalizing that choice to a converged late force.

## Additional refinement

At .075 R and 400 steps, the last mesh and time changes lie inside the component refinement bands on both angles. All force comparisons still fail. The base vertical mean is .6760. Late drag is .5315, changing −.0181 from .10 R at 400 and −.00052 from 200 steps at .075 R. The late error against the drops is +.2619 against an allowance of .08. Central gives .6048 mean and .4602 late. At 60° the late base B/L is .2399/.4452, with along-path drag .506 and cross-path lift about .015. Central gives B/L .2036/.3819. The base last pitch changes in B and L are −.0171 and −.0233, and both step changes have magnitude below .00006.

The geometric separation estimate moves farther from the pole as the mesh is refined. Late vertical sector medians range from 58.2–66.9° at .15 R and 200 steps to 68.2–75.3° on the finest run. Its loaded edge is 53.6–56.8°. The leading/trailing geometric edges at 60° are 80.9°/35.2°, compared with 74.2°/28.6° under positive load. The vertical 0–10° pressure coefficient rises from 1.106 at the planned fine setting to 1.515, while the 10–20° value falls from 1.493 to 1.119. Local pressure is less settled than total force. Passing one pair of increment tests cannot establish convergence of a separating sheet.

These tests identify contributions from momentum diffusion, thickness resolution, wall distance and treatment of exposed water. The measurements and available oblique theory do not isolate a unique remaining defect. In particular the unvented calculation has no independent support as a wetting or air-access law. The equation-based flux integration and the other transfer options remain diagnostics. Only the geometric safeguards are retained for ordinary operation.
