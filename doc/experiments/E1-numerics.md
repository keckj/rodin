# Which numerical changes survive independent tests?

**Vertical spacing changes how much water loads the upper front.** That contribution is reproducible. Even the most favourable computed horizontal exits exceed the published values for W2 and W4. The water forces during shallow entry improve with equal horizontal and vertical pitch, while the much deeper ricochets are sensitive to mesh motion, confinement and the definition of entry.

[Predeclared force comparison](E1-plan.md) · [Water model and tests](E1-methods.md) · [Additional rules and tests](E1-extension.md) · [Frozen choices](E1-frozen.md) · [All runs](e1/e1-table.csv)

## How uncertain are the free shots?

I used the outer range of completed slip calculations with the same incident motion and exit definition. This includes duplicate controls to show reproducibility, different pitch ratios, time steps, repair, pressure, transport, outlet and walls. It excludes shear, spin, changes in the physical surface tension and viscosity, opening tractions and imposed paths. Lower and upper limits are observed sensitivities. They cannot bound the exact solution and carry no statistical coverage. Failed trajectories supply no exit velocity. The [full interval table](e1/e1-uncertainty.csv) identifies the endpoints.

|Excess in horizontal exit speed, m/s|D1 grid and step|Plus layers, equal pitches, tangential repair and walls|All numerical cases|
|---|---:|---:|---:|
|W2|+2.911 to +3.050|+2.418 to +4.205|+2.418 to +4.205|
|W4|+6.921 to +7.455|+5.040 to +9.587|+2.791 to +9.587|

At the D1 coarse step on W4, moving the side and bottom to 4.5 R increases the excess to +8.121 m/s. Restricting quality repair to tangents increases braking by 2.127 m/s in velocity units at that step and by 1.216 at half step. On the finer grid the gain is 2.168. Halving the vertical pitch alone loses 1.222 on W2. W4 at that setting failed the surface moment check at .870 ms. Its half-step repeat lost 2.530 against the corresponding control. Thus the original spans of .139 and .534 m/s measure only a small part of the sensitivity. The wall cases are inside the broader layer and repair interval.

### Confirming the predicted effect on the front

The [prediction](E1-layer.md) preceded the equal-pitch tests. At each horizontal pitch h and step I replaced the near-field vertical pitch h/2 by h. Here B is positive braking impulse. Each entry is ΔB/m in m/s, equivalent to the reduction in exit horizontal speed. The fine-layer depth parameter and 3 R walls are unchanged. The grid generator grades the vertical pitch below that layer.

|Shot|Coarse|Coarse, half step|Fine|Fine, half step|Remaining excess on fine, half step|
|---|---:|---:|---:|---:|---:|
|W2|+.565|+.421|+.439|+.385|+2.549|
|W4|+1.339|+1.107|+1.103|+1.009|+5.912|

On the last pair, lift changes by +.046 and −.030 mN s, and the maximum bottom penetration falls by .0128 and .0112 R. The greatest height of an active witness rises by .267 and .343 mm. The brake contributed by forward contacts above still water increases by .755 and 3.176 mN s, while the total brake increases by .538 and 1.410 mN s. Thus part of the gain is offset by redistribution elsewhere. See the [matched changes](e1/e1-pairs.csv). All eight angle errors stay within .30°.

This is the only original grid change that beats the original four-run spans on both shots, follows the predicted direction at every matched refinement and also improves both prescribed forces. The larger numerical intervals exceed these gains. Coarsening vertically changes the aspect ratio and the number of cells resolving the contact. The test isolates that choice within Rodin. It does not show which loaded front the real water has, or how much bias survives convergence.

## Prescribed water forces

The reference means are B/T = .10584 N and L/T = 1.470 N. The [derivation and baseline](E1-methods.md) give the approximation and its limitations. The numbers below are computed mean brake and lift in N over 10.5 μs. The same .30 R layer is used in each column. The side stays at 2.25 R. A dash means the case was outside that series.

|h/R|Steps|h/2 vertically, 2.25 R floor|Equal pitch, 2.25 R floor|Equal pitch, 4.5 R floor|
|---|---:|---:|---:|---:|
|.075|20|.07913 / 1.1583|.09234 / 1.3245|.09235 / 1.3245|
|.050|20|.07939 / 1.0888|.08645 / 1.1691|—|
|.050|40|.08399 / 1.1185|.09271 / 1.2063|.09268 / 1.2071|
|.0375|20|.07268 / 1.0554|.07709 / 1.1096|—|
|.0375|40|.07886 / 1.0859|.08388 / 1.1487|.08375 / 1.1481|
|.050|80|.08651 / 1.1526|.09591 / 1.2758|—|
|.0375|80|.08186 / 1.1067|.08782 / 1.1791|.08739 / 1.1756|
|.050|160|—|.10368 / 1.3354|.10361 / 1.3356|
|.0375|160|—|.09261 / 1.2173|.09242 / 1.2206|

At .0375 R and 80 steps, the equal-pitch shallow box clears the component bands with errors −17.02% and −19.79%. With the lower floor the lift error is −20.0245%, narrowly outside. I therefore added one time refinement at the last two pitches for both floors. Both pass at 160 steps. On the lower floor the final errors are −12.68% and −16.97%. The last pitch change amounts to 10.58% and 7.83% of the analytical forces, and the last time-step change to 4.75% and 3.06%. Both pairs satisfy the predeclared 15% and 10% limits. The final shallow-box errors are −12.50% and −17.19%. Both separate refinement checks there pass too. The substantial shift with refinement cautions against giving these forces more precision than the allowances.

The unmodified h/2 calculation is low in both components, including at 80 steps. The small-slope reference checks early contact before there is a receding edge. A pass cannot validate spray, moving-window replacement or deep entry.

## Numerical changes in Rodin

All options are local to the example. The signed volume, gap, surface intersection, momentum, energy and moment checks remain active. Each candidate uses the original h/2 mesh for matched comparisons. I kept all failed prefixes.

* **Less diffusive transport** (`smooth`). Average the incident P1 velocity gradients at each endpoint with volume weights. Compare their trapezoidal line integral on the edge with the incoming jump. Multiply the midpoint diffusion weight by the square of the norm of the mismatch divided by the jump norm, clipping the ratio at one and using zero for zero jump. This removes diffusion on affine data. Equal weights on the two orientations exchange opposite impulses. Nonnegative coefficients preserve the midpoint energy inequality. The mass flux still uses the achieved mesh motion. The initial `midpoint`, `recover` and `central` controls separate the step scheme, linear ratio and zero diffusion.
* **Surface repair** (`interface`). For every quality correction at a free vertex recompute the incident area vector from the current triangles. Project the direction into the allowed wall degrees of freedom and perpendicular to that normal. Freeze the vertex if no normal remains. Also remove the normal component from crest rounding. This preserves the local volume to first order in each correction. Curvature, finite motion, contact, backtracking and the final moment solve can still displace the surface. The earlier `repair` and `tangent` controls isolate the two operations.
* **Front refinement** (`focus`). In radius units let z be the centre height clipped to [0,1]. Centre the finer columns at the moving midpoint between the pole and the forward intersection with still water, x₀ = x_c + √(1−z²)/2. For offset d from x₀, shift the target column by −d(1−(d/1.5)²)₊²/2. Target streamwise spacing halves at the centre, joins the original spacing smoothly and stays positive. The water mesh relaxes towards those targets with fixed connectivity. Overturning jets and a moving pressure maximum can depart from that geometric estimate.
* **Combined trial** (`combined`). Apply all three changes together. A favourable free exit in this run cannot establish which change helped.

|Prescribed mean brake / lift, N|.075 R, 20 steps|.050 R, 20 steps|.050 R, 40 steps|
|---|---:|---:|---:|
|Control|.07913 / 1.1583|.07939 / 1.0888|.08399 / 1.1185|
|Less diffusion|.07863 / 1.1494|.07830 / 1.0753|.08263 / 1.1070|
|Surface repair|.07913 / 1.1583|.07939 / 1.0888|.08399 / 1.1185|
|Front refinement|.08591 / 1.1870|.07455 / 1.0849|.08041 / 1.1198|
|Combined|.08463 / 1.1557|.07340 / 1.0520|.07971 / 1.0891|

Only front refinement clears both component bands at .075 R. Its horizontal improvement reverses at .050 R. Less diffusion reduces the mixing loss on coarse W2 from .243 to .161 J and on W4 from .497 to .331 J. It reduces both prescribed forces and also the brake on both free shots. Preserving tangents gives identical shallow forces at the precision shown. I did not adopt any of these options for the frozen runs.

Here are changes in B/m in m/s at the D1 coarse time step. The three horizontal pitches are .15, .125 and .10 R on W2 and .1875, .15625 and .125 R on W4. I added the middle pitch after two failures on fine W2. Each column uses the unaltered control on that mesh. See [the full comparisons](e1/e1-trials.csv) for the corresponding forces, mixing and conservation checks.

|Change|W2 coarse|W2 middle|W2 fine|W4 coarse|W4 middle|W4 fine|
|---|---:|---:|---:|---:|---:|---:|
|Less diffusion|−.523|−.397|failed|−1.303|−1.189|−1.016|
|Surface repair|+.272|+.285|+.310|+2.680|+2.445|+2.440|
|Front refinement|+.304|+.338|+.265|+1.216|+1.235|+1.403|
|Combined|+.314|+.221|failed|+3.431|+4.490|+3.303|

Less diffusion removes 1.75 and 2.60 mN s of forward brake above water on the two coarse runs. The three surface repair calculations on W4 add 5.01, 4.34 and 3.68 mN s there while reducing total lift by .308, .217 and .147 mN s. The W2 fine run with less diffusion stopped at .970 ms on a surface moment residual. Its combined run inverted at .505 ms. For the completed controls, single changes and combination in these tests and their prescribed comparisons, the largest volume residual after window exchange was below 4.8 × 10⁻¹⁷ m³. The maximum scaled nodal mass residual was below 5 × 10⁻¹² and integrated cut loads agreed with the body ledger within 5.6 × 10⁻¹⁷ N s. These checks cover conservation at accepted endpoints. They do not address truncation error or loss of resolved kinetic energy.

## Full immersion and return are different observations

[Soliman, Reid and Johnson (1976)](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/ricochet_johnson3.pdf) discuss the classical estimate at total immersion and the effect of weight. Their experiments used several projectile sizes and nominal angle setting to about .25°. The critical angle rises towards a high-speed limit. See also [Johnson's review](https://www3.eng.cam.ac.uk/~hemh1/dambusters/ricochet_johnson2.pdf). For density ratio 7.78 the empirical scale 18°/√7.78 is 6.453°. Its value at the exact 7 mm diameter and 57.7 m/s was not measured by this formula. The two nearby launches in [Lyu et al., §§3.1–3.3](https://html.rhhz.net/jmsa/html/20210410.htm) give a very late exit at 5.89° and continuing entry at 6.01°. Their speeds and launch uncertainties differ. The separate still-level pressure calculation supplied for E1 gives 6.60° using full immersion.

The [predeclared comparison](E1-extension.md) tests first passage. The sphere must descend with its top under the still plane for another 100 μs, with more than R of bottom clearance. The lower endpoint must return completely above that plane. I started at 5.5° and 8°. Both bounced. I extended in steps of half the original interval, then halved around the transition, evaluating some intermediate angles concurrently. The sweep used 57.7 m/s, zero imposed shear and spin, 3 R side and 4.5 R bottom. See [the angular records](e1/e1-angles.csv).

|Pitch h/R|Vertical pitch|Step μs|Highest return before full entry|Lowest full entry|
|---|---:|---:|---:|---:|
|.1875|h/2|1.50|8.000°|8.625°|
|.2500|h|1.50|8.93750°|9.09375°|
|.1875|h|1.50|8.46875°|8.62500°|
|.1875|h|.75|8.31250°|8.46875°|
|.1500|h|1.50|8.15625°|8.46875°|

The .1875 R equal-pitch bracket exceeds the estimate by 2.015–2.172°, outside the ±.50° comparison allowance. Changing only the step moves the bracket by its width. The pitch effect is larger. In the .15 R series the 8.3125° and 8.625° tests inverted before scoring, so the interval is wider. The resolved points are monotone in this initial comparison. On .1875 R at 1.50 μs the lower shot at 8.46875° reaches 1.990 R bottom depth then returns at 17.95 m/s. At 8.625° the top is only .015 R under water after the extra frame and the descent rate is .362 m/s.

![Ranges of horizontal error and return trajectories for the angular comparison](e1/e1-overview.svg)

With the same mesh and physics, removing the immersion stop reproduces the initial history. The 8.625° case reaches 2.021 R bottom depth and exits at 5.92 ms with 18.61 m/s. At 8.78125° the sphere also exits, at 5.69 ms. The two higher cases at 8.9375° and 9.25° fail by inversion. At .75 μs the 8.625° shot returns at 6.90 ms while 8.46875° and 8.9375° invert at 10.653 and 1.796 ms respectively. The figure shows the first 7 ms only. On the .25 R grid the 9.09375° and 9.25° cases return after full immersion too. The 9.5625° and higher apparent exits in the extended coarse sweep are contaminated by the outgoing layer working within one radius in x. Keep them out of any return bracket.

### Keeping the mesh usable as the sphere descends

W7 starts at 56.78 m/s and 10.23°. The previous 3 R floor leaves just R at full immersion. I moved it to 4.5 R independently of the side wall and added separate entry and continuation modes. The original h/2 mesh still inverted at 1.026 ms with a 1.5 μs step. At .75 μs it reached the full entry event. Equal pitches reached the event at 1.092 and 1.08975 ms with respective depths 2.110 and 2.120 R and velocities −3.55 and −3.84 m/s. At 3 μs it failed. With the stop removed the frozen calculation failed at 1.131 ms. It is unsafe to extrapolate from this result alone.

A failed trial displacement can be backed up towards a vertex position that the advancing sphere now occupies. The `carry` option in Motion.cpp instead gives the fallback mesh the rigid displacement up to 1.5 R from the old centre, tapering it to zero at 2.5 R with a cubic and respecting the fixed coordinates. It also checks for inversion again after projection. This gets W7 on the original h/2 grid through the event at 1.0875 ms and 1.5 μs, with no change in the short prescribed forces. The `graded` combination with front refinement also reaches entry, while surface repair with this fallback still fails. Carrying mesh vertices for too long can bring the outgoing layer too close to the sphere. In the equal-pitch carried run the nearest tapered vertex at step 791 is .513 R **ahead** of the centre. Discard any apparent change of regime there.

I then tested a way to let the mesh move along a steep front. On the symmetry plane with surface normal n, t = (n_z,0,−nₓ) is the increasing arc tangent. In a frame translating at the horizontal body speed U, projection of the horizontal mesh drift u−U gives just n_z(u−U) along t. At vertical contact it stalls and on overturning it reverses. The `arc` option adds (1−n_z)(u−U)t. Off the symmetry plane the unnormalised tangent vanishes continuously for a lateral normal. This changes parametrization without adding normal velocity. The `arcCarry` trial also uses the moving fallback. The [continuation records](e1/e1-continued.csv) include the minimum streamwise clearance of the tapered vertices, the first fully immersed sample and the first subsequent upward velocity.

At h/2 vertical spacing, arc and arc with carry both give .07914 / 1.1587 N at .075 R and .08396 / 1.1183 N at .050 R with 40 steps. On the equal grid with the lower floor the numbers are .09232 / 1.3253 and .09267 / 1.2071 N respectively. At the second pitch the changes are slightly adverse. Both options on the original W2 and W4 coarse control increase B/m by only .092 and .082 m/s. This change addresses mesh motion during deep entry. It has no demonstrated advantage for the braking problem.

On W7 with h = .25 R, 1.5 μs and 3 R sides, the control fails at 1.3935 ms. The meridional option alone now follows the entire trajectory. It reaches 2.737 R bottom depth, with a minimum 1.498 R streamwise separation from the taper. It **returns** at 17.169 ms with 4.982 m/s and 13.84°. This disagrees with [the direct entry and collapsing cavity in Lyu et al., Fig. 5](https://html.rhhz.net/jmsa/html/20210410.htm). No cavity seal is possible with this connected water surface. The smaller step fails at 1.835 ms during a window shift, with an inversion near the floor. Reducing the pitch gives further inversions. A complete run here is evidence of improved robustness on a particular grid, with no evidence of convergence.

### Can Rodin follow deep descent without a failure?

Yes, on a specified domain and mesh. I doubled the floor depth to 9 R and kept the same 3.5 R bottom-depth target, leaving 5.5 R between the sphere and the floor there. This comparison uses `arc` after the frozen study. It preserves all the acceptance tests. It is exploratory. The corresponding 2.25 R side reference with equal pitches gives .09233 / 1.32537 N at .075 R with 20 steps and .09267 / 1.20709 N at .050 R with 40 steps.

On W7 with 4.5 R sides, .25 R pitch and 1.5 μs step the solver reaches 3.5 R in 4.950 ms at −.645 m/s vertical velocity. At .75 μs the same depth takes 3.577 ms at −1.925 m/s. The taper stays at least 3.02 R behind the centre in both runs. These are completed descents past full entry. The large change with time step rules out a precise prediction. With 3 R sides **both** steps give returns, at 16.27 and 26.08 ms. Both .1875 R steps fail on each width, by moment residual, inversion or surface intersection. The new mesh motion and extra room permit deeper entry without a general cure for pinching.

With 3 R sides the additional 57.7 m/s sweep has **no monotone threshold** for descent to 3.5 R. At 10.34375° the solver gives an exit at 19.83 ms. At 10.5° it reaches 3.5 R descending at .836 m/s. At 11.125° the maximum penetration is 3.467 R followed by a return at 26.68 ms. These three points have clear separation from the outgoing layer. The difference between the deepest return and the cutoff is about one eighth of a pitch. With the shallower floor, the 11.125° test on the same .25 R grid also returns. At higher angles there are mesh failures.

On 4.5 R sides I subdivided the 9.25–10.5° interval in three rounds, then bisected both intervals next to a failed midpoint. At 9.875° the sphere exits at 18.22 ms. At 10.109375° it reaches 3.5 R descending at .582 m/s. At 9.953125° the calculation inverts on the way up. The 10.03125° case stopped at 3.482 R on a window surface intersection. The unresolved width is .234375°. Neither these failed advances nor higher-angle failures count as entry. The larger tank changes the late outcomes strongly. Crossing a finite depth does not establish permanent non-return. In particular, identifying first immersion with loss of ricochet would conceal a major source of error.

## Repeating the measured launches

The [freeze](E1-frozen.md) predates the runs. In particular, the later motion diagnostics play no part in this table. The D1 half step is .75 μs on W1, 1.25 μs on W2 and 1.5 μs on the rest. The equal pitches are .09375, .15 and .1875 R respectively. All steel results use the first upward crossing by the sphere bottom. Exit speeds below are magnitudes. The last column compares **horizontal components**.

|Shot|Reported speed / angle|Computed speed / angle|Computed time ms|Computed B / L mN s|Excess m/s|
|---|---:|---:|---:|---:|---:|
|W1|56.81 / .94°|57.40 / 1.05°|1.447|1.653 / 2.981|+.585|
|W2|50.86 / 2.68°|53.36 / 2.46°|1.775|7.036 / 6.921|+2.509|
|W3|47.42 / 3.26°|49.72 / 3.44°|1.960|12.439 / 9.473|+2.291|
|W4|38.75 / 4.32°|44.76 / 4.23°|2.239|16.589 / 10.897|+5.998|
|W5|6.22 / 5.57°|38.97 / 5.59°|2.729|26.246 / 13.635|+32.596|
|W6|no bounce|38.10 / 5.71°|2.808|27.181 / 13.774|—|
|W7|direct entry|immersed|1.092 to criterion|21.481 / 9.140 to criterion|—|

[Steel data](e1/e1-frozen.csv). All five angle errors for observed rebounds remain below .30°, while all five speeds miss the D1 allowance of the larger of .5 m/s and 10% of the observed speed loss. In W5 the reported 46 ms cavity episode is absent. In W6 the solver predicts a skip. A local change of camera frame cannot reconcile that difference in regime. For W1–4, see [the measurements and limitations](E1-measurement.md).

On the frozen floor, halving the step again raises horizontal exit speed by .128 m/s on W2 and .024 m/s on W4. At fixed frozen step, changing h to .10 R and .125 R respectively changes it by +.061 and −.012 m/s. W4 maximum penetration nevertheless increases from .698 to .746 R. The large excess persists under both separate refinements. Mesh shape and treatment of the surface remain larger sources of variation.

### Soft sphere

Q10 already used equal near-field pitches. The nominal soft repeats keep the finite element material model, gap, zero imposed spin, slip and fixed tank. The steel moving-window changes do not enter these runs. I used the branch's standard iteration ceilings and the same N4 mesh generator. The Q10 study allowed more iterations. All three reached 30 ms with no retry. I used the V2 and A optical readings and B timing estimate documented in Q10 from [Belden et al.](https://www.nature.com/articles/ncomms10551) and [the supplement, p. 18](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s1.pdf#page=18).

|Observable|Reading or estimate|Rodin, this series|Earlier Q10 N4|
|---|---:|---:|---:|
|V2 tangential ratio, 16–28 ms|.475 (.439–.517)|.572|.572|
|V2 upward ratio, 16–28 ms|.573 (.533–.650)|.522|.523|
|A tangential ratio at departure|.825 ± .040|.883|.883|
|A upward ratio at departure|.700 ± .040|.677|.677|
|B full contact, ms|15 ± 2|18.00|17.90|
|B time to 99% impulse, ms|unknown|15.40|15.40|

[Soft data](e1/e1-soft.csv). The position fit after ballistic tangency gives V2 11.904 m/s at 29.61° against 10.749 m/s at 36.89°. A departs at 14.214 m/s and 12.10°. B has no reported exit components. Using time to 99% of absolute normal impulse as the span would hide its timing error. The launch assumptions behind the soft ratios matter. These repeats support a nominal tangential discrepancy on V2 and A. They provide no evidence for a unique mechanism common to soft rubber and bare steel.
