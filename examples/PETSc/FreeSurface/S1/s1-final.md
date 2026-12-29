# S1 results for the deformable ball

**The frozen calculation does not establish a soft-ball departure.** The coupled solver reproduced the two rigid controls and passed the short conservation and added-mass checks. Five of twelve frozen trajectories reached 30 ms. Every one of those five still had a nonzero wall load at the last step. Seven stopped earlier. The completed histories show a large numerical energy gain. I would not use this calculation for quantitative exit predictions.

The [plan](s1-plan.md) sets the references and allowances. The [early comparisons](s1-early.md), [methods](s1-methods.md), [attempt table](s1-table.csv), [shot summary](s1-shots.csv), [target scores](s1-comparison.csv), [histories](s1-histories/) and [audit](s1-audit.txt) distinguish original runs S3 from supplemental diagnostics. Measurements and optical estimates come from the R1 transcription of [Belden et al.](https://www.nature.com/articles/ncomms10551) and [the supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s1.pdf#page=18). No coefficient was fitted to a shot.

## Verification before the three launches

The water calculation is shared with L1 through Water.h. Scheme 35 uses midpoint momentum, slip and a spreading wall film. The E1 P1 ball keeps its 12.3 kPa shear modulus and 6 Pa s viscosity. All soft shots start from a 2 mm gap. V2 uses 31.91°. Only the water pitch and step vary. The two water pitches are coarser than the fine L1 comparison.

* The rotating spheroid test reached .4 axial stretch with positive cells. Independent swept integration differed from the uniform state by at most 7.38e−14 of initial local capacity. The still head test reached 6.39e−12 in scaled speed.
* Free vibration gave 60.452 Hz for P1 and 58.723 Hz for Q2, against 58.668 Hz analytically. Computed flooded dipole and quadrupole pressure coefficients at .05 R were .495865 and .329215 against .5 and 1/3. With the full P1 solid and just the quadrupole fluid inertia the computed 46.083 Hz is close to 45.962 Hz with analytical inertia. This separate linear fluid check cannot validate entry and release.
* At 10¹⁴ Pa the constrained stiff tangent gave .113916 N brake and 1.233923 N lift over 10.5 μs. At .04 R and .01 R/U, interpolated W2 horizontal speeds were 52.74946 m/s for the stiff calculation and 52.74874 for L1. Their upward components were 2.28636 and 2.28707 m/s. This checks reproduction. The measured total speed was 50.86 m/s. The two stiff tests retained joint film loading. The nonlinear ball uses a separate implicit film impulse after converging pressure and deformation.
* The first nonlinear trial exhausted 60 iterations with .04931 U mismatch. Its trace shows film activation switching during the implicit solve. Following L1's order for the film step allowed all four 10 m/s vertical balance checks to reach 3.144 ms. The repeated history with constraint work recorded separately matches every other field. See [the audit](s1-audit.txt).

## Frozen outcomes

The largest depth and compression refer to the accepted history only. Depth is the lowest material node below the original plane. Compression is the percentage decrease of vertical span from 2R, which depends on orientation. Each CSV gives centre motion, compression, depth, time, brake and lift in N and direction from upward toward braking. A blank direction denotes zero resultant.

|History|Pitch R|Step μs|End ms|Maximum depth mm|Compression %|Stop|
|---|---:|---:|---:|---:|---:|---|
|[V2](s1-histories/S3_V2-0.125-50.csv)|.125|50|4.350|27.22|22.3|Cone sign|
|[V2](s1-histories/S3_V2-0.125-25.csv)|.125|25|4.800|28.27|23.7|Coupling|
|[V2](s1-histories/S3_V2-0.1-50.csv)|.10|50|5.450|31.97|21.6|Cone sign|
|[V2](s1-histories/S3_V2-0.1-25.csv)|.10|25|5.275|30.03|23.8|Cone sign|
|[A](s1-histories/S3_A-0.125-50.csv)|.125|50|30|14.27|36.1|Loaded|
|[A](s1-histories/S3_A-0.125-25.csv)|.125|25|30|16.50|37.9|Loaded|
|[A](s1-histories/S3_A-0.1-50.csv)|.10|50|30|13.57|37.5|Loaded|
|[A](s1-histories/S3_A-0.1-25.csv)|.10|25|6.075|12.02|21.2|Coupling|
|[B](s1-histories/S3_B-0.125-50.csv)|.125|50|16.650|25.75|17.8|Cone sign|
|[B](s1-histories/S3_B-0.125-25.csv)|.125|25|30|24.50|18.4|Loaded|
|[B](s1-histories/S3_B-0.1-50.csv)|.10|50|30|26.65|17.7|Loaded|
|[B](s1-histories/S3_B-0.1-25.csv)|.10|25|9.975|24.55|18.5|Coupling|

A cone stop means a surface triangle failed the radial orientation test during an attempted step. The three coupling stops had terminal residuals .0003112 U for V2, 1.106e−6 U for A and 3.964e−6 U for B. None determines subsequent motion.

* **V2.** All four stop before the 16–28 ms position fit. Neither the horizontal target .475 [.439,.517] nor the vertical target .573 [.533,.650] has a computed frozen comparison.
* **A.** The bottom returned above the plane at 18.01–19.87 ms in three runs. All three kept a continuous load over 29.60–29.65 ms through the cutoff. The required unloaded gap never occurred, so the departure ratios .825 ±.040 and .700 ±.040 remain unscored.
* **B.** The two completed runs passed the plane at 22.48 and 23.69 ms. Loaded spans already reached 29.700 and 29.675 ms respectively, exceeding the 13–17 ms band even as lower bounds. Time to 99% of absolute impulse within these records was 25.95 and 28.75 ms. No final duration is established. The other histories are censored at their numerical stops.

### How the force changes during entry

At .125 R and 25 μs both A and B have complete frozen records. The table samples every 5 ms from launch. Angles above 90° in these samples indicate downward lift. Negative depth indicates clearance. Negative compression means the vertical span exceeds the reference diameter. The deformation and force values are computed at the indicated step, with the force averaged over that step.

|Time ms|A depth mm|A compression %|A angle °|B depth mm|B compression %|B angle °|
|---:|---:|---:|---:|---:|---:|---:|
|5|11.52|14.2|13.8|17.73|11.3|22.2|
|10|6.70|35.6|39.0|23.99|4.1|36.5|
|15|15.98|−30.2|57.3|17.36|−20.9|81.2|
|20|−.37|−3.9|130.7|8.69|−19.3|162.4|
|25|−4.21|−25.7|156.2|−2.04|−9.2|179.8|
|30|−8.09|−14.0|174.8|−5.41|−7.5|161.9|

## Energy and impulse

Across all twelve frozen histories the largest scaled water volume error was 2.88e−12 or less. Neither water momentum component exceeded 2.37e−13 in residual. The largest combined energy residual was below 1.90e−11 in ρR³U². Material J stayed above .6689 over accepted endpoints. The sampled maximum velocity mismatch was below 1e−6 U.

The balance includes large terms of opposite sign. Negative projection loss means the impulse update delivered more kinetic energy to the water than the ball supplied after accounting for deformation. Mixing partly offsets that gain. The following totals in joules use the complete 30 ms frozen records. Initial kinetic energy was 9.089 J in A and 5.924 J in B.

|Case|Pitch R|Step μs|Net projection loss|Mixing loss|Combined gain|
|---|---:|---:|---:|---:|---:|
|A|.125|50|−42.960|39.319|3.640|
|A|.125|25|−56.948|51.305|5.643|
|A|.10|50|−44.797|41.662|3.135|
|B|.125|25|−49.201|42.753|6.448|
|B|.10|50|−36.393|33.355|3.038|

The gain was already present at the first saved step after bottom return in all five cases. In B at .125 R and 25 μs the cumulative projection and mixing terms then stood at −31.946 and 26.709 J. Over the whole run the largest one-step net gain was only .0394 J. Thus the endpoint discrepancy accumulates over many steps. The projection is the source term in this accounting. The data do not isolate its mechanism or establish why the load persists. Neither a smaller conservation residual nor an extrapolation from the saved exit-plane crossing would resolve this problem.

The final lifts in B were −.610 N at .10 R and 50 μs and −4.234 N at .125 R and 25 μs. Pressure contributed −.404 and −3.492 N respectively, with the remaining −.206 and −.742 N from the wall film. The bottom was already 15.43 and 5.41 mm clear of the original plane. Both load components matter in these records. The measurements give no separate wall-film force to compare with this decomposition.

## What the separate continuations establish

The [original table](s1-frozen.csv) was saved before the [continuation tests](s1-recovery.md). These diagnostics kept launch, material, water coefficients, scheme, pitches, time steps and residual limits fixed. They change how the solver handles numerical stops. They are excluded from the frozen scores.

**S5.** Searching all triangles at a cone sign failure and allowing more iterations reproduced every common field of all twelve accepted S3 histories up to their earlier endpoints. No accepted step required the extra iterations. No sampled ray showed multiple distinct intersections on accepted predictions. Six cases reached 30 ms. The additional [B run at .125 R and 50 μs](s1-histories/S5_B-0.125-50.csv) stayed loaded for 29.70 ms. Four runs stopped on coupling mismatch. Both .10 R V2 runs stopped at 5.50 ms when the corrected volume of dual 990 would cease to be positive.

**S6.** The next check moved interior radial cuts, counting the full swept volume without resetting water. In a prescribed test at .15 axial stretch the grid needed 104 corrections, kept a minimum capacity ratio .0001885, gave a maximum uniform-state error 1.85e−13 or less and returned with zero measured drift. The oblique, .08 R W2 and short balance controls passed again. The two V2 reruns reproduced all 110 and 220 steps of their respective S5 histories.

* [50 μs](s1-histories/S6_V2-0.1-50.csv) stopped at 5.60 ms after one correction. The next step's mismatch was 8.10e−5 U.
* [25 μs](s1-histories/S6_V2-0.1-25.csv) reached 30 ms after 17 corrections. The deepest point was 32.69 mm below the plane, maximum vertical compression was 29.4%, minimum J was .633 and minimum capacity ratio was .000223. The bottom returned at 14.43 ms. The load persisted for 29.85 ms. Combined energy residual stayed below 7.65e−11 in scaled units. Projection and mixing losses of −65.611 and +65.168 J left a .443 J gain.
* In 62 steps of the longer run, some sampled rays had multiple intersections, up to .215 R apart. The grid used the outer envelope. It cannot represent water under a fold. The high compression test verifies volume transport on a prescribed smooth shape. It leaves this geometric ambiguity unresolved.

Only this last supplemental run covered the V2 optical interval. A straight line through 25 centre positions, 16–28 ms after ballistic tangency, gave 10.084 m/s horizontally and 4.158 m/s upward. An independent calculation on the exported SI positions reproduced both ratios. The horizontal ratio **.5572** exceeds the optical range .439–.517. The upward ratio **.3690** falls below .533–.650. This is a trajectory fit during continued wall loading. A second step size did not reach the fit interval.

## Audit and decision

The [attempt table](s1-table.csv) contains 71 attempts including controls, repeats, failures and supplemental runs. Of those, 53 completed their own prescribed integration or test. The [audit](s1-audit.txt) checks accepted histories, including partial ones, against the saved impulses, angles and extrema. The first two dry launches used a wrong relative input path. Both were repeated successfully. Those two failures and the brief tangent test finished without a placement sample. Across 2,516 samples on domains 4–7, the observed CPU always matched the requested CPU. The monitor recorded 29,057,436 local and 2,515 remote anonymous page observations. S3 median CPU use was .9975 core per run with median throughput 5.92 steps/s. All eight C++ files in the style check passed. See the [procedure](s1-reproduce.md) and [restart record](s1-status.md).

The decisive obstacles to a prediction are the observed numerical work, the persistent load and the missing trajectories. I would first test power transfer on prescribed moving walls, separating pressure from film impulses, and check geometric accuracy against a surface representation that can resolve overhangs. A converged dry gap and a controlled work error are needed before interpreting a change in the shot ratios. The available results cannot distinguish a defect in the coupling from limitations of the provisional water model or spatial resolution.
