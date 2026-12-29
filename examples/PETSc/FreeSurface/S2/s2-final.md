# S2 results for pressure work and separation

**The corrected pressure step passes the controlled energy tests. None of the four film rules passes the measured force references.** Two rules let go during controlled deceleration. Both substantially overpredict late vertical force. No condition qualifies for the twelve soft launches. I kept all four results and made no selection by shot agreement.

Read the [plan](s2-plan.md), [first diagnosis](s2-early.md), [equations](s2-methods.md), [attempt table](s2-table.csv), [pass decisions](s2-gates.csv), [histories](s2-history/), [audit](s2-audit.txt), [replay procedure](s2-reproduce.md) and [restart record](s2-status.md). The measured and theoretical values below come from the references transcribed by L1 and V1. S2 outputs are computed.

## What supplied the energy

The pressure solve constrains volume using a clipped partial-face flux. The original force uses full faces. Their product with pressure does not give the kinetic work of the applied impulse. The defect already occurs on a prescribed rigid wall, at fixed mass, before transport or attachment.

* At the first oblique translation step the wall supplies .00014868 and the fluid gains .00221065 in ρR³U². The frame term is −.00871206, cancelling more than the positive mobility term. The pressure impulse is identical for donor and midpoint momentum, both with and without film.
* On rigid oscillation with pressure alone the water gains .39954 beyond the work supplied by the wall. The two large adverse terms integrate to −.68899 from the frame and −.17455 from the fluid part of the carrier. With donor momentum the gain persists at .60176. The effect of subsequent transport on the next pressure solve matters.
* On the prescribed spheroid with fixed centre the old pressure-only step also gains up to .000523. Here the fluid trace and motion of the grid matter. The separate film solve passes its positive mass norm check. An adjustment of the gravitational work convention is needed for free recoil. The prescribed examples have no such term.

The [power identity](s2-early.md) gives the sign and size of each contribution. These observations locate an energy source in the common water operator. The original S1 records do not contain the fields needed to apportion the entire 36–66 J retrospectively.

S2 uses a pressure mobility that bounds the kinetic response, a transpose pair for impulse and velocity, compressive bulk pressure, a separate conservative volume remap and donor momentum. This changes the approximation to the free boundary as well as fixing the work inequality. It is not possible to assign a force change to the energy correction alone. The bulk pressure no longer carries the 99 kPa allowance. The layer can still carry tension in two of the four tests.

## Controlled refinement

Each entry is a sum of absolute step losses in ρR³U². For projection the pressure and film contributions are made absolute separately. The table uses the 99 kPa film with both stages active. The joint refinement takes (h/R, Δt U/R) from (.125, .01) to (.0625, .005). The isolated stages and the other film laws are in [all 44 comparisons](s2-energy.csv). Both gross losses decrease for every active comparison. The pressure-supported rule with pressure disabled has exactly zero load.

|Motion|Projection coarse|Projection fine|Mixing coarse|Mixing fine|
|---|---:|---:|---:|---:|
|Translation|.11947|.07475|.32207|.22988|
|Oscillation|.02009|.00911|.06406|.05070|
|Spheroid|.00454|.00189|.00970|.00789|
|Long rigid sweep|.06979|.03858|.69125|.42612|
|Free recoil|.10104|.06781|.12740|.10456|

The independent step check at .125 R is less favourable. In translation halving only the step takes projection to .10372 but mixing to .33757. In oscillation mixing rises to .06574 and in stretch to .00980. Donor remapping remains dissipative. The observed joint trend gives no separate time-convergence result. The horizontal control had zero impulse. The unchanged hydrostatic head check reached 6.39e−12 in scaled speed and 1.35e−13 or less in mass residual.

### Coupled nonlinear solid

The [twelve short balance controls](s2-balance.csv) use the S1 N4 hyperelastic ball at 10 m/s vertically for 3.144 ms. They test the pressure and film impulses against the responding wall. They have no Belden shot conditions. The largest adjustment from trial to accepted pressure work is 4.04e−9 scaled per step. On accepted motion the smallest pressure and film losses are 9.40e−5 and 1.80e−6, both positive. The largest combined energy residual is 1.13e−12 or less. All twelve met the coupling tolerances. The element determinant stayed above .890 and the minimum dual capacity ratio above .454.

Each row below halves the indicated pitch and takes 50 to 25 μs. The units are the same as in the prescribed test.

|Law|Initial h/R|Projection coarse|Projection fine|Mixing coarse|Mixing fine|
|---|---:|---:|---:|---:|---:|
|No net tension|.125|.15358|.11411|.26769|.22622|
|No net tension|.10|.14481|.10748|.24779|.20665|
|Pressure supported|.125|.14879|.11252|.26505|.22481|
|Pressure supported|.10|.14050|.10626|.24773|.20643|

Both losses fell in each matched halving. On the original crossed settings, going from .125 R at 50 μs to .10 R at 25 μs **increased** mixing from .26769 to .27254 for no net tension. Pressure-supported mixing fell from .26505 to .26310. At both fixed steps a smaller pitch reduced mixing. At either fixed pitch a shorter step increased it. The decrease depends on the refinement path.

## When does the load vanish?

The release test uses the sum of magnitudes at individual wall supports. No cancellation of opposing forces can satisfy it. Times here are tU/R. The initially intersected sphere withdrawn immediately from a flat pool never seeds film. All four cases have zero force throughout that test. The additional test holds the sphere fixed for .1 before withdrawal. The decelerating sphere enters from tangency, reverses at 1 and clears the plane at 2. At 2.6 its bottom is .78 R above the original level.

|Film law|Last load after initial hold, fine|Last load on deceleration, coarse|Last load on deceleration, fine|Release test|
|---|---:|---:|---:|---|
|Unlimited tensile impulse|≥2.1|≥2.6|≥2.6|Fail|
|99 kPa net pressure deficit|None|≥2.6|≥2.6|Fail|
|No net tension|None|.530|.405|Pass|
|Positive pressure required and no net tension|None|.490|.385|Pass|

The [release records](s2-release.csv) show the two tensile laws give the same late deceleration result. The fine terminal impulse magnitude there is .000363 against the 1e−10 cutoff. In the fine case the initial hold attaches an area of 2.37144 R² in all but the pressure-supported test. That rule never seeds film here. In the prewetted sudden withdrawal the 99 kPa bound releases the initial layer and the unlimited rule retains a small load. The two passing rules lose load while the ball is still entering during deceleration. This check can reject persistent loading. It does not show that the computed instant of detachment is right.

V1's physics review notes that [Lyu, Yun and Wei](https://doi.org/10.1007/s11804-021-00236-9) show a splash or curtain without a wall pressure measurement. [Duez et al.](https://arxiv.org/pdf/cond-mat/0701093) discuss the dependence of entrainment on wetting. Neither supplies the contact angle or sealed area in these calculations. The pressure-supported option is an idealization of immediate ventilation at zero gauge pressure. The other zero-tension option can keep a previously attached layer so long as the combined traction is compressive. Neither infers a wetting parameter from the shots.

## Which forces survive?

All four pass the early oblique theory test including the separate pitch and step changes. All four pass the 4 m/s peak level. **All four fail the late 4 m/s mean and the 6 m/s independent drop comparison.** The wide results below use minimum radius 8 R, .05 R pitch and 400 steps for the vertical experiments. The 10.5 μs oblique result uses .025 R, 80 steps and 3 R. See [all 52 cases including the 4 R shell and transfer](s2-forces.csv).

|Law|Brake N|Lift N|4 m/s peak|4 m/s late|6 m/s mean|6 m/s last fifth|
|---|---:|---:|---:|---:|---:|---:|
|Theory or measured reference|.10584|1.470|1.05|.26707|.54226|.26964|
|Unlimited|.11551|1.23243|1.06093|.43900|.61922|.40079|
|99 kPa|.11551|1.23243|1.06093|.43900|.61922|.40079|
|No net tension|.11513|1.23390|1.06101|.49264|.65670|.44808|
|Pressure supported|.10657|1.21494|1.10818|.49293|.65555|.44831|

The [individual tolerances](s2-criteria.csv) separate error against measurement from sensitivity to resolution. All tested pitch and step changes meet their limits. At 6 m/s on the wide mesh the tensile cases pass the mean and first three fifths but miss the fourth and fifth. Both releasing cases also miss the third fifth and the mean. All four lateral means pass. For the late 4 m/s mean, even the largest pitch change (.01815) is small compared with the smallest discrepancy from measurement (.17194).

The [Antolik et al.](https://doi.org/10.1017/jfm.2023.820) limits are .33383 on the late 4 m/s mean and .34964 in the final 6 m/s bin. Even the tensile controls exceed both. The large-domain 4 m/s signed steep normal impulse goes from −.06799 on the tensile cases to +.10839 and +.10658 on the other two. The force data measure a total load. They cannot establish its spatial decomposition. At the .04 R/.01 steel resolution in 4 R, all four late means still miss (.43216, .43216, .47527 and .47539). V1 found a transfer failure for L1 as well.

## Steel comparison for L1

**W2 and W4 return faster and earlier. W4 loses its former speed pass.** Both corrected W2 speeds miss the 50.86 m/s measurement by about 2.61 m/s against .755 allowed. Both corrected W4 speeds miss 38.75 m/s by 4.11 m/s against 1.794 allowed. All four corrected angles remain within .30° of measurement.

|Shot|L1 speed|S2 no net tension|S2 pressure supported|Change from L1|S2 angle range|S2 return ms|
|---|---:|---:|---:|---:|---:|---:|
|W2|52.798|53.467|53.466|+.668 to +.669|2.406–2.410°|1.798–1.799|
|W4|39.709|42.861|42.856|+3.147 to +3.152|4.136–4.141°|2.794–2.795|

Speeds and changes are in m/s. Changes use the rounded nominal L1 values. W2 returns about .23 ms earlier and W4 about .83 ms earlier. The two pressure rules have far less influence on these exits than the full change from L1. Their agreement at one resolution gives no convergence estimate.

The [steel comparison](s2-l1.md) uses exactly L1's nominal grid and first rising bottom return. Use the [crossings](s2-steel.csv) for the interpolated velocities and the [work breakdown](s2-steel-work.csv) for signed, gross and separate contributions. Energies include the full last step. A load at this event does not establish a detachment time.

The original nominal W4 pressure step gained .11416 J beyond wall work. The frame and carrier terms were −.11595 and −.05434 J in the loss convention. Film lost .00245 J. This gives −.11171 J combined at the nominal pitch, consistent with the separate −.114 J **fine-grid** result quoted by L1. S2 instead loses .02465–.02468 J in projection and .33855–.33861 J in mixing on W4. On W2 projection goes from −.02683 to about +.01688 J. The combined numerical losses consume 51.6% of corrected W2 wall work and 37.8% on W4. Dissipation remains a substantial source of uncertainty.

V1's v1-early.md reports that with the original velocity update, forbidding net wall suction raised W4 horizontal speed from 39.602 to 41.165 m/s. Turning off the entire film projection instead yielded 40.437 m/s. Its direct film impulse on the original trajectory acted forward, yet moving to the no-film trajectory reduced overall braking. The pressure force responds to the film history. S2 changes pressure, advection and release together and does not infer a film force by subtracting exit speeds.

## Overhangs

**A single radius per ray cannot represent the S1 V2 geometry.** Rechecking the archived fine supplemental V2 history found 62 steps with distinct intersections between 5.575 and 10.225 ms, separated by up to .21537 R. This [review](s2-review.txt) describes S1's outer-envelope continuation. It supplies no V2 prediction for S2.

Use a background mesh cut by the material triangles and retain all connected liquid intervals, with separate velocity and pressure support across disconnected pieces. The [crease test](s2-crease.csv) gives a concrete reason. The ray parameter crosses a folded boundary at .375, .625 and 1. The outer envelope omits .767492 R³ of available fluid volume per unit solid angle. Integrating both intervals with Rodin P1 forms in the radial volume coordinate reproduced the analytical volume and recovered the original capacity within 7.11e−15. This tests the interval geometry and the signed volume change. A moving three-dimensional cut discretization still needs intercell fluxes, conservative splitting and reconnection, and small-cut stability tests. The radial guard remains in the nonlinear solver.

## Checks and decision

The [independent audit](s2-audit.txt) counted 247 attempts, 237 complete records and 10 rejected records. Six E2 spheroid traces had a nonfinite graph diagnostic from an overflowing quotient multiplied by zero pressure. The probe reproduced this and verified the corrected E3 histories. Four S6 solid controls used the default S1 solver because the launcher recorded a film rule it had not exported. The missing diagnostic columns exposed the mistake. S7 repeated all four with the rule passed to the solver. Excluded attempts remain in [the table](s2-table.csv). The [status log](s2-status.md) also records two unsuccessful slot requests.

Across valid corrected moving cases, the minimum step losses for pressure, film and mixing were zero. The largest scaled ledger discrepancy was 9.69e−10 or less. The independent pressure and film identities closed to 2.36e−16 and 3.11e−14 respectively. Comparisons with water and wall work closed to 4.02e−12 and 6.66e−13. Each solver used one physical core with strict local memory binding on its allocated NUMA domain. All 13,148 CPU observations matched. The placement samples accumulated 242,732,936 local and 13,863 remote anonymous page observations with median CPU fraction .984 and 14.23 steps/s across the mixed workloads. Repeated samples count pages more than once.

**The soft matrix has zero eligible conditions.** No V2, A or B shot was launched in S2. Retain the energy checks and the independent vertical force tests before considering a new launch. The measured load history and the missing liquid intervals remain separate problems. No fit to an exit or departure time was used.
