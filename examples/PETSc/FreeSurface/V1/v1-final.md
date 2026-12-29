**Not solid.** Scheme 35 reproduces W4, but its pressure step creates **.11416 J** beyond the work supplied by the wall. Both S2 calculations with a corrected pressure step lose the W4 match. Scheme 35 also misses W2, fails its selecting late-force criterion at the shot resolutions and loses W4 agreement when the wall cannot sustain suction. The W4 number is a reproducible improvement over the older fitted result. It does not establish that the model predicts the braking of a skipping steel sphere.

## 1. What selected the method

The [chronology](v1-selection.md) identifies 35 valid numerical labels in [519 earlier records](v1-history.csv). Those are related trials with reused labels. The investigator knew the experimental exits and the older model's error before L1. The first shot pair gave W2 around 52.0–52.4 and W4 around 43.2–46.5 m/s horizontally. A tangent control independently exposed a spurious load. During the next successful shot batch, W2 results and a fine W4 return were visible by the time the late vertical force became mandatory. The subsequent search through the pressure, transport, film and equator rules occurred with the earlier errors known. Scheme 35 and the pitch selection rule preceded **their own** shot results. I found no evidence of direct fitting to the exit velocities. These shots cannot serve as blind validation.

The [oblique early-time theory](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/), the rigid vertical peak and the [4 m/s force record](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V4_rigid_R2223.csv) all influenced selection. The published 6 m/s drops, the corrected constant-speed sphere result and Miloh's oblique curves had no documented role in that selection. Prior use in R1 is distinguished in the chronology.

**The independent measured force passes.** I integrated [Antolik et al.'s 6 m/s rigid data](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V6_rigid_R2223.csv) from [the same apparatus](https://doi.org/10.1017/jfm.2023.820). The measured mean through Ut/R = 1 was 15.1535 N. The frozen wide calculation gave 14.6074 N. All five intervals, the mean, lateral force and separate refinement checks passed the [predeclared bands](v1-plan.md). The measured pass persisted at the shot settings. It tests a vertical hemispherical nose and supplies no grazing horizontal load. The prescribed sphere and 60° theory checks missed parts of the histories. Those theories have separate limitations.

**The selecting force fails on transfer.** For the 4 m/s second-half mean the target was .267068, upper limit .333834. At h/R = .05 and Δt U/R = .0025 the nominal and wide coefficients .324224 and .332736 passed. At .04 and .01 they became .361593 and .368437. Reducing the step to .0025 still gave .344656 and .351594. Further pitch refinement to .03333 in the nominal shell gave .351625 at .0025. The early oblique test still passed. Thus the original late-force pass is specific to the verification settings. See [the force comparisons](v1-force.md) and [all gates](v1-gates.csv).

## 2. What the film contributes

At h/R = .04, dr/R = .08 and Δt U/R = .01, the nominal results are as follows. Speeds are horizontal in m/s. Brake is positive backward. The last two columns give the percentage of nominal brake lost in a fresh coupled run. A negative percentage means more braking.

|Treatment|Minimum absolute kPa|W2 speed|W4 speed|W2 brake lost %|W4 brake lost %|
|---|---:|---:|---:|---:|---:|
|Frozen 35|2.325|52.749|39.602|0|0|
|Wall cannot pull, one atmosphere absolute floor|101.325|53.082|41.165|5.94|9.24|
|No suction anywhere|101.325|53.197|41.632|8.01|12.00|
|Allow one atmosphere of suction|≈0|52.742|39.530|−.12|−.42|
|Release on loss of full coverage|2.325|52.875|39.802|2.25|1.18|
|Disable film projection|2.325|52.905|40.437|2.79|4.94|
|Forbid negative film correction alone|2.325|52.915|40.161|2.98|3.30|
|Suppress spreading|2.325|52.878|39.866|2.30|1.56|

At 101.325 kPa ambient a one-atmosphere **absolute** floor already forbids wall suction. The zero-absolute control covers the other interpretation. The reported minima are effective normal tractions averaged over wall duals and steps. Pointwise pressure on a partially wet patch is unknown.

On W2 the pressure and film impulses sum to **8.762 − .937 = 7.825 mN s**. On W4 they give **24.275 − .650 = 23.625 mN s**. The direct film shares are −11.98% and −2.75%. The film pushes forward overall. Enabling it increases the pressure brake even more. Without the projection, pressure alone gives 7.606 and 22.458 mN s. Removing all wall suction reduces W4 braking by 2.184 mN s, of which 1.855 is already missing by the earlier return. The [impulse and energy ledger](v1-ledger.md) separates direct force, coupled response and duration.

The half-band sensitivity thresholds are .3775 and .897 m/s. Removing wall suction exceeds the W4 threshold. Removing suction everywhere exceeds both. Removing only the film projection exceeds neither, yet W4 then misses the full horizontal band by .0031 m/s and the speed band by .0078 m/s. That borderline miss carries little weight. The larger wall-suction miss and the W2 failure do. No-suction controls also fail the vertical force test. They quantify sensitivity and do not establish which wall condition is correct.

The [early report](v1-early.md) gives all six historical alternatives. All six pass the W4 exit bands and miss W2. Schemes 23, 31 and 35 with shear pass the nominal force tests but miss wide confirmation. Only slip 35 among the historical treatments passes both widths under the selecting protocol. The new vacuum and extended-chart controls also pass that protocol.

**Transient wetting is plausible. This tensile film law is unvalidated.** The [steel shots](https://doi.org/10.1007/s11804-021-00236-9) show a splash and cavity. [Wetting experiments](https://arxiv.org/pdf/cond-mat/0701093) show sensitivity to the moving contact line and air entrainment. They provide no evidence for attachment via any incoming angular transfer, persistence down to a fill of 10⁻⁷ or release at the equator. W4 reaches the 2.325 kPa floor somewhere on the sphere for 1.564 of 3.624 ms. Neither a continuous sealed sheet nor its absence follows. The [material and geometry assessment](v1-physics.md) separates measurements from a thin-sheet pressure estimate.

## 3. Equations, return and losses

The [code derivation](v1-equations.md) starts from Rodin P1 forms and the dual mass fluxes. The code transports laboratory momentum relative to the moving origin. Subtracting the updated mass times the frame velocity recovers the frame acceleration term. Eliminating the pressure on a fixed active set gives a body inertia correction through the covered fluxes. The subsequent attached normal-velocity constraint adds the projected mass of selected wall cells and does not resolve the pressure fluxes again. This second mass varies with the mesh and the release history.

[Lyu et al., Table 1](https://doi.org/10.1007/s11804-021-00236-9) report exit speed and angle. The horizontal targets below are inferred by multiplying speed by the cosine of the angle. The older entries are E1 calculations. The engineering limits on both speeds are .755 m/s for W2 and 1.794 for W4, with .30° for direction. They are separate from experimental uncertainty.

|Quantity|W2|W4|
|---|---:|---:|
|Measured speed and angle|50.86 m/s, 2.68°|38.75 m/s, 4.32°|
|Inferred horizontal m/s|50.804|38.640|
|Older fitted horizontal m/s|53.313|44.638|
|Frozen speed and angle|52.798 m/s, 2.483°|39.709 m/s, 4.206°|
|Frozen horizontal m/s|52.749|39.602|
|Horizontal error m/s|+1.944|+.962|
|Minimum 8 R horizontal m/s|52.500|39.593|
|Extended angular chart horizontal m/s|52.744|39.230|
|Frozen comparison|Fail|Pass|

I interpolated the first upward return of the bottom to the static plane. This agrees with the paper's description of leaving the surface. The optical velocity estimator is less certain. W2 returned at 2.028 ms against 2.5 ms reported. W4 returned at 3.624 ms with no corresponding duration used. The nominal final steps still applied .099 and .169 N backward and .089 and .099 N upward respectively. Moving one camera frame earlier changes horizontal speed by only +.014 and +.017 m/s. There is no post-return continuation in these runs.

Increasing actual outer radius from 4.494 to 8.888 R changes W4 horizontal speed by −.009 m/s, angle by +.170° and time by −.116 ms. Extending the angular chart separately changes W4 horizontal speed by −.372 m/s. Both widths retain the shot classifications. Neither test establishes convergence of the local flow.

Of .435915 and 1.143434 J supplied by the spheres through the last full steps, .318990 and .919915 J remain in the water or leave through open ports. The discrete net removal is **.116924 J on W2 and .223519 J on W4**, or **26.82% and 19.55%**. The corresponding wide percentages are 31.82% and 21.39%. In wide W4 a .743601 J mixing loss is offset by .499009 J of projection gain. The near-constant exit speed masks this change. The slip model has no physical heat budget from which to assign the unresolved share.

## 4. The pressure step creates energy

I [checked the S2 derivation and reintegrated its existing traces](v1-s2.md). L1 constrains a clipped volume flux but applies the pressure jump over the full face. The work of that impulse need not equal the work obtained by multiplying the flux constraint by pressure. The first prescribed rigid translation step already gains energy in initially still water with the film disabled. This excludes film, previous transport and free-body gravity as necessary causes.

V1's own nominal histories independently recover the pressure losses by removing the computed film dissipation from each projection increment and accounting for the half gravity kick. W4 water gained 1.288349 J from pressure while the wall supplied 1.174193 J. Pressure created energy in 5377 of 5871 steps beyond the scaled 10⁻⁹ tolerance. The film dissipated .002446 J. On W2 the pressure excess was .028051 J in aggregate, with 2688 gaining steps out of 3386. Net dissipation over the whole algorithm conceals this source.

S2 pairs the pressure and velocity maps, bounds the impulse energy and separates volume transport. The corrected rigid histories pass the stage-work checks. At the same grid and exit definition the two releasing laws give W4 **42.744–42.749 m/s horizontally**, total speed 42.856–42.861 m/s and return at 2.794–2.795 ms. Each misses the horizontal and total speed bands. W2 is also too fast at 53.419 m/s horizontally. These are [six rechecked S2 records including the original replays](v1-s2.csv), separate from the V1 campaign.

S2 also changes bulk suction, transport and release. The speed change cannot be assigned to the energy correction alone. All four corrected film laws fail the wide 4 m/s late force and the 6 m/s last fifth. These comparisons expose the original pressure defect and leave the physical braking mechanism unresolved.

## Record

[Full table](v1-table.csv) · [32 shots](v1-shots.csv) · [intervals](v1-phases.csv) · [independent checks](v1-checks.csv) · [execution log](v1-status.md) · [replay instructions](v1-reproduce.md).

All 32 shots returned. Of 202 attempts, four initial smoke controls used a stale incremental build and were excluded. All 198 instrumented histories passed the conservation and body-update checks. The largest scaled mass and energy discrepancies were 1.70 × 10⁻⁹ and 6.35 × 10⁻¹⁰. The raw runs are under /hoyt/keckj/splash-audit/v1/runs. The code and reports are on skipping-ball-audit in examples/PETSc/FreeSurface/L1 and V1.
