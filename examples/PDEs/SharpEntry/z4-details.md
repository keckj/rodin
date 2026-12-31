# What the edge test establishes

## Evidence for the assumed geometry

[Antolik et al. v3](https://arxiv.org/pdf/2304.08672v3), Fig. 3b, gives .537 kg and explicitly identifies an incomplete rigid hemisphere of radius 29.64 mm. Appendix A gives 44.45 mm for the flexible body and describes separate aluminium rigid noses that thread straight into the body. The drawings in Figs. 1 and 3a show a flexible assembly and an added-mass model. Neither gives a dimensioned section of the rigid junction.

Two checks support a direct join, with important limits.

- Section 3.2 stops Fig. 3b at nominal contact of the outer edge with **undisturbed** water. The three dashed experimental paths end near τ=.326–.328 by [vector coordinates](https://github.com/keckj/rodin/blob/38dc2323565129ac9629b4737eb2b313c37c84be/examples/PDEs/SharpEntry/RimFigure.py). A 22.225 mm rim gives height 10.029 mm or .33837 R. The plot is close on that scale. The end of a dash is too imprecise to establish the exact height.
- If the rigid body alone is .514 kg in both assemblies, the added masses are .023 and .064 kg. Their ratio .359 is close to .361 for the proposed cap volume divided by the 22.23 mm hemisphere volume. This assumes comparable material and mounting details.

The edge radius, sharpness and dry side remain assumptions. No observed separation time is supplied. The [source files](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) extend well beyond the published cutoff. Later data test the total load on the assembly. They do not measure pressure on the nose alone.

## All complete fifths

[Independent integration](z4-records.csv) reproduces all 21 supplied cap numbers at their stated precision. Support ends at 1.0461, 1.8553 and 2.7020. The columns below pair each measured value with the computed pinned-edge value. Each pair passes. A dash means no complete measured interval.

|Fifth|End τ|2 m/s|4 m/s|6 m/s|
|--:|--:|--:|--:|--:|
|1|.2|1.026 / .940|.924 / .924|.908 / .920|
|2|.4|.703 / .688|.646 / .649|.631 / .642|
|3|.6|.514 / .493|.428 / .438|.413 / .427|
|4|.8|.470 / .462|.384 / .392|.364 / .379|
|5|1.0|.476 / .455|.359 / .371|.339 / .356|
|6|1.2|—|.344 / .360|.327 / .342|
|7|1.4|—|.340 / .353|.315 / .333|
|8|1.6|—|.333 / .349|.310 / .327|
|9|1.8|—|.329 / .347|.303 / .322|
|10|2.0|—|—|.298 / .319|
|11|2.2|—|—|.293 / .316|
|12|2.4|—|—|.289 / .315|
|13|2.6|—|—|.286 / .313|

Through τ=1 the mean errors are −4.75%, +1.15% and +2.63%. The .025 grid covers 5, 9 and 10 measured fifths with overlap errors −4.75%, +2.30% and +3.81%. Use .016 for 11–13. At 6 the complete 13-bin mean is .40869 with this extension, .40873 entirely at .016 and .40872 entirely at .014, against .39046. [Every mean and overlap](z4-means.csv)

**A pass permits systematic error.** At 2 all five predictions are low. At 6 all thirteen are high and twelve errors exceed even the upper bound on one trial SD for that fifth. At 4 five of nine exceed that bound. The last 6 m/s error is +.0272 against a bound of .0066. Varying speed by ±2.5% gives measured .273–.300 for that fifth. A one-sample timing shift alone changes it by less than .0001. The trial SD bound omits systematic errors. The force tolerances are much wider.

## Contact and numerical limits

The Z2 smooth-wall criterion never fires before the lip. The following times bracket the primary first crossing of the retained cut. The rising water reaches the edge while the rim is still above still water. Longer retention of the jet changes that proxy. With 1.15 gaps, crossing falls at .2150, .2162 and .2162.

|m/s|Last below|First across|Pole depth/R|Minimum kPa through 1|Minimum after pin through 1, kPa|
|--:|--:|--:|--:|--:|--:|
|2|.221865|.222664|.222778|−.58|+.017|
|4|.223384|.224190|.222959|−2.32|+.043|
|6|.223352|.224158|.222678|−5.21|+.103|

The last column uses saved wall samples. The previous column includes midpoint stages. At 6 the largest post-pin last-panel contribution to L through 1 falls from .00203 at .040 to .00129 at .025 and .00096 at .014. The corresponding peak relative slips are 3.274, 3.274 and 3.296 times U. The terminal force is small. This does not resolve a pointwise singularity. The .014 minimum including startup is −62.1 kPa. The 1.15-gap starts at .025 reach −164, −654 and −1471 kPa. At .016 the 1.00-gap start reaches −184 kPa and the failed 1.15-gap start reaches −1817 kPa. These violate the pressure warning. Their integrated forces are sensitivities only. No pressure was clipped.

The free-side derivative pilot violated energy or clearance within .31. Wall differentiation and direct pinning succeeded. At 6 the .025 early transition and inward derivative and .016 early transition and slower step folded near launch. Adding .15 pitch of strip let them reach 1. The .016 long cut folded at startup. The inward derivative lost momentum accuracy before 1.6. A separate cubic wall derivative reaches all measured fifths. [Attempts and stops](z4-runs.csv)

On the main grids the volume threshold limits the accepted histories to 2.038, 2.056, 2.056. The .020 runs reach 2.219, 2.535, 2.553. At 6 the .016 and .014 runs reach 2.749 and 2.835 before volume and momentum stops respectively. Use only complete fifths before a stop. The [force table](z4-table.csv) marks extra computed intervals as unmeasured.

Across measured fifths the largest changes in L are .00094 for nearby pitch, .00022 for time, .01437 for tank, .00147 for start, .00443 for trim, .00164 for transition, .00015 for strip and .00645 for the derivative. The maximum sum by family is .01467. All band margins exceed their corresponding sums. These differences give sensitivities without bounding the error. At 6 compare 6 and 9 R tanks at .016 for fifths 10–12 and .014 for 13. The .025 wide run stops at 1.894 and the .016 wide at 2.485.

## Motion and balances

As a check, integrate the recorded acceleration twice from the nominal speed using gravity. The inferred times when the rim would reach still water are .3384, .3412 and .3417. The primary calculations give .3381, .3412 and .3418. Each follows contact with the moving sheet. The largest end-depth difference on the scored records is .0041 R. This reuses the force data and is an internal check.

|m/s|Pitch|End τ|Max volume defect|Max momentum defect|Max energy defect|
|--:|--:|--:|--:|--:|--:|
|2|.025|1|.00355|.00260|.00187|
|4|.025|1.8|.00823|.00952|.00159|
|6|.025|2|.00960|.01060|.00338|
|6|.016|2.6|.00892|.01590|.01379|
|6|.014|2.6|.00778|.01394|.01411|

[Motion and maximum defects](z4-motion.csv) use the units in [Methods](z4-methods.md). Over the 27 scored intervals the maximum absolute changes in these defects are .00139, .00620 and .00303. Across all accepted segments the largest linear residual is 1.95e−14. Recoil and body work agree with the integrated pressure to 2.54e−13 and 2.99e−8 respectively. The largest difference between midpoint impulse and the separate endpoint trapezoid is .00019. Fluid momentum is a much less precise check on local force than body recoil. At 6 in the last fifth the .016 pressure impulse is .09844, while water momentum and tank impulse give .10184. [All interval checks](z4-budgets.csv)

## How much does tank size matter?

The paper describes a roughly 1 m rectangular bath in §2.1. After scoring, approximate it by a cylinder .5 m in radius and 1 m deep. The cross-section, side discretization and outer grading also differ from the 6 R tank. This is a domain sensitivity.

At 6 m/s hold pitch .014 and compare fifth 12. Increasing radius and depth together from 6 to 9 to 12 R lowers L from .31462 to .30146 to .29819. The bath cylinder gives .29659 against .28882 measured. Direct .014 runs reach 2.539 and 2.430 in the two largest domains. At .012 in the bath, fifth 12 is .29655 and fifth 13 is .29348 against .28621. The latter is the last complete interval before the volume limit at 2.608. The absolute difference between .012 and .014 is below .00016 on the twelve common fifths. The full mean at .012 is .39874 (+2.12%). A short starting strip gives .39874 as well.

At 2 and 4 the .014 bath runs folded at the lip. With the .15 h strip the full means are .60388 and .45777 (−5.36%, +.80%). At 6 the .025 bath also required the short strip. All these complete comparisons still pass. The smaller tank accounts for much of the late excess in the **calculation** at 6. The experimental release history remains unknown.

## Surface comparison

The [small-nose audit](z4-surface.md) gives masses, early normalization, oscillator corrections, trial spread and common time windows. The printed proxy at 4–6 stays above both the rigid and the stiff aluminium late signals on matched windows. At 5 the late printed minus rigid contrast exceeds the sum of the individual SD bounds. The records cannot separate wetting from changes in the assembly and its response.
