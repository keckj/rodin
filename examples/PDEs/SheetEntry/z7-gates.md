# Gate 1 passes for vertical entry

|Case|Reference|.06|.06 half step|.05|.05 half step|
|:--|--:|--:|--:|--:|--:|
|Z2|.9381|.93437|.93203|.94081|.93957|
|Z4|.9204|.91677|.91443|.92310|.92189|

These are computed mean lifts through .2 from tangency, divided by ½ρπR²U². The Z4 path follows the archived cap trajectory. All eight errors are below .0061. Changes are below .008, compared with limits of .08 and .04. The largest absolute defects in volume, vertical momentum and energy are .000320, .001914 and .008720. Horizontal momentum vanishes to roundoff. At .2 the largest relative defects are .66% in momentum and 3.03% in work. This qualifies the vertical comparison before E1.

Three and four angular intervals span the half cylinder. The 3D operator separates on an identical mesh at each angle. Only the constant mode has a load here. All angular rows enter the residual check. On a wavy top with harmonic field x, relative nodal error falls from .00785 to .000120 on refining 3 to 24 intervals. A direct assembly matches the cosine solution on the flat cylinder to 2e−11. Finer and direct transient controls follow.

|Additional vertical check|.04|.04 half step|.05 direct with two angular intervals|
|:--|--:|--:|--:|
|Z2|.94382|.94345|.94081|
|Z4|.92610|.92574|.92311|

All six pass. Direct assembly solves every angular unknown at both stages. Its means differ from the .05 separated calculation by .000011 or less. At .04 the largest momentum defect is .002244, under .77% of resolved impulse. The largest linear residual across these runs is below 1e−12. The gate archive checksum starts with 7b51a8b0.

## E1 has a marginal lift result

|Signed attachment through 10.5 μs|Brake N|Lift N|
|:--|--:|--:|
|Expanding disk|.105840|1.470000|
|.06, 4 angular intervals|.086220|1.166759|
|Half step|.086056|1.162934|
|.05|.086546|1.173713|
|.04|.086571|1.176001|
|.06, 6 intervals|.086886|1.166041|
|.06, start .0025|.085915|1.153517|
|.06, start .01|.087857|1.210187|

The force changes are small against the planned limits. The .04 lift exceeds the 1.176 N floor by less than a microNewton. Start and step effects exceed this margin. With zero gravity and .06 pitch a negative band forms at the rear at depth .02960. Three negative panels near θ=.22 rad precede a positive strip reaching p=1.46 at θ=.296. The far end still sends water into the sheet. This requires a second free boundary under the no-tension rule. The signed calculation is a diagnostic.

## E1 with release

|Pitch|Angular intervals|Change|Brake N|Lift N|
|:--|--:|:--|--:|--:|
|.06|4|Base|.086219|1.166774|
|.06|4|Half step|.086051|1.162921|
|.05|4|Pitch|.086545|1.173722|
|.04|4|Pitch|.086568|1.175993|
|.04|4|Half step|.086520|1.175768|
|.04|6|Angle|.087243|1.175487|
|.035|4|Pitch|.086610|1.176915|
|.06|4|Start .0025|.085914|1.153526|
|.06|4|Long cut|.086189|1.170559|
|.06|4|Wide tank|.086230|1.166495|

Gravity is on. The 4-interval base opens at .029602. Six intervals delay a resolved band past the E1 check. Small isolated negative pressures are recorded. The three disk quadratures agree to 1e−11 N. The brake floor is .074088 N. The lift floor is 1.176 N. Only the .035 row passes both. All pitch and step changes meet their limits. The .04 signed pass disappears with release. The .035 margin of .000915 N is smaller than the .01325 N start sensitivity. **A pointwise pass, no robust oblique validation.** Proceed with the .4 challenge as a diagnostic.

## Gate 2 fails before depth .1 R in every final control

|Setting|Ordinary spacing, last depth|Stop|Gap-scaled spacing, last depth|Stop|
|:--|--:|:--|--:|:--|
|.06, 4 intervals|.089232|Inflow|.090673|Turn|
|.05|.091333|Turn|.079863|Contact|
|.04|.087610|Turn|.086305|Closure|
|Half step|.087784|Turn|.089514|Turn|
|6 intervals|.085414|Turn|.085648|Turn|
|Cut 1.15|.081624|Contact|.092922|Closure|
|Tank 9|.080746|Contact|.090431|Turn|

These are the retry runs with gravity, prescribed velocity (30, 0, −10) m/s and a free inner end on the rear cut. Turn means the first chord and spline tangent both leave the cut towards increasing wall angle. Closure means the two faces meet at the outlet on the next evaluation. Contact marks a predicted overlap larger than .0001 R. Inflow means five consecutive negative mid-gap speeds relative to the moving outlet. The last three are negative across its entire width in the base calculation. [Last steps](z7-terminal.csv) and [independent surface differences](z7-cut.csv) give the signs. The limits concern this model. The actual flow reversal time is unknown.

Across the 14 runs, the largest absolute defects through the reported rows are .000091, .006781, .001206 and .009205 in volume, x momentum, z momentum and energy. Linear residuals stay below 3e−15. Endpoint defects are at most 5.26% of impulse and 4.60% of work. Geometry and outflow are separate requirements. No .4 endpoint exists for a tilt or resultant test. No sharp S3 trajectory qualifies. Coverage is 0% for both W2 and W4.
