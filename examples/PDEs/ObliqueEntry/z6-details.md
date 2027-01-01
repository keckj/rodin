# Where the comparison ends

[Decision](z6-final.md) · [Methods](z6-methods.md) · [Every run](z6-runs.csv) · [Path data](z6-table.csv)

## Observations and inference

The published W2 and W4 exits are 50.86 m/s at 2.68° and 38.75 m/s at 4.32° ([Lyu, Yun and Wei, Table 1](https://html.rhhz.net/jmsa/html/20210410.htm), as tabulated in [S3](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S3/s3-steel.csv)). E1's image check leaves the tracking uncertainty open. No recalibration enters this test.

From the incident and exit momenta E1 infers tilts of 56.19° and 67.52° from vertical. W2 includes weight over the reported 2.5 ms. W4 omits weight because the duration is unknown. Relative to the refined S3 off runs here, the differences are **10.96° and 6.09°**. The earlier 10–13° comparison used a different numerical reference.

## Computed load on the saved paths

The [S3 histories and prescribed S2 controls](z6-s2.csv) end here at plane return. The off law still carries some load then. All impulses in this table are in mN s. B denotes brake and L lift. The belly column includes sides and upper faces.

|S3 off|Time τ|ms|B, L|Front B, L|Belly B, L|Rear B, L|
|:--|--:|--:|--:|--:|--:|--:|
|W2|30.161|1.8073|6.915, 6.859|4.139, 3.037|2.776, 3.822|0, 0|
|W4|45.957|2.8374|19.462, 10.598|16.773, 7.413|2.688, 3.185|0, 0|

Four coarser prescribed S2 replays reach each crossing. From pitch .10 to .08 at step .04, W2 tilt moves from 44.72° to 44.81° and W4 from 59.93° to 60.46°. At .10, halving the step changes tilt by at most .025°. Increasing minimum radius from four to five changes it by at most .13°. The brake drops 3.1% and 2.4% on the pitch change. These controls describe S2 alone.

![Full S3 impulse, early force and symmetry sections](z6-force.svg)

## Last samples on the fitted mesh

At pitch 1/30 and step .005, the maximum slope first exceeds six at τ = 1.125 and 1.015. The preceding rows below pass the absolute limits. **Both fail the relative limits.** No earlier positive-work endpoint passes both tests. Reliable coverage is zero. The percentages on the [first page](z6-final.md) describe only the attempted comparison.

|Case|Last τ|Fitted B, L|Prescribed S2 B, L|Tilt fitted / S2|Volume error|Momentum error / impulse|Energy deficit / work|
|:--|--:|--:|--:|--:|--:|--:|--:|
|W2|1.120|.004823, .020171|.004514, .017055|13.45° / 14.82°|−2.52e−6|21.2%|69.8%|
|W4|1.010|.011938, .038918|.009951, .031096|17.05° / 17.74°|−5.02e−6|23.6%|71.8%|

Here and below B and L are scaled by ρR³U. Through these times both solvers load only the belly. The fitted solution gives more of each component, with less brake per lift. At τ = 1 its tilt differs by −.84° and −.68°. The [sensitivity sums](z6-changes.csv) are 13.92° and 16.49°. The magnitude differences are 11.6% and 19.3% of the fitted resultant, against sensitivities of 39.2% and 39.4%. Neither meets the planned resolution.

At τ = 1 S2 projection and mixing consume 29.9% and 40.5% of wall work on W2, 26.8% and 37.2% on W4. In saved S3 through return these pairs are 3.1% and 44.2%, 1.7% and 33.1%. S2's small accounting residual includes these losses. Neither solver supplies a conservative reference here.

|At τ = 1|Loaded area / R²|S2 fill-weighted area / R²|Rim / R|Wake / R|
|:--|--:|--:|--:|--:|
|W2 fitted / S2|.173 / .297|.480|.034 / .048|−.069 / −.051|
|W4 fitted / S2|.316 / .574|.752|.060 / .083|−.151 / −.084|

The [sections](z6-surface.csv) show a deeper fitted depression farther behind the centre. On W4 the lowest sample is at (x,y) = (−.60,.33) on the graph and (−.24,0) at half fill. The definitions differ near thin layers. The rougher graph survives longer. At .06 the first absolute failures are steepness at 1.61 and energy at 1.26. On the .10 long trials with gravity they are energy at 2.00 and 1.32. Filtering delays steepness but keeps large work errors. Some rejected continuations also develop singular area weights near the equator. None reaches maximum load within tolerance.

## Fallback at fixed depth

Peak one-unit mean resultant in S3 centres on τ = 12.285 and 12.335, at depths .37389 and .69839 R. Maximum depths .38195 and .81254 R come later. Each tow starts in still water at the selected depth, without an entry wake.

**Ramp to the local speed.** At τ = .8 all [short controls](z6-tow.csv) meet the endpoint budgets. The base tilts are 28.01° / 28.28° on W2 and 39.87° / 39.56° on W4. At τ = 1 the speed is only 15.625% of target. Travel is .053 and .051 R.

|At τ = 1, fitted / S2|B|L|Front B|Loaded area / R²|Tilt|Angular sensitivity|
|:--|--:|--:|--:|--:|--:|--:|
|W2 depth|.00719 / .00667|.01269 / .01183|.00175 / .00142|1.47 / 1.93|29.52° / 29.39°|8.32°|
|W4 depth|.02502 / .02306|.02808 / .02680|.01447 / .01294|2.72 / 3.14|41.70° / 40.71°|14.78°|

The rear contributes zero. The last acceptable base endpoints are 1.25 and 1.04. Passing times need not be consecutive. The W2 .05 grid misses the 15% energy limit at τ = 1 by .047 percentage points. Fixing the mesh and damping the traces also change the result. No full-speed plateau qualifies.

**Slower constant-speed segment.** Reach 5% of the local speed at τ = 1. [Subtract the ramp impulse](z6-coast.csv) and average the force from 1 to 1.5. The water still evolves.

|Depth|Mean brake N, fitted / S2|Mean lift N, fitted / S2|Increment tilt|Momentum error|Energy error magnitude|
|:--|--:|--:|--:|--:|--:|
|W2|.0280 / .0171|.0308 / .0193|42.29° / 41.48°|32.4%|53.9%|
|W4|.0761 / .0351|.0367 / .0232|64.29° / 56.53°|59.0%|1.4%|

W4's cumulative momentum error at 1.5 is just under 10%. The error on the new impulse alone is six times the allowance. Halving the step leaves it at 58.9%. Refining to .05 raises it to 65.6%. At neither depth does a sampled constant-speed increment qualify. The apparent extra brake cannot be assigned to an S2 sector or term.
