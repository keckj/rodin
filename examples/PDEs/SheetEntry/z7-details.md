# What the tests establish

[Decision](z7-final.md) · [Gate tables](z7-gates.md) · [Methods](z7-methods.md) · [Samples](z7-table.csv) · [Every run](z7-runs.csv)

![Computed vertical and oblique forces, rear contact and energy accounts](z7-force.svg)

## A fitted turn fixes the vertical benchmark

Z6 gave 1.2247 and 1.2081 at .2. With the turning surface, h = .05 gives .94081 and .92310 against .9381 and .9204. The table below starts at .005. Energies use ρR³V₀². Positive sweep means outward.

|Case|Work|Increase stored|Trim|Sweep|Jet / work|Residual|
|:--|--:|--:|--:|--:|--:|--:|
|Z2|.293114|.179354|.122374|−.004585|40.19%|+.004029|
|Z4|.285762|.173734|.120465|−.004505|40.58%|+.003931|

Z2 exports .01149 in volume and +.02281 in vertical momentum. Z4 exports .01136 and +.02244. Side transport vanishes here. The resolved work errors are about 1.38% for both. The initial interval still lacks a separate sheet account.

## Where the oblique boundary fails

The initial analytical disk has mean B = .10584 N and L = 1.470 N through 10.5 μs. With release, h = .035 gives .086610 and 1.176915 N. The lift shortfall is 19.94%, barely inside the 20% limit. Starting earlier lowers lift at h = .06. Changes in time, pitch and angle are small in force units but exceed the small pass margin. The disk is an early approximation. It gives no benchmark at .4.

The [rear pressure profile](z7-profile.csv) at depth .029602 in the zero-gravity base run explains why retreating the original contact line fails. The interval θ = .20266 to .23396 rad is tensile over 25.9 local gaps. Its minimum panel mean is −.01418. Farther out, compression reaches 1.456 at .29576 before the cut at .29986. The outer longitudinal speed is still +7.03. Removing every wet point beyond the first tensile panel would remove this compression. Holding the strip wet everywhere requires suction. A separate free patch can keep both parts of the contact.

The moving patch works for a while. With gravity the base rear opening reaches the last panel at .058136 and the inner edge lifts at .05830. The pressure-based release and recontact algorithm is sensitive to spacing. Some controls keep the last panel wet. The base records 1226 nodal recontacts, including repeated switches. No physical ventilation or impact rate can be inferred from that count.

|At depth .07 R, gravity on|Mean B, N|Mean L, N|Tilt|Wet area / R²|Impulse defect|Work defect|
|:--|--:|--:|--:|--:|--:|--:|
|Base|.26254|1.58490|9.406°|.4934|3.84%|2.05%|
|h = .05|.26267|1.59048|9.378°|.4985|3.80%|1.38%|
|h = .04|.26288|1.59341|9.368°|.4958|3.77%|.95%|
|Half step|.26186|1.58366|9.389°|.5046|3.98%|2.72%|
|Six intervals|.26473|1.58365|9.490°|.5037|2.75%|1.71%|
|Longer cut|.26254|1.59121|9.369°|.5132|3.93%|2.24%|
|Wider tank|.26249|1.58442|9.407°|.4992|3.25%|2.07%|

These are diagnostic time averages from tangency. With the seven gap-scaled repeats the resultant ranges from 1.588 to 1.615 N and tilt from 9.368° to 9.490°. Wet area ranges from .486 to .520 R². All the early load is in the belly by the dominant-normal split. The base front rim is .03337 R above still water. No appreciable rear depression has formed. Small differences in integrated force here do not establish the topology at .4.

### Why changing connectivity alone cannot continue the solution

The cut must intercept an outward moving sheet at every azimuth. At the rear, symmetry removes the azimuthal term. The retained model prescribes one longitudinal speed q across the cut. In the last base interval the cut angle advances at 3.8971 per unit time while mean q is 3.8882. Even at its inner radius, the relative speed is −.01681. At the outer radius it is −.03001. Both signs persist over the final three intervals. The mid-gap value is negative for five. Material must now be supplied from the discarded side. Its shape and potential were discarded with it. An export ledger cannot specify incoming data.

An independent check differences surface snapshots about ten steps apart. In the unchecked gravity continuation over .09558–.09755 the model gives −.138 to −.159 across the rear cut. The recovered outer surface velocity gives +.005 there. This disagreement invalidates the uniform velocity assumption. It leaves the sign of real sheet transport open. Replacing the estimated velocity once by the projected surface velocity leads to early instabilities. See the [surface differences](z7-cut.csv) and [last steps](z7-terminal.csv).

Other controls lose the geometry itself. With h = .05 and .04, half steps and six intervals, the first chord and tangent both turn away from the expected sheet direction at the cut. Gap-scaled grids show this even with zero mesh retries. In two tests the lower and upper faces meet. A positive width is required for the swept fluid element. Remapping interior vertices cannot make either boundary condition valid again. This shows a limit of the chosen annular truncation. It leaves open a method with a finite sheet edge in azimuth, an uncut rear surface and a new contact treatment where the faces meet.

## What S2 loses and what a sheet can carry

The [saved early off runs](z7-paired.csv) use the same E1 speed, radius and zero fluid gravity. Compare work increments from .005 R through .028 R, or 1.75 to 9.80 μs after touch, before resolved release on all the matched grids. The sharp .05 run has no negative panel there. The S2 fine run has h = .025, time step .00118585 in total-speed units and minimum radius three. The sharp tank is larger. Amounts below are μJ.

|Calculation|Work|Increase stored|Sheet|Projection|Mixing|Ports|Residual|
|:--|--:|--:|--:|--:|--:|--:|--:|
|Sharp .05|124.49|61.05|65.79|—|—|<.001|+2.34|
|Saved S2|133.60|64.98|—|46.45|22.17|<.001|<.001|

The sharp trim of 68.87 is reduced by 3.09 of sweep. The net is 52.84% of its wall work, or **95.9% of the S2 loss in joules**. Across the eight .005 starts the sharp result spans 65.47–68.02. The three S2 losses span 68.62–71.51. Some rough controls have isolated negative panels. The difference of 2.83 in the fine pair is comparable to the 2.34 balance error and smaller than the spread of the pair differences. Over .005–.025 the corresponding amounts are 54.37 and 56.67. Through .03 the six-interval sharp diagnostic gives 75.09 against 77.47, with a 4.44 work error. The comparable magnitude is the defensible result. A partition of the loss into physical and numerical percentages would require matching the downstream water too.

The .005–.028 pair gives B,L increments of .758,10.176 and 1.043,10.229 μN s, respectively. The saved S2 fill-weighted area at .028 is .364 R² against geometric wet area .267 R². This early discrepancy favours more S2 braking. It cannot establish an error near maximum load on a different path.

### Steel accounts from S3 alone

|Through first rising plane return, J|Work|Projection|Mixing|Stored|Ports|Loss / work|
|:--|--:|--:|--:|--:|--:|--:|
|W2|.387777|.011922|.171402|.005405|.199048|47.28%|
|W4|.971655|.016576|.321130|.006480|.627468|34.76%|

The [ledger](z7-energy.csv) closes to under 5e−10 J at both returns after including booked losses. Through the end of the saved records, the loss fractions are 47.67% and 34.92%. At the centre of the peak one-unit load window, cumulative losses are .07587 and .10603 J. In the rise from greatest depth they add .08957 and .14472 J. Ports can carry wake energy as well as spray. Counting that term again as a lost jet would double count energy leaving the domain.

The full projection and mixing entries are numerical sinks in the discrete equations. A resolved jet transports mechanical energy. The amount of either steel sink that replaces unresolved jet transport is unknown. Mixing dominates the steel loss. Projection dominates the early E1 loss. Earlier lower-mixing controls reduced braking. No speed correction follows from an energy ratio.

## Measured and inferred quantities

The published W2 and W4 exits are 50.86 m/s at 2.68° and 38.75 m/s at 4.32°, from Lyu, Yun and Wei, Table 1, as recorded in S3. Tracking uncertainty remains open. E1 infers 56.19° and 67.52° impulse tilts from momentum. W2 includes weight over 2.5 ms. W4 duration is unknown and weight was omitted. The inferred excesses over the refined S3 runs are 10.96° and 6.09°.

## Computed steel reference and admissibility

|S3 off, mN s|B, L|Front B, L|Belly B, L|Rear B, L|Wet / loaded area at peak, R²|
|:--|--:|--:|--:|--:|--:|
|W2|6.915, 6.859|4.139, 3.037|2.776, 3.822|0, 0|2.506 / 1.264|
|W4|19.462, 10.598|16.773, 7.413|2.688, 3.185|0, 0|3.198 / 1.892|

The impulses extend to plane return at τ = 30.161 and 45.957. The areas refer to the load-window centres at 12.285 and 12.335, depths .37389 and .69839 R. The saved S2 calculation on the S3 path has no fluid gravity. The prescribed motion includes the body's weight.

The [starting fields](z7-start.csv) reveal a second obstacle. Let λ = (U/V)√(3d)/1.5 on the incident tangent. On the rear radius s = r/a the disk pressure has the sign of (1−λs)² − λ²(1−s²). Its interior minimum, when inside the disk, is 1/2 − λ². Tensile pressure begins at d = .375(V/U)². The rear factor 1−λ changes sign at twice that depth. W2 gives .000773 and .001547. W4 gives .002354 and .004708. At .005 the actual saved secants give rear factors −.7984 and −.0307. Both independent meshes give broad tensile bands in the starting pressure solve. At .0005 both starts are compressive. Starting earlier can address initialization but still requires the later change in topology.

No steel trajectory was advanced with an unvalidated outlet. The sharp coverage of S3 braking and lift is zero for both paths. Neither a sector difference nor a replacement impulse for the crossing velocity is available.

## Trial record

* Discard four preliminary symmetry checks with repeated horizontal quadrature and twelve early runs with a missing angular transpose weight. Direct integration and a weighted adjoint test caught the errors. The 14 vertical controls, 13 corrected signed oblique controls and all later batches are listed in the [ledger](z7-runs.csv).
* The match and onset runs stop at the release trigger or .03. The opened and verify runs finish the E1 check. Holding contact through tension folds around .062–.072. Simple free nodes collide or fold as early as .0359. Recovered reactions, filters and alternate maps help briefly.
* The eight fixed-patch gate2 tests stop at .0463–.0523. Fourteen linear-gap tests stop at .0513–.0582. Fourteen moving-grid tests reach .0449–.0781. Seventeen graded trials reach .0697–.1060. Some keep the inner end pinned after contact has gone. These are failed continuations.
* Fifteen free-lip tests and seven gravity tests encounter folds, closure, pole release or penetration. The longest unchecked diagnostic reaches .11034. The 14 retry runs enforce the outlet checks. Of 12 single velocity corrections, four reverse, two lose the turn, four exceed allowed penetration and two fail the absolute budget. The longest reaches .07407.
* During a connection outage a separate Demeter repeat of Z2 at .05 gave .29556309 impulse through .2 against .29556339 on Kraken. Ten redundant local trials were stopped by their recorded PIDs. They carry no weight in the decision.
