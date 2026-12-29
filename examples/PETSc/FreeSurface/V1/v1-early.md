# The film changes the pressure brake

**W4 changes from 39.602 to 41.165 m/s horizontally when the wall cannot pull.** The latter misses the 38.640 m/s inferred exit by more than the 1.794 m/s allowance. The direct film projection pushes forward overall on W2 and W4. The pressure force responds to changing the attachment rule, so a force subtraction would give the wrong sign for the total effect.

First complete nominal wall controls at h/R = .04, dr/R = .08, Δt U/R = .01. Interpolated upward returns at a minimum outer radius of 4 R. Brake is positive backward and includes the fraction of the final step to crossing. Minima are effective combined normal tractions over wall duals with 101.325 kPa ambient.

|Control|W2 horizontal m/s|W4 horizontal m/s|W2 brake mN s|W4 brake mN s|Minimum absolute kPa, both|
|---|---:|---:|---:|---:|---:|
|35 frozen|52.749|39.602|7.825|23.625|2.325|
|36 wall floor 1 atm absolute|53.082|41.165|7.360|21.441|101.325|
|37 no suction anywhere|53.197|41.632|7.198|20.789|101.325|
|38 allow 1 atm deficit|52.742|39.530|7.834|23.725|0 within roundoff|
|39 release below full|52.875|39.802|7.649|23.346|2.325|
|40 disable film projection|52.905|40.437|7.606|22.458|2.325|
|41 only compressive film corrections|52.915|40.161|7.592|22.844|2.325|
|42 suppress spread|52.878|39.866|7.645|23.256|2.325|
|43 extend angular chart|52.744|39.230|7.831|24.145|2.325|

The signed pressure-stage and film contributions were +8.762 and −.937 mN s on W2, +24.275 and −.650 on W4. Direct film shares were −11.98% and −2.75%. Projection on partly full supports alone gave −.0090 and +.0136 mN s. The negative film corrections alone gave −1.090 and −1.704 mN s. Taking the tensile part only **after summing** pressure and correction gave −.199 and −.445 mN s. These overlapping quantities must not be added.

Without the film projection, pressure supplies the entire 7.606 and 22.458 mN s. Removing the projection therefore reduces total braking in both tests. Removing wall suction from both stages changes more than deleting that projection alone. With a one-atmosphere absolute floor, a negative correction can still reduce compression. The stricter switch 41 forbids such corrections but retains pressure-stage suction. The physical evidence supports possible wetting and separation, with no measured basis for this spreading rule or its tensile pressure history. See [steel and exit evidence](v1-physics.md).

The wider radial repeat and remaining historical alternatives are separate controls. Their results belong in the completed [table](v1-table.csv).

## Addendum after the six historical alternatives returned

All six alternatives meet the W4 exit bands and miss W2. They reach the same 2.325 kPa minimum. Each passed the early oblique test. Here late means the 4 m/s coefficient over .5–1, with upper bound .33383446. The reference mesh uses .05 R and 400 steps. The shot exits use .04 R and increments .01. Blank cells were outside the wide confirmation set.

|Model|Late 4 R|Late 8 R|W2 horizontal m/s|W4 horizontal m/s|
|---|---:|---:|---:|---:|
|35 slip|.324224|.332736|52.749|39.602|
|23|.333178|.341703|52.777|39.676|
|31|.331267|.339958|52.785|39.685|
|35 ITTC|.330531|.339405|52.734|39.662|
|22|.348593||52.860|40.225|
|28|.335679||52.706|39.616|
|33|.348736||52.758|40.302|

Retesting 31 at 400 steps added a nominal pass to 23 and 35 ITTC. None of those three survives the wider vertical test. All three stay within .09 m/s of frozen W4. Even 33, which changes the sign of the direct film contribution, gives a W4 exit within allowance. The W4 endpoint is a weak discriminator among these related treatments. See [the full comparisons](v1-gates.csv) and [the transfer failure](v1-force.md).
