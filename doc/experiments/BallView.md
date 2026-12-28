# What can one camera tell us about the water impulse?

**The shape test fails on a shot whose answer is known.** Feeding the original surface positions back to Rodin recovers braking and lift to 0.008 m/s. Reconstructing the surface from a side view makes the inferred braking look almost exactly like the film target, even though the input was Rodin's own shot. The lift error is larger still. I stopped before imposing a filmed surface.

## Control in Rodin water

The limits set before replay were 0.40 m/s on braking and 0.20 on lift. The following numbers are computed, in m/s. Water impulse is divided by the half-body mass of 0.033999053 kg, with forward sign reversed and gravity excluded.

|Input|Braking|Lift|Error in braking|Error in lift|
|---|---:|---:|---:|---:|
|Free N4 V2 reference|7.750|17.367|0|0|
|Intact recorded skin|7.757|17.374|+0.007|+0.007|
|Reconstructed from rounded rows|9.483|20.257|+1.733|+2.891|
|With reading errors, draw 91|9.403|20.360|+1.653|+2.993|
|With reading errors, draw 92|9.832|20.809|+2.082|+3.442|
|Same rounded view, thinner|9.025|19.303|+1.275|+1.937|
|Same rounded view, thicker|10.041|21.300|+2.290|+3.933|

![Error in both impulse components for each replay, with the allowed range shaded](q9-recovery.svg)

The intact record runs to 16 ms from launch, with final load at 13.8 ms. The reconstructed records end at 14.2 ms, still loaded. Their values are **partial impulses**, already outside tolerance when the free run is dry. The 1.016 and 1.996 m/s width spreads alone exceed the limits. This rejects this reconstruction procedure. It gives no estimate of the film's force and does not exclude other reconstructions with additional information.

**Measured comparison.** V2's inferred targets are about 9.50 and 17.94 m/s. They come from motion in the film. There was no load cell.

The control uses the Q7 donor tank at .20 R with 100 µs steps, slip and zero suction. Each of the 301 saved history rows of the higher-cadence source matches the Q7 reference apart from elapsed time. The replay linearly interpolates material endpoints and sets material mobility to zero. The same 192 oriented surface triangles are used throughout. The largest momentum residual in the six replays is below 6.2 × 10⁻¹⁴ N s. The largest penetration is 5.24 µm.

**Information removed.** At half-millisecond stations from nominal touch, project the computed side skin into the registered air and water views. Mask using the film's readable rows at five-pixel spacing. Keep the exposed front, the clear rear through frame 40 and the right edge of the combined cavity and skin between 10 and 40 px below the stripe. Omit readings with no corresponding feature. Round to integer pixels. This is optimistic about identifying the air edge through spray. Two independent uniform perturbations inside the row allowances test sensitivity. These draws are examples, not confidence limits.

**Information supplied.** Fit a moving ellipse to 587 retained row observations by weighted first-order normal distance. Represent its shape by a triangular matrix with entries A, B and D. Start with a sphere at tangency. Penalize second differences of the two centre coordinates and A, B, D on scales 0.50, 0.65, 1, 1, 1 mm respectively. Constrain the first centre increment by launch velocity to 0.5 mm. Use the geometric mean of R and A as a weak width prior with 8 mm scale. Use the positive square root of the ellipse matrix times its transpose to carry the skin forward without adding a free spin. Interpolate by natural cubic splines. Scale the transverse coordinates to preserve the original polyhedron volume at every 100 µs endpoint to relative error below 10⁻¹². For the width test multiply transverse coordinates first by 1 ± 0.25 (u² − 0.5), with u the original transverse coordinate in radii and a linear ramp over 2 ms. The side projection is unchanged. Peak half-widths are 35.17, 39.23 and 43.09 mm.

## Lower edge in the film

The V3 readings identify the **combined** underwater edge. A material angle cannot be isolated there. I used the rightmost intersections 20 and 40 px below the stripe for the same chord in each view. Undo the stripe roll (slope .008349) and place the computed points at .3897 mm/px underwater, versus .44205 in air. The flat-wall estimate changes both horizontal and vertical scale. It changes which depths the chord samples. Multiplying an angle by a refractive index would be incorrect. Alternate magnifications of 1.112 and 1.169 test this assumption. Frame zero for impact is 38, or 0.177507 ms after release in Rodin.

|Frame|ms|Film edge and reading interval|N4 skin|N4 combined|
|---:|---:|---:|---:|---:|
|43|2.5|23.1° [19.4,28.5]|24.0°|24.9°|
|44|3.0|32.1° [25.6,42.5]|27.8°|27.8°|
|46|4.0|30.6° [24.5,40.0]|29.4°|29.4°|
|50|6.0|37.7° [29.2,51.6]|33.5°|33.5°|
|54|8.0|42.5° [32.1,59.4]|39.8°|39.8°|
|57|9.5|55.3° [40.0,79.1]|38.6°|38.6°|
|58|10.0|53.4° [38.8,76.4]|27.9°|37.2°|
|66|14.0|49.9° [36.7,71.1]|absent|24.6°|

![Underwater chord angle at each readable frame, with film reading error and two computed boundaries](q9-edge.svg)

Add the two horizontal endpoint allowances before taking the arctangent. Frames 38–42 lack the chord. The central reading is steeper at 44, but both 43 and 44 overlap the computed chord. The late separation of the curves persists even when the computed ball no longer reaches the deeper row. That is a difference in the visible boundary. The published 29.9–31.9° band at 6 ms and the earlier 24.35° result concern the separate 24° incidence comparison and a chord chosen by contact.

