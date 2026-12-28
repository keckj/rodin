# Does the ball explain V2?

**No tested input brings V2 to the film.** In the standard orientation the finer solid still exits too fast and too flat. Using the original element at N=12, increasing the modulus or doubling viscosity adds braking but removes lift. The error in direction remains even when the speed is close. No physically supported input meets both limits on both water grids. I did not calibrate or run A or B for Q9.

|V2 comparison|Braking, m/s|Lift, m/s|Speed, m/s|Elevation|
|---|---:|---:|---:|---:|
|Film, inferred from motion|9.50|17.94|10.749|36.89°|
|Rodin N=4, .20 R, 100 µs|7.750|17.367|11.905|29.61°|
|Rodin N=12, .20 R, 100 µs|7.630|17.404|12.028|29.49°|
|Rodin N=12, .20 R, 50 µs|7.145|17.457|12.478|28.60°|
|Rodin N=12, .15 R, 50 µs|7.246|17.375|12.349|28.49°|

The film readings at fixed scale span 10.72–11.04 m/s and 36.61–37.61°. The centres are different observables, a fitted outline on film and a mass centre in the calculation. The three N=12 nominal velocity errors are 1.947, 2.406 and 2.326 m/s respectively. The two standard grid results repeat on the second node.

**The [camera control](BallView.md) failed.** Replaying the recorded skin gives 7.757 and 17.374 m/s. Reconstructing that same shot from degraded views already gives 9.483 and 20.257 m/s by 14.2 ms, still loaded. The allowed errors were 0.40 and 0.20 m/s. Changing the unseen width alone spans 1.016 and 1.996 m/s. I stopped before imposing a filmed surface. In frames 43 and 44 the refracted film edge spans 19.4–28.5° and 25.6–42.5°, including the computed skin at 24.0° and 27.8°. The visible edge can include the cavity.

**The [quadratic solid](QuadraticBall.md) failed the joint 5% check.** Pressure stability, patch, mode and dry rebound were satisfactory on the reference tests. Under the Q3f follower pressure, rotating N=8 changes attack by 10.71% with the triangle skin. Several fine replays stalled. Even with curved pressure integration, rotation at N=10 changes momentum by 6.00%. No pair passes both refinement and rotation. N=12 linear is the specified fallback, with orientation uncertainty still open.

**The [input sweep](SolidShots.md) does not identify a cause.** At twice the modulus on .20 R the computed 10.654 m/s is close to the observed speed, but elevation falls to 26.88°. Three times nearly recovers braking there and loses 2.83 m/s of lift. The [material evidence](SiliconeModulus.md) supports testing an intermediate modulus and a twofold limiting scenario in a related model. Neither is an impact measurement for V2.

**All 14 primary N=12 runs finished.** The last zero-viscosity trajectory survived the power loss and reached 30 ms on Kraken. Without viscosity the standard grids give 12.530 m/s at 29.70° and 12.763 m/s at 29.04°. The extra .20 R control at 50 µs gives 12.925 m/s at 28.81°.

![Exit speeds and elevations for each input against the fixed-scale film readings](q9-exits.svg)
