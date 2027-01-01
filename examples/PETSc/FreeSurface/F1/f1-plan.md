# Can water follow the folded skin?

Start from skipping-ball-fold at 84cbbc5e0. The S3 outcomes and Z4 loads are known. Use no exit or force data to adjust the solver. Keep earlier archives read only. Use job 2137607 on kraken-c12, local scratch and physical cores grouped by allowed memory domain.

## Evidence first

Inspect the published Belden images and supplemental video around impact. Distinguish the projected outline, water line and actual underside. In all 32 archived S3 V2 histories compare first accepted multiple hits with the first water sample. Separate ball mesh, pitch, step, shell and law. Report only location information recoverable from the records. A multivalued radius need not imply material contact. Do not run a new shot to fill a gap.

## Candidate

Use the material triangles as an internal boundary. Start with a fitted tetrahedral water mesh. A fold can intersect a line many times. Give separate water elements independent velocities and split pressure support across disconnected pieces. Test a conservative moving mesh first. On loss of connectivity or quality try local replacement or a background cut with explicit open faces. Account for the swept volume, small supports and donor mixing. Neither a single height (Z6) nor an outgoing ring (Z7) is assumed.

Use Rodin finite elements for the pressure impulse and inertia. Pair wall flux and force by transposition. Require nonnegative pressure, release at zero pressure under vent and no net pull. Check work using actual velocity changes. Keep S3 solid parameters, constrained response, pressure iteration and film impulse tolerances for coupling. A prescribed wall test alone cannot establish that coupling.

## Order and decisions

1. Check geometric conservation, volume and momentum, including reservoirs, on moving and folding boundaries. Include S2's shear from 0 to 4 and back and its three hits at .375, .625 and 1. Check splitting, reconnection, distinct states and vanishing small cells. Seek roundoff closure, reject errors over 1e−10 in unit scales. Test a pressure impulse with an exact solution, check pitch and time separately, require the correct limit and energy inequality. Report individual failures and test alternatives on the same examples. Require accepted fluid and solid work and the S3 balance checks before a shot.
2. Use Z4's inferred sharp cap, R = 29.64 mm, mass .537 kg, rim radius 22.225 mm, 2, 4 and 6 m/s. Compare all 5, 9 and 13 complete fifths in tU/R. Require errors ≤ max(.08,.20 measured), mean errors ≤15% through one and over the full overlap, changes ≤ max(.05,.10 measured) under pitch, step and tank changes. Retain the Z4 balances. Then use S2's oblique 3.5 mm sphere at (30,0,−10) m/s to 10.5 μs. Mean brake .10584 ±30%, lift 1.470 ±20% N. Pitch and step changes below .015876 and .147 N.
3. Compare A vent to S3 at matched settings. Use its loaded endpoint followed by a 2 ms gap with upward velocity and bottom clearance. Give signed differences, including water losses. Require the same event, valid budgets and S3 numerical stability before V2. Cross .0625 and .05 R with 50 and 25 μs on N4 at 4 R, check 8 R and N6 separately at .0625 R and 25 μs.
4. Only after these checks run V2 vent on that grid. Follow S3 to 30 ms with the 2 mm gap. Fit 25 centre positions with intercepts from 16 to 28 ms after ballistic tangency. Divide slopes by incident horizontal and downward speeds. Use S3's .020 range and independent change limits and the original optical bands. No extrapolation across a failed step. If blocked, identify the first failed condition with a reproducer and give the scope of any verified component.
