# The saved window failure is repaired

The first E2 candidate is unchanged. Before committing a translation, the solver checks every tetrahedron for a strictly positive signed determinant, checks the original wall labels and all box bounds, tests surface crossings, and checks the gap to the sphere at its translated position. If the candidate fails, it restarts from copies of the input positions and velocities, decreasing the taper width by one column. The last choice damps only the new rear wall. Each candidate uses the same weight for displacement and velocity. If all choices fail, restore the input, leave the origin in place and defer the shift. Insufficient forward clearance stops the run. No shift was deferred in the W7 tests.

## Saved geometry and controls

The [replay](r1/r1-replay.json) checks connectivity and reproduces all recorded coordinates. Before the shift the minimum determinant was +.0002652734 in radius units cubed. The 1.5 R taper inverted cells 1965, 1967 and 2020, with minimum −.00559105. E2 repair instead left cell 2955 at −.00219448. The accepted 1.25 R taper has no inversion and restores the incoming minimum. The repair preserves orientation, without a lower bound on element quality beyond positivity.

These snapshots have no velocity field. For the map test, set each non-wall component to one plus the sine of the corresponding coordinate in code units. Zero the fixed components. Integrating the piecewise linear velocities independently over all tetrahedra on both halves gives the same net exchange as the nodal ledger to within 1.77 × 10⁻¹⁸ kg and 3.21 × 10⁻¹⁷ N s. Transverse momentum cancels by reflection.

The E2 shallow .075 and .05 R controls match for 41 states each. The short translating control matches for 201 states, and the .25 R, .75 µs history matches all 2448 saved W7 states through the state just before the failed shift. Exclude only elapsed wall time from the history comparison.

## W7 at 56.78 m/s and 10.23°

The first .1875 R runs inverted near the sphere during mesh motion, after accepted states at 1.8105 ms and 1.9590 ms. Both had immersed already. On meridional motion I added a second retreat only when a tetrahedron is still inverted before measurement. The fallback carries the near field by the prescribed rigid displacement and tapers that displacement to zero away from the sphere, leaving constrained wall coordinates fixed. It retains the same mesh, gap, moment and energy tests. Both histories match through the entire previously accepted prefix, 1208 and 2613 states respectively. See W7-rescue in [the table](r1/r1-table.csv). The original failures are also present.

All four trajectories below reached 2.2005 ms. Immersion requires 100 µs descending after full submergence with over one radius of bottom clearance. The bottom depth and vertical speed are reported at the time limit. Exchange is cumulative over the full reflected domain. Positive means added to water kept in the calculation. It includes the departing slice, taper, repair and new slice. It is not the impulse on the ball.

|h/R|Step µs|Immersion ms|Depth/R|Vertical m/s|Shifts|Net kg|Net x N s|Net z N s|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.25|1.50|1.155|2.6168|−.770|101|5.514e−5|.000278|−.10737|
|.25|.75|1.170|2.6257|−.986|101|7.046e−5|.000389|−.10711|
|.1875|1.50|1.089|2.7097|−.493|137|−1.736e−6|.000990|−.11508|
|.1875|.75|1.08675|2.7850|−.044|136|6.316e−5|.000427|−.10669|

Only the .25 R, .75 µs run needed a shorter taper, at interval 2447. For the four completed runs, the nearest tapered vertex was at least 1.482 R behind the centre. The slowest descent at cutoff is close to a turn. These runs agree with the reported direct entry through immersion. They do not determine the ultimate motion. Poor quality warnings remain in the table.

## Binary comparison

I repeated the control comparison with identical checkpoint instrumentation in E2 and R1. At every accepted state I recorded time, origin, centre, velocity, angular speed, accumulated impulse, shear and normal impulse, all node coordinates, velocities and lumped masses in binary64. Each pair is byte-identical across 38,660,704, 100,294,528, 28,165,728 and 343,033,344 bytes respectively in the order above. See [the verification log](r1/r1-bits.txt).

The first instrumentation check stopped in the derived closure column. The binary state comparison checks all its operands. I recorded this diagnostic separately. Its maximum difference was 1.29 × 10⁻¹⁹ N s on the short control and 6.26 × 10⁻¹⁸ N s on the W7 prefix. The ordinary uninstrumented CSV controls match including closure, excluding elapsed time. The comparison above uses PETSc_Fresh after a full rebuild. An earlier build had reused an E2 object and is excluded.
