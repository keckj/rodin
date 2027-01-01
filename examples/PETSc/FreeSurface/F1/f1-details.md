# What can be seen

[Belden et al., Fig. 1b](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-f1.jpg) shows flattening at 3 ms, a spray curtain at 9 and 15 ms and emergence by 25 ms. Panels c and d illustrate how the cavity and solid can overlap in projection. The authors give 22 m/s and 32°. V2 uses the optical estimate of the same approach, 21.32 m/s and 31.91°. The two speeds describe one experiment.

I sampled [Supplementary Movie 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s2.mov) every third frame from 38 through 65 and inspected each frame from 45 through 50 (playback 3.000–3.333 s). The existing exposure registration matches the five panels to frames 38, 44, 56, 68 and 88 at 0.5 ms per frame. The first computed folds fall about 3.27–5.52 ms after ballistic tangency. The right edge rounds upward while the sheet spreads above it. The dark region below the stripe continues into the cavity. I cannot follow a material boundary into and back out of a recess. Neither an overhang nor water underneath one is resolved. A side view can hide an off-axis fold.

## What S3 computed

[All 32 records](f1-fold.csv) and [time comparison](f1-fold.svg). Times in ms from initialization. Water means the first ordinary support or predicted corner flag. The other column uses accepted endpoints including reversed-face probes. The last accepted sample before each flag brackets detection only.

|Vent pitch|Step μs|Ball|Shell|Endpoint|Water|
|---|---:|---|---:|---:|---:|
|.10|50|N4|4|5.550|5.750|
|.10|25|N4|4|5.525|5.625|
|.0625|50|N4|4|5.400|5.600|
|.0625|25|N4|4|5.325|5.700|
|.05|50|N4|4|5.300|5.550|
|.05|25|N4|4|5.300|5.475|
|.0625|25|N4|8|5.275|5.400|
|.0625|25|N6|4|4.175|4.375|

For vent at .0625 R, 25 μs and 4 R, changing the ball advances detection by 1.150 ms. At first detection the centre is .762 and .624 mm above the plane, the bottom 26.949 and 23.917 mm below. Vertical compression changes from 11.5% to 25.0% on N6. The radial spreads .1171 and .0953 R include the full span of corrected hits. Neither measures the thickness of a liquid layer. The half skins have 192 and 432 triangles. Mass changes from 67.998 to 69.413 g.

All four laws on N6 give 3.450–4.175 ms. All N4 settings give 5.150–5.700 ms. Ordinary samples lag by .050–.450 ms. The geometry is sensitive to the solid mesh. The 1e−11 R coincidence tolerance is far smaller than these separations. S3 writes connectivity to skin.dat and aggregates to trace.csv. It retains neither vertex positions nor the identity, direction or wetness of each hit. Centre and bottom locate the ball only. A reversed cone proves loss of the radial representation, without establishing self-contact or a physical fold. The previous loading remains a possible cause.

## Computed controls

All numbers below use test units. The [table](f1-table.csv) covers the 239 cases in the final matrix, including rejected attempts. The [methods](f1-methods.md) define the operators and exact data.

### Pressure and moving wall

In the unit cube the integrated wall impulse is 1 to 2e−14 with both spaces. On the coarsest grid nodal pressure leaves a positive face flux defect .01621. Face pressure lowers it to 4.38e−16.

|Divisions per axis|Face impulse RMS error at wall|Cell velocity RMS error|Work error|
|---:|---:|---:|---:|
|3|.0039960|.05182|.005449|
|6|.0010405|.02777|.001322|
|9|.0004816|.01873|.000585|

The accelerating piston gives total impulses .170625, .182031, .187695 and .190518 for 4, 8, 16 and 32 steps at both 3 and 5 divisions. The exact value is .193333. The error roughly halves with the step. With a last wetted layer of thickness 1e−3, 1e−6 or 1e−9 the plug velocity agrees with the prescribed interval speed to 1e−15.

### Prescribed fold and divider

The independent S2 ray test and the fitted tank give hit parameters .375, .625 and 1 at peak shear. Retaining only the last hit would lose .767491925 volume per steradian of available space. This is a geometry check. Filling that space is a separate question.

All six nodal cycles overfill. Across the 12 face cycles with and without transfer correction, maximum step errors are 4.69e−17 in swept volume, 1.32e−15 in water volume, 2.45e−15 in pressure momentum and 1.64e−16 in transported momentum. The largest end volume defect including outflow is 2.14e−14. Excess filling is at most 5.56e−15. The pressure and mixing energy identities close to 2.45e−15 and 3.82e−16. Both losses stay positive. Minimum pressure impulse is zero.

|Face scheme, wall work over a cycle|8 steps|16 steps|32 steps|
|---|---:|---:|---:|
|n = 1|2.69562|2.95680|3.06030|
|n = 2|2.22648|2.49631|2.60975|

The work still varies with pitch and step. These cycles establish conservation only. Partial filling can hide where water lies.

At n = 2, 3, 4 and 6 the divider separates the two pressure solves. Doubling the initial velocity on the right leaves the left pressure and velocity unchanged. At n = 4 the mean impulses on the two sides are .520388 and .130327. The divider transmits zero volume when inserted. The first reopening transfers 6.4494e−5 in absolute volume across the former seam. This uses a prescribed topology change.

### Instantaneous recoil

With 2, 4 and 6 radial intervals around the flooded N4 half-ball the upward impulses are .286761, .276956 and .274885. Of 192 triangles, 120, 124 and 124 carry positive pressure. Maximum errors are 1.67e−16 in horizontal and vertical momentum, 4.17e−16 in solid work and 5.56e−16 in combined energy. The test stops at the impulse on the undeformed skin.

### Two failures of a single fraction

1. A wet plug can cross a dry outlet layer. The capacity correction restores the right export down to thickness 1e−9. Move the dry layer to the piston and start the water at rest. At n = 4, gap .001 and step .025 the export is again .024 to 1.43e−16, yet the impulse is zero instead of one. In a longer approach across .25, the 32-step n = 4 run accumulates .07710 impulse by the end of the approach. Its final .99917 hides the timing error. Splitting at known planar contact recovers unit impulse.
2. With three separated layers, identical cell fractions, velocities and vertex distances give the same answer for two different first plugs. At n = 4 the bulk solver gives .129489 for both. The exact impulses differ by .117157. Fitting each piece recovers both to 2.23e−15 over all three pitches. A change to the bulk pressure solver alone cannot recover the missing information.

## The first invalid sharp update

Use n = 2 and Δ = 1/128. In the first step 16 wall triangles release and no interior faces separate. A nonpenetrating shared linear trace misses at least .000325986 volume on one face in the linearized fit, 17.94% of the largest requested gap. Adding a separate vertex inside each opening fits every volume. The original rim stays on the wall.

On the next step three free triangles meet at that vertex. Matching their swept fluxes independently inverts a tetrahedron. Pooling them preserves the net volume but leaves a flux error on individual triangles.

|Two equal steps|Minimum signed volume ratio, individual fit|Maximum local flux error, pooled fit|
|---|---:|---:|
|1/128|−.257919|5.096e−4|
|1/512|−.198957|8.642e−5|

Adding one centroid per free triangle keeps positive volumes at 1/128. Two new points then cross the wall. Quartering only the second step clears the new points. A separate check on the velocity along the rim still fails.

### Reproduce the crossing

Use runs/moving/substep-substep-2-1024, with second step Δ/1024. In the [48 free faces](f1-witness.csv), take face 2495 of tetrahedron 2897. Its rim joins vertices 275 and 285. Both incident material triangles lie in the same plane. The unit normal into liquid is approximately (−.99805, 0, .06238). Relative normal speed changes from −.905416 to +3.086794 along the edge. A midpoint test would miss the closing part. One eighth along the edge, at (−1, .0625, .5625), the speed is −.406390.

The CSV gives a point strictly inside the water, with weights 1e−8 on the free vertex and 1e−9 on the opposite vertex and the remaining weight at that eighth point. Advance it by τ = 7.62939453125e−8 at (.436997761, .190233847, .477034701). Use full CSV precision. For the advanced coordinates undo the solid motion by replacing x with

    x − 8(Δ + τ) (max(0, z − .5) − 1/16).

The result has 0 < y < 1 and both |x| and |z| below 1. Its smallest margin to the solid boundary is 3.04707e−8. The velocity thus predicts motion into solid even though the fitted patch flux error is below 3.13e−18. No such step was accepted. There are six confirmed crossings on n = 2 and two on n = 1 at this step ratio. Only coplanar neighbours count. The test gives a lower bound on crossings.

|Edge reaction on n = 2|Total|Without adjacent pressure|Confirmed crossings|Worst sampled speed|
|---|---:|---:|---:|---:|
|None|0|0|6|−.406390|
|Unrestricted|.149760|.090895|0|+.038150|
|Pressure support required|.040525|0|6|−.640421|

The restricted version still predicts penetration of 4.8361e−8. All 84 refined and shortened trials fail at least one test. The reaction test is a discrete interpretation of vent on this mesh. It does not rule out a finite pressure patch forming at recontact. The unresolved step is to locate that patch and update pressure, water velocities and the interface consistently before transfer. Changing the support rule or accepting the pooled error would bypass verification.
