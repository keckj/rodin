# What can be seen

[Belden et al., Fig. 1b](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-f1.jpg) shows flattening at 3 ms, a spray curtain at 9 and 15 ms and emergence by 25 ms. Panels c and d illustrate how the cavity and solid can overlap in projection. The authors give 22 m/s and 32°. V2 uses the optical estimate of the same approach, 21.32 m/s and 31.91°. The two speeds describe one experiment.

I inspected [Supplementary Movie 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s2.mov) from frame 38 through 65 and each frame from 45 through 50 (playback 3.000–3.333 s). The existing exposure registration matches the five panels to frames 38, 44, 56, 68 and 88 at 0.5 ms per frame. The first computed folds fall about 3.27–5.52 ms after ballistic tangency. The right edge rounds upward while the sheet spreads above it. The dark region below the stripe continues into the cavity. I cannot follow a material boundary into and back out of a recess. Neither an overhang nor water underneath one is resolved. A side view can hide an off-axis fold.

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

For vent at .0625 R, 25 μs and 4 R, changing the ball advances detection by 1.150 ms. At first detection the centre is .762 and .624 mm above the plane, the bottom 26.949 and 23.917 mm below. Vertical compression changes from the N4 value in the table of records to 25.0% on N6. The radial spreads .1171 and .0953 R include the full span of corrected hits. Neither measures the thickness of a liquid layer. The half skins have 192 and 432 triangles. Mass changes from 67.998 to 69.413 g.

All four laws on N6 give 3.450–4.175 ms. All N4 settings give 5.150–5.700 ms. Ordinary samples lag by .050–.450 ms. The geometry is sensitive to the solid mesh. The 1e−11 R coincidence tolerance is far smaller than these separations. S3 writes connectivity to skin.dat and aggregates to trace.csv. It retains neither vertex positions nor the identity, direction or wetness of each hit. Centre and bottom locate the ball only. A reversed cone proves loss of the radial representation, without establishing self-contact or a physical fold. The previous loading remains a possible cause.
