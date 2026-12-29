# S1 first rigid comparisons

Both matched tests passed. The executable M1 solves the linearized P1 macroelement equations at 10¹⁴ Pa for deformation and the L1 recoil equation for centre motion. Original is the unchanged L1 executable built before separating out Water.h. Both use scheme 35 without shear. The numbers below are computed.

|Test|Original|M1|
|---|---:|---:|
|10.5 μs mean brake, N|.113915897|.113915887|
|10.5 μs mean lift, N|1.233922697|1.233922571|
|W2 at .08 R, horizontal m/s|52.460163|52.460161|
|Upward m/s|2.311635|2.311637|
|Angle, degrees|2.523083|2.523084|
|Time, ms|2.0953993|2.0953990|
|Maximum depth, R|.4494660|.4494660|

Oblique inputs are .025 R, 80 steps, 3 R. The W2 comparison uses Δt U/R=.02 and 4 R at the first ascending crossing. The .08 R result differs from the finer L1 .03333 R/.005 horizontal value 52.7832 m/s. A matched .04 R/.01 comparison is running separately. The measured W2 speed and angle are 50.86 m/s and 2.68°.

The prescribed rotating spheroid retained at least .147929 of each initial capacity across 10,350 supports. Independent triangle integration gave maximum normalized swept and uniform-state differences 6.26e−14 and 7.38e−14. Final relative capacity drift was zero. The static discrete head check reached maximum speed 6.385e−12 and water volume residual 1.345e−13.

Dry frequencies were 60.45193 Hz on E1 P1 N4 and 58.72306 Hz on Q2 N4 versus 58.66785 Hz analytically. With imposed exact outer data the linear pressure coefficients for degrees one and two were .488738 and .320783 at .10 R and .495865 and .329215 at .05 R versus .5 and 1/3. Projecting the water inertia onto the dry mode gives P1 46.598 Hz and Q2 45.787 Hz, compared with 46.480 and 45.675 using analytical inertia in the same one-mode calculation. These estimates hold mode shape fixed. The pressure test uses only the represented solid angle and excludes the prescribed boundary nodes from the projection.
