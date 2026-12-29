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

## Matched fine W2 and ledgers before launch

The .04 R/.01 matched pair completed. Original and stiff M1 respectively gave horizontal velocities 52.748737 and 52.749460 m/s, vertical velocities 2.287071 and 2.286362 m/s, angles 2.482666 and 2.481863°, crossing times 2.028352 and 2.028433 ms and depths .431147 R for both. The result passes the matched reproduction allowances. The calculations need not agree with the measurement. R3 repeated the oblique and coarser W2 results on M3 with identical records in all common stiff fields.

The first nonlinear balance test stopped before its first accepted step. After separating the material film impulse from the coupled pressure step, all four 10 m/s vertical balance checks ran to 3.144 ms. The nonlinear material pressure and film solves reached their limits of 1e−6 and 1e−10 or better. Across the 15 accepted entry controls the largest scaled volume, x and z momentum, water energy and combined energy residuals were 1.12e−10, 5.86e−12, 5.44e−12, 7.48e−11 and 7.66e−11. Relative material momentum was below 6.30e−8. The 40 ms P1 free integrations with affine initial velocity gave 60.467 Hz dry, 46.083 Hz with the computed flooded quadrupole and 45.962 Hz with analytical inertia. The full P1 material can deform in other modes in these tests. The fluid inertia is restricted to that one surface harmonic.

Proceed with the twelve fixed launches on M3. No shot data were used in the verification changes.

## Additional control details

At centred-difference perturbations 1e−5 and 1e−6 the relative stress derivative errors were 4.23e−8 and 4.24e−10. The corresponding integrated volume errors were 2.14e−10 and 5.53e−11. Across the three 40 ms affine excitations the maximum relative energy drift was 4.33e−8. The peak stiff displacements were 7.97e−10 R on the oblique test and .000288 R in fine W2. The latter includes rotation. Its vertical compression stayed below 1.04e−10.
