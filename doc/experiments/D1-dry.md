# Dry silicone drops

**The plate test failed at all three heights.** The width after recoil stayed too large. Per the plan, I stopped Set S here. The vertical water-entry curves remain untested.

The observations are the square markers of [Hurd et al., Fig. 12b and Appendix A](https://arxiv.org/pdf/1704.01540#page=18). I read the 100 mm caption and used the nearest Table 1 row, R = 48.7 mm. The authors describe moulding silicone and do not say whether these specimens had a cover. The model assumes a bare surface. The compression fit gives the equilibrium stiffness. The dry free-oscillation fit starts at peak stretch. A drop calculation must also predict how the ball gets there. I used the three Fig. 12 heights and inferred impact speed from free fall, with zero spin. Plate friction, release speed and repeat scatter were unavailable. I excluded Fig. 7 speeds.

## Observations

Width is horizontal extent divided by diameter. Lag runs from maximum spread to the first broad minimum. The reading allowances are about 0.02 in width ratio and 2 ms in time. The frozen readings below were checked against 132 square centres extracted from the public figure. The slight difference in height between the highest dry drop and the Methods water drop is retained.

|Height (m)|Peak|First minimum|Lag (ms)|
|---:|---:|---:|---:|
|0.53|1.338|0.896|22|
|1.53|1.627|0.828|28|
|2.26|1.663|0.793|30|

## Rodin calculations and errors

N = 8, maximum step 10 µs, plate penalty 400 G/R. Signed errors are calculation minus observation. The final column uses all readable markers in the first 50 ms, aligned only at maximum width. No time stretching or amplitude scaling.

|Height (m)|Peak|Error|Minimum|Error|Lag (ms)|Error (ms)|RMS width error (points)|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.53|1.318|−0.020|0.963|+0.067|28.46|+6.46|0.063 (26)|
|1.53|1.512|−0.115|0.905|+0.077|25.20|−2.80|0.085 (25)|
|2.26|1.581|−0.082|0.885|+0.092|22.39|−7.62|0.095 (26)|

![Measured widths and the finest finite-element histories for the first 50 ms after maximum spread](d1-dry.svg)

The 0.53 m peak passes the 0.05 amplitude test. Its minimum just misses it and that individual verdict is sensitive to reading error. The 1.53 m peak misses by more than twice the allowance. Only the 1.53 m lag is within 5 ms. The gate requires every test at every height.

## Numerical checks

For each height the entries below give peak / minimum / lag in ms. The 20 and 10 µs steps were maxima, with up to 10 halvings per interval. All 27 trajectories ran through 80 ms. The main 2.26 m result needed 177 step halvings in total. The smaller two drops needed none at N = 8, 10 µs and 400 G/R.

|N, step, penalty|0.53 m|1.53 m|2.26 m|
|---|---|---|---|
|4, 10, 400|1.309 / 0.962 / 28.77|1.523 / 0.901 / 24.93|1.606 / 0.882 / 23.86|
|6, 10, 400|1.319 / 0.964 / 26.23|1.515 / 0.907 / 25.84|1.597 / 0.910 / 22.42|
|8, 20, 400|1.318 / 0.963 / 28.56|1.512 / 0.905 / 25.28|1.581 / 0.885 / 22.07|
|8, 10, 400|1.318 / 0.963 / 28.46|1.512 / 0.905 / 25.20|1.581 / 0.885 / 22.39|
|8, 10, 800|1.318 / 0.964 / 28.80|1.518 / 0.905 / 25.57|1.609 / 0.880 / 24.50|

The N = 6 to 8 change in the high-drop minimum is 0.0256, slightly over the 0.025 stability allowance. Time refinement changes the N = 8 peak and minimum by less than 0.001. Doubling the plate penalty changes the high-drop peak by 0.0274 and reduces maximum nodal overlap from 10.55 to 5.18 mm. At 400 G/R even the low and middle drops have 2.57 and 4.88 mm overlap. The mixed method constrains mean volume per brick. Local determinants at N = 8, 10 µs and 400 G/R span 0.71–1.14, 0.46–1.69 and 0.42–1.96 respectively. The worst difference between perpendicular width estimates reaches 0.026 on the highest drop. These are substantial numerical limitations. This rejects the tested prediction and leaves the separate contributions of contact, discretization, material law and experimental inputs unresolved.

The half-ball model uses quadratic displacement, cellwise pressure, 64 G unresolved volume stiffness and degree-six plate quadrature. I used a frictionless plate and the parameters in the plan with no extra dashpot. For m = 1, the transient branch evolves inverse plastic C at each quadrature point by explicit midpoint, symmetrized and normalized to unit determinant. Stress uses the isochoric deformation. History advances on acceptance only. The single-point equibiaxial initial rate is 53.8122/s versus 53.8128/s from Eq. A23. That checks the rate in one deformation. It does not validate the drop. Nonlinear tolerance was 10⁻¹⁰ with 160 iterations per attempt.
