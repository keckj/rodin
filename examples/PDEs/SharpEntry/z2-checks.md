# Pre-entry checks

The reference element executable interpolates six quadratic polynomials with Rodin H1 and assembles the three symmetric component forms for each metric shape by order-four quadrature. Each fitted quadratic triangle contributes their contraction with the nodal values of 2πr |J| J⁻¹ J⁻ᵀ. The same mapped operator is used throughout. The steady dipole has its analytical trace at s=6, prescribed translation on the sphere and no prescribed tangential velocity. Evaluate Cp from the squared relative tangential speed at four Gauss points per panel. The rest case is a half sphere under a flat surface with G=.01.

|Intervals per quadrant|Mass minus 2π/3|Max Cp error|Signed drag coefficient|Hydrostatic force error/G|Momentum defect|
|---:|---:|---:|---:|---:|---:|
|10|−9.04e−4|.01147|−4.45e−6|−3.98e−6|3.61e−6|
|20|−6.01e−5|.00308|4.59e−7|−2.49e−7|−3.44e−7|
|40|−3.86e−6|.000789|−4.99e−8|−1.56e−8|−2.66e−8|
|80|−2.43e−7|.0001995|9.77e−10|−9.73e−10|−1.83e−9|

The rest potential is identically zero. For unit downward acceleration from rest solve for χ with zero trace at the equatorial free plane and rigid outer tank. Compare zᵀKχ to the signed pressure forces on the water at sphere and tank. The last column gives the difference. Compare χᵀKχ to the upward reaction, the second time derivatives of energy and work at rest. The largest discrepancy was 3.11e−14. These checks cover an instantaneous acceleration. Finite-time entry requires separate balances.

For unit radius, depth and gravity in a cylinder with impermeable sides and bottom, initialize elevation J₀(kr) and zero surface potential with the first positive root of J₁ as k. Frequency √(k tanh k)=1.95655517. Advance the consistent surface mass and harmonic flux equations by RK4 for ten periods. Infer frequency from the unwrapped argument of the mass projection of η−iωφ. Track the potential plus kinetic quadratic energy throughout.

|Radial panels|Steps per cycle|Relative frequency error|Max relative energy drift|
|---:|---:|---:|---:|
|4|160|1.529e−3|9.00e−8|
|8|320|6.981e−5|2.57e−9|
|16|640|4.676e−6|7.97e−11|
|32|1280|3.020e−7|2.49e−12|

The linear check fixes the domain, so it tests the harmonic flux and energy pairing separately from remeshing. All checks use Check.py. The raw output is logs/unit5.txt.
