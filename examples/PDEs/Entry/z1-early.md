# Early vertical impact and unit checks

At prescribed 6 m/s the finest first fifth gives .93134 against .93395 for the corrected Shiffman–Spencer derivative and .84680 measured at finite mass. The first .005 is much less secure. These are averages from tangency to the indicated time in Ut/R. The caps are in R/U. The advective and donor checks shorten some steps, particularly on the finest grid. The last column gives accepted steps.

|First radial pitch|Cap|.005|.01|.02|.05|.1|.2|Steps|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Wagner leading term| |.31188|.44106|.62376|.98625|1.39476|1.97249| |
|Corrected derivative| |.18160|.29808|.44292|.66048|.82061|.93395| |
|.04|.001|.20253|.29487|.49560|.73878|.86401|.90983|200|
|.04|.0005|.22491|.28632|.51771|.75260|.87124|.91261|400|
|.04|.00025|.23384|.29298|.54242|.76412|.87731|.91420|800|
|.02|.001|.21607|.35479|.50698|.70426|.84928|.90909|200|
|.02|.0005|.23359|.37387|.50892|.71162|.84793|.91024|400|
|.02|.00025|.24582|.38846|.49385|.71541|.84572|.91095|800|
|.01|.001|.24343|.36230|.50196|.70190|.83798|.92040|217|
|.01|.0005|.27181|.37759|.51415|.70891|.84092|.91970|400|
|.01|.00025|.28574|.38861|.51969|.71285|.84268|.91963|800|
|.005|.001|.24418|.36831|.50351|.70072|.84708|.93191|575|
|.005|.0005|.26637|.37512|.50649|.70075|.84698|.93281|584|
|.005|.00025|.27440|.38174|.51228|.70262|.84701|.93134|800|

The cumulative Wagner mean is 8√(3τ)/π. At .005 the last result is 12% low. The small-time leading term is not a radius-scale target. The last two spatial changes at .2 with cap .00025 are +.00868 and +.01171, too few and growing for an asymptotic order. The last time change is −.00147. Projection and mixing sums on .01/.0005 to .005/.00025 drop from .02726 to .01807 and .04641 to .04252. At fixed .005, mixing rises from .04145 to .04252 when the cap halves. Check this distinction over the radius.

## Exact checks

The impulse solve uses the exterior dipole trace cos(θ)/(2s²) at s = 8. The meridian extends to the upper pole or stops on the equatorial zero-potential plane. With n = 20,40,80,160,320 intervals per quadrant and radial increments proportional to s, the signed errors in added mass against 2π/3 are −.00937242, −.00242651, −.000617105, −.000155591 and −.000039063. Against π/3 the errors are half as large. Both have observed orders 1.95, 1.98, 1.99, 1.99. The full-domain residual norm stays below 4e−13. This tests the base P1 stiffness, independently of stabilization.

With the free level at the equator and U = 4 for scaling, use ten .001 steps at n = 40,80,160,320. The errors in mean upward force against (2π/3)gR/U² in units ρR²U² are −1.835e−6, −4.587e−7, −1.147e−7 and −2.866e−8, order 2.00 throughout. Maximum speeds are 6.08e−10, 2.74e−10, 1.56e−10 and 5.73e−11 in U, apparent orders 1.15, .82 and 1.44 at solver tolerance. The initial open pressure boundary failed the work gate (−3.60e−8 first-step loss on the finest grid). The replacement prescribes undisturbed far velocity and balances hydrostatic face differences. Both changes were made together.

For a layer from r=1 to 1+w(z), 0≤z≤1, exact volume is π∫(2w+w²) dz. Constant unit velocity gives energy V/2 and each energy error is half the signed volume error below. Each order is log₂ of the ratio of successive absolute errors. a is in R. The mesh spacing halves at each column.

|w|a|.04|.02|.01|.005|Orders|
|---|---:|---:|---:|---:|---:|---|
|a|.125|.001122|−.000589|−.000161|−.0000388|.93, 1.87, 2.06|
|a(1+z²)|.125|.001326|−.000513|−.000146|−.0000343|1.37, 1.81, 2.09|
|a|.0025|.000653|.0000917|−.0000623|−.0000498|2.83, .56, .32|
|a(1+z²)|.0025|.000656|.00000996|−.000104|−.000117|6.04, −3.38, −.17|

The direct MMG reconstruction and constant field transfer fail the energy allowance. This test leaves open a constrained remeshing algorithm. Use the fixed-connectivity method in the [plan](z1-plan.md). The first early series and diagnostic replay failed at both fine pitches at the same steps. One old support mass was 2.50e−309 before the nonfinite update. With unpressurized fills below machine epsilon/100 booked as outflow, all cases complete and total deleted volume stays below 6.5e−15 per early run.

## Later check from the prescribed radius histories

The original early comparison above was recorded before the full runs. Reintegrating the subsequently added released sphere histories gives the following cumulative means.

|Pitch|Cap|.005|.01|.02|.05|.1|.2|
|---:|---:|---:|---:|---:|---:|---:|---:|
|.005|.000125|.27784|.38596|.51506|.70325|.84718|.93098|
|.0025|.00025|.27487|.37993|.50720|.70225|.85458|.94028|
|.0025|.000125|.28152|.38460|.50819|.70269|.85441|.94017|

The last spatial increment in the first fifth is now about +.009 at both caps. The .005 time interval remains sensitive to the cap, with .28152 between .18160 for the tabulated derivative and .31188 for the leading asymptote. A resolved .2 average gives no test of a singular instantaneous value at first touch. For context the four .1-wide averages centred at .1 through .4 on the last line's full trajectory are 1.026, .969, .798 and .633. The approximate JMSE readings in the plan concern a different radius and speed.
