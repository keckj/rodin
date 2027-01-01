# S5 numerical evidence

[Measurements and sources](s5-sources.md) give the experimental basis. All tables below are computed. Use the [plan](s5-plan.md) for the frozen decision rule and [methods](s5-methods.md) for the event definitions. The [shot table](s5-table.csv) gives actual grid endpoints and per-run checks.

## One change at a time

Reference setting N4, minimum 4 R, 25 μs, pitch .05 R and first radial spacing .10 R. A gives horizontal and upward ratios. B gives the loaded span and, for comparison, the time from first load to 99% of absolute impulse and the duration below the still plane. All times are in ms.

|Change from reference|A horizontal|A upward|B span|B 99%|B plane to plane|
|---|---:|---:|---:|---:|---:|
|Pitch .0625|.87886|.65575|19.075|15.150|16.050|
|Reference|.87512|.66478|19.400|15.175|16.027|
|Pitch .04|.87874|.65652|19.525|15.100|15.960|
|Pitch 1/30|.87801|.65745|19.550|15.075|15.942|
|Step 12.5 μs|.87124|.66414|18.600|15.025|15.873|
|Step 6.25 μs|.87146|.66105|18.688|14.919|15.796|
|Minimum 8 R|.88419|.63500|19.500|15.375|15.893|
|Minimum 10 R|.88444|.63599|20.150|15.625|15.885|
|Minimum 12 R|.88449|.63636|20.150|15.675|15.883|
|N6|.87973|.65399|18.850|15.225|16.180|
|N8|.88766|.64286|18.825|15.225|16.072|
|Chart extent ≥ 6|.87512|.66478|19.375|15.175|16.027|
|Angular .04 alone|.87542|.66235|19.500|15.100|15.982|
|Angular 1/30 alone|.87386|.66109|19.350|15.075|15.957|
|Radial .08 alone|.87680|.66003|19.825|15.175|16.005|
|Radial 1/15 alone|.87630|.66338|19.850|15.175|16.022|
|Radial .05 alone|.87216|.67575|19.700|15.125|16.077|

The first change of outer radius costs .0298 upward. Moving from 10 to 12 R changes it by only .00037. The outer radius also sets the displacement interpolation. The chart extension alone has almost no effect. N6 to N8 still changes both A ratios appreciably. Refining only the radial grid can move the upward ratio either way. The sign of the horizontal pitch change reverses twice. The [signed increments](s5-changes.csv) include the slopes with respect to h/R.

## Sector loads on the small domain

N4, minimum 4 R, 25 μs. The front is 0–45° from the forward horizontal, by wall normal. Mean and peak are front braking forces in N. The last four columns give signed braking impulses through departure in mN s. The [sector data](s5-sectors.csv) include lift, pressure and film separately.

|Shot|h/R|Mean|Peak|Front|45–90°|90–180°|Total|
|---|---:|---:|---:|---:|---:|---:|---:|
|A|.0625|.086|6.46|1.398|133.065|−4.741|129.722|
|A|.05|.108|4.23|1.772|138.208|−6.255|133.725|
|A|.04|.138|5.60|2.314|133.494|−5.966|129.842|
|A|1/30|.188|4.66|3.207|133.603|−6.184|130.626|
|B|.0625|.292|2.61|5.575|247.642|−.409|252.808|
|B|.05|.375|3.08|7.274|252.020|−.435|258.860|
|B|.04|.457|3.37|8.913|256.551|−.430|265.034|
|B|1/30|.502|3.45|9.815|258.570|−.439|267.946|

Most of the braking comes from 45–90°. The front impulse rises as pitch falls. So does the front area integrated over time with positive pressure, from .014 to .163 R² ms on A and .637 to 1.193 R² ms on B. At .05 the A front impulse drops from 1.772 to .00010 and .00017 mN s on changing N4 to N6 and N8. Refining just the angular grid to 1/30 on N4 raises it to 5.684 mN s. The net force on a sector changes with the amount of loaded surface and its orientation.

## A long tail at 25 μs

At N6 and minimum 12 R, changing .04 to 1/30 at 25 μs raises total braking from 131.253 to 139.511 mN s. The front adds 9.111 while the rest loses .853. Of that front increase, 6.281 mN s comes after 15 ms from launch, entirely from the pressure stage. This late load matters to the horizontal ratio. The .04 case at 12.5 μs has only .046 mN s from the front after 15 ms.

At .04 and 25 μs, A crosses up at 15.899 ms with ratios .88149 and .64955. The scalar force stays positive through 21.350 ms, when the ratios are .87993 and .64185. At 1/30 and 25 μs the bottom rises through the plane at 14.667, dips below it at 15.121 and rises through it again at 15.508 ms. The ratios at first return are .88227 and .63748. At last load, 22.575 ms, they are .87237 and .64893. The plan uses last load for both.

## Joint refinement of A

All 27 A histories pass the eligibility checks. The default here is N6 at minimum 12 R and 12.5 μs. Front forces are mean and peak in N. Impulses are signed mN s, with the late column restricted to the front after 15 ms.

|Setting|h/R|Horizontal|Upward|Mean|Peak|Front|Late|Total|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|h50|.05|.88480|.64108|.001|.023|.013|0|125.926|
|h40|.04|.88557|.64806|.067|.213|1.107|.046|125.082|
|joint|1/30|.87925|.64535|.483|1.370|10.715|7.234|131.989|
|25 μs|.04|.87993|.64185|.219|.535|4.600|1.827|131.253|
|25 μs|1/30|.87237|.64893|.616|1.528|13.711|8.108|139.511|
|6.25 μs|.04|.88745|.64618|.025|.109|.410|0|123.025|
|8 R|1/30|.88976|.63939|.010|.073|.161|0|120.500|
|10 R|1/30|.88358|.64063|.295|.770|6.257|3.580|127.253|
|N4|1/30|.86784|.65538|.548|5.671|11.913|6.090|141.520|
|N8|1/30|.86560|.64857|.516|3.150|11.415|6.463|147.986|

The horizontal change at fixed mass equals minus the brake impulse change divided by incident horizontal momentum, 1.09309 N s on N6. On the final pitch pair at 12.5 μs the front adds 9.609 mN s and the rest loses 2.702. The contributions to the ratio are −.00879 and +.00247. The excess over .825 shrinks by .00632. At 25 μs it shrinks by .00755. The 12.5 μs change includes 7.188 mN s of extra front pressure after 15 ms. The full change from S3 to joint, including step, shell and mesh, **increases** the excess from .05012 to .05425.

Timing helps explain the sensitivity. At 1/30 the N6 mean front force climbs from .010 to .295 to .483 N across 8, 10 and 12 R, although first plane return changes by less than .002 ms. The last load moves from 17.113 to 21.525 to 22.500 ms. At joint, 1.55% of absolute impulse still follows the plane step. Horizontal speed falls from 13.947 m/s at first return to 13.846 at departure.

|A error contribution|Horizontal|Upward|
|---|---:|---:|
|Pitch|.00755|.00708|
|Step|.00688|.00621|
|10 to 12 R|.00433|.00472|
|Solid mesh|.01365|.01003|
|Sum before rounding|.03242|.02804|
|Crossed span, checked separately|.01320|.00708|

All seven comparison values are high horizontally and low vertically. Even N8 horizontal is .00060 above the upper limit. But the summed shifts exceed .020 and both intervals overlap the bands. The solid term is largest in each sum. N4 to N6 and N6 to N8 have opposite signs for both ratios. On N4 at 4 R the successive horizontal slopes against h/R are +.299, −.363 and +.110. On N6 at 12 R and 12.5 μs they are −.077 and +.948. The upward change of the final pitch pair even switches sign between the two time steps.
