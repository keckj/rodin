# W2 and W4 at the first return to the still plane

Use first touch as time zero. Linear interpolation locates the first upward crossing of the bottom of the sphere through the initial pool plane. Depth is the largest downward displacement of the bottom divided by R. Radius is 3.5 mm. The measurement column uses [Lyu, Yun and Wei, Table 1 and discussion of Figs. 2 and 10](https://link.springer.com/article/10.1007/s11804-021-00236-9) as transcribed in D1. The paper describes contact through departure from the static surface but gives no reproducible subframe estimator for the reported exit velocity. W1 stays above the plane at its centre, which motivates using the bottom. Keep the same definition for both numerical methods. A cavity depth is not a measurement of sphere penetration.

## Crossed refinements

All ten runs returned. Velocities are m/s. Angles in degrees are positive upward at exit. T is in ms. The two pitches are angular pitch at the bottom and twice that pitch radially. The step column is Δt U/R. The wider repeat changes the minimum outer radius from 4 to 6 R.

|Shot|h/R|Step|Outer R|vx|vz|Speed|Angle|Depth/R|T|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|W2|.04|.01|4|52.749|2.287|52.798|2.483|.431|2.028|
|W2|.04|.005|4|52.773|2.288|52.822|2.482|.427|2.023|
|W2|.03333|.01|4|52.753|2.272|52.802|2.466|.425|1.988|
|W2|.03333|.005|4|52.783|2.280|52.832|2.474|.422|1.977|
|W2|.04|.01|6|52.650|2.351|52.702|2.557|.427|2.009|
|W2|E1|||53.313|2.287|53.362|2.457|.354|1.775|
|W2|published|||50.804|2.378|50.860|2.680|—|2.500|
|W4|.04|.01|4|39.602|2.912|39.709|4.206|.971|3.624|
|W4|.04|.005|4|39.815|2.965|39.926|4.258|.967|3.618|
|W4|.03333|.01|4|39.513|2.933|39.621|4.246|.968|3.602|
|W4|.03333|.005|4|39.451|3.026|39.567|4.386|.961|3.510|
|W4|.04|.01|6|39.486|2.982|39.598|4.319|.965|3.606|
|W4|E1|||44.638|3.301|44.760|4.229|.698|2.239|
|W4|published|||38.640|2.919|38.750|4.320|—|—|

The two component velocities in the published rows are inferred from reported speeds and angles. The paper does not give a measured contact area, sector forces or individual W4 duration. At the finest time and mesh the numerical vertical component errors are −.098 and +.107 m/s. One frame (0.10 ms) before the crossing, L1 vx exceeds its exit value by .0163 and .0170 m/s. The computed final step still carries about .100 and .143 N of brake respectively. These diagnostics do not identify the optical departure frame.

* W2 exceeds measured speed by 1.84–1.97 m/s against .755 allowed. Its angular errors stay inside .30°. The horizontal component is .53–.66 m/s below E1, within the comparison allowance. It is also below the lowest of E1’s wider set of numerical trials, 53.22 m/s.
* W4 exceeds measured speed by .82–1.18 m/s against 1.794 allowed. Every angle is within .30°. The horizontal component is 4.82–5.19 m/s below E1. Even the largest L1 vx is below the lowest value in E1’s numerical envelope, 41.43 m/s. That envelope is a range over tested variants.
* The full spans in speed / angle are .130 m/s / .091° and .359 m/s / .180°. Compare one change at a time for the planned refinement test. The W4 final changes in speed are .359 across pitch and .055 across step, both below .897 m/s. Its corresponding angle changes are .128° and .140°, narrowly below .15°. The full angular span exceeds the half-limit. The refinements establish repeatability over these changes only. The force history and the film release rule remain major uncertainties.

## Where the braking impulse differs

Mean forces in N over each method’s own duration, at the finer mesh and step. B is positive backward and L is positive upward. The side pair is combined. The upper zone gives zero in these two cases. Rear magnitudes below .001 N are displayed as zero.

|Shot and zone|L1 B|L1 L|E1 B|E1 L|
|---|---:|---:|---:|---:|
|W2 front|2.628|1.825|2.375|1.688|
|W2 belly|1.199|1.586|1.388|1.986|
|W2 sides|.105|.085|.200|.225|
|W2 rear|.000|.000|.000|.000|
|W4 front|6.124|2.325|5.903|3.025|
|W4 belly|.518|.624|1.204|1.591|
|W4 sides|.149|.052|.300|.250|
|W4 rear|.000|.000|.000|.000|

W2 gives 7.777 mN s in brake against E1’s 7.036 and the inferred 10.541. Lift is 6.914 against 6.921 and 7.058. At maximum depth L1 has accumulated 4.007 mN s of brake. W4 gives 23.836 mN s against 16.589 and the inferred 24.969. Of the 23.836, 12.864 is accumulated by maximum depth at 1.586 ms. Lift is 10.530 against E1’s 10.897. Only the vertical momentum change 10.333 mN s is known from the reported W4 endpoints. The corresponding water impulse also needs the weight integrated over the unknown duration.

For impulse I = F T using mean force F, the exact difference between two runs is the arithmetic mean of F times ΔT plus the arithmetic mean of T times ΔF. For W4 the difference in brake is +7.247 mN s. The duration term gives +9.019 and the force term −1.772. In the front sector alone the increment is +8.275, of which +7.640 is the duration term. Smaller belly and side contributions offset some of that increase. The arithmetic explains the impulse change without identifying the cause of the longer trajectory. W2 gains only .740 mN s, with a duration term +.798 and a force term −.058.

At the two finest settings the W2 and W4 mean saturated areas are 15.30 and 25.38 mm². The pressure supports cover 15.32 and 25.42 mm², fraction-weighted wall coverage 27.24 and 37.38 mm², and attached film 37.83 and 44.07 mm². E1’s reported loaded areas are 3.54 and 6.68 mm². The definitions differ substantially. The table of sector impulses provides a direct load comparison.

## Energy and uncertainty

The largest scaled residual among the ten mass and energy balances was 1.23 × 10⁻⁹ or smaller. That is a ledger check. W4’s fine body loss is 1.151 J. The projection entry is −.114 J and the transport loss +.353 J. At fixed coarse pitch and larger step, moving the boundary changes those terms from −.112 / +.335 to −.289 / +.503 J. Their cancellation leaves a much smaller change in exit speed. The negative projection term represents a water energy gain relative to wall work, so neither the separate terms nor the instantaneous water motion can be considered converged. The largest observed local water speed in this set was 4.11 times incident speed. The stable comparison excludes the earlier histories that produced unbounded values.


## Check at equal elapsed time

I reintegrated the original E1 cuts and the L1 dual loads up to the earlier endpoint, using their own step widths. At 2.23946 ms E1 has just returned in W4. The L1 bottom is still .841 R below the plane, rising at 1.255 m/s. Its braking impulse is then 18.542 against E1’s 16.589 mN s, with another 5.294 mN s accumulated before L1 returns. Thus most of the additional brake actually arrives after the E1 exit time. L1 lift at that earlier time is only 8.039 against E1’s 10.897 mN s. In W2 the corresponding L1 depth is .130 R at 1.77521 ms. It has already delivered 7.680 mN s of brake with only .097 mN s left. This split at a common time answers a different question from the decomposition of whole-interval means above. Both are comparisons of different trajectories.

See [matched time and depth](l1-common.csv), [matched sector forces](l1-common-sectors.csv) and [whole-window decomposition](l1-attribution.csv).

## Why the apparent agreement cannot validate scheme 35

The subsequent S2 analysis isolated energy production in the pressure step. Its nominal-grid replay found .114156 J more water kinetic energy than pressure work supplied to W4. The film dissipated .002446 J, giving the combined −.111710 J entry seen here. See ~/Documents/rodin-splash-soft-work/astra/s2-l1.md and s2-final.md. The carrier and frame flux used for the volume condition are not paired consistently with the applied full-face impulse in kinetic work. The transport loss masks this problem in the net energy balance. This is a defect of the water operator and cannot be resolved by checking impulse closure.

At .04 R/.01 the modified S2 pressure, advection and release treatment gives 53.466–53.467 m/s on W2 and 42.856–42.861 m/s on W4. The latter is about 3.15 m/s faster than L1 at the same settings. W4 returns at 2.794–2.795 ms from .805 R. S2’s revised water treatments still fail independent vertical force checks. These calculations are sensitivity evidence. They neither isolate the effect of correcting work alone nor supply a validated replacement prediction.
