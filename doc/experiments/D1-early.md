# First four steel exits on one mesh family

**The first complete series brakes too little in all four cases.** This is an early result. In W3 and W4 the outgoing layer came too close to the sphere. The treatment of the moving mesh matters. Keep the four values together as a diagnostic and defer the assessment to the independent refinement and clearance checks.

## Measured

From [Lyu, Yun and Wei, Table 1](https://html.rhhz.net/jmsa/html/20210410.htm). Momentum changes in mN s are inferred from the velocity endpoints. Upward water impulse also needs duration. I have it for W1 and W2.

|Case|Exit m/s|Exit °|Brake|Vertical momentum change|Water lift|
|---|---:|---:|---:|---:|---:|
|W1|56.81|0.94|2.47|2.79|2.81|
|W2|50.86|2.68|10.54|7.02|7.06|
|W3|47.42|3.26|15.64|9.04|—|
|W4|38.75|4.32|24.97|10.33|—|

## Rodin

First complete family, 28 December, runs ending in m0-t0-s0-f0-b3-l240-out. The nominal coarse pitches are 0.09375 R horizontally and R/32 vertically for W1, 0.15 and 0.075 R for W2, 0.1875 and 0.09375 R for W3–4. Steps 1.5, 2.5, 3 and 3 µs. Zero spin and shear. First upward crossing of the static surface by the bottom. Errors are computed minus observed. Impulses are in mN s.

|Case|Time ms|Exit m/s|Exit °|Speed error m/s|Angle error °|Horizontal velocity error m/s|Brake|Lift|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|W1|1.740|57.44|1.00|+0.63|+0.06|+0.63|1.59|2.91|
|W2|1.892|53.49|2.42|+2.63|−0.26|+2.64|6.86|6.89|
|W3|1.951|49.66|3.49|+2.24|+0.23|+2.22|12.54|9.53|
|W4|2.254|43.53|4.13|+4.78|−0.19|+4.78|18.29|10.66|

Each speed misses its predeclared allowance. These four angles are within 0.30°. Minimum rear clearances were 1.24, 1.01, 0.77 and 0.34 R. This open box tapers the wake and adds still water. A separate version that keeps interior columns aligned places that layer beyond 1.6 R in W2–4 and gives 53.84, 50.92 and 46.22 m/s at 2.42°, 3.42° and 4.18°. The first unprotected coarse W1 had stopped at 0.687 ms, and a previous W4 exited at 10.37°. No exit was inferred from a failed prefix. See d1-methods.md for the solver revisions and d1-table.csv for individual runs.
