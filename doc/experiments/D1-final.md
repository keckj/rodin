# D1 · Does the rigid steel sphere also lose too little speed?

**Yes.** For W2, W3 and W4, Rodin leaves the sphere moving **2.93, 3.15 and 6.92 m/s too fast horizontally**. This misses 39%, 28% and 39% of the braking impulse inferred from the experiments. Each discrepancy exceeds the planned speed allowance plus the full spread across two meshes and two time steps. The shallower W1 gives the same sign but is sensitive to spatial resolution and assumed shear.

Rodin reproduces the four rebounds and their exit angles within 0.30°. **None of the four passes both speed and angle.** The steel result shows that the discrepancy can occur without rubber or a cover. It leaves open whether the steel shots and the Belden film share a cause. The dry silicone drops also fail, so the vertical silicone water test stops at the dry stage.

![Braking inferred from the observed velocities and predicted by the finite-element calculation. Whiskers cover all four grid and time combinations.](d1-braking.svg)

## What the camera recorded

I checked all seven launches and the five measured exits against [Lyu, Yun and Wei, Table 1 and Figs. 2–5](https://html.rhhz.net/jmsa/html/20210410.htm). The sphere is bare steel, diameter 7 mm, mass 1.397 g. The incidence angles point down and exit angles up from the horizontal. Each velocity pair below gives speed in m/s and angle in degrees.

|Shot|Incident|Observed exit or outcome|Duration ms|Brake|Vertical momentum change|Water lift|
|---|---|---|---:|---:|---:|---:|
|W1|58.58 / 1.04|56.81 / 0.94|1.5|2.47|2.79|2.81|
|W2|58.41 / 2.60|50.86 / 2.68|2.5|10.54|7.02|7.06|
|W3|58.66 / 3.69|47.42 / 3.26|—|15.64|9.04|—|
|W4|56.69 / 4.53|38.75 / 4.32|—|24.97|10.33|—|
|W5|57.88 / 5.89|6.22 / 5.57|46|71.78|9.14|9.77|
|W6|57.68 / 6.01|Entry after skimming|—|—|—|—|
|W7|56.78 / 10.23|Direct entry|—|—|—|—|

The last three columns are inferred from the endpoints in **mN s** (10⁻³ N s). With x forward and z up, positive braking is m(vx,in − vx,out). Vertical momentum changes by m(vz,out − vz,in). Water lift adds mgt to that change, neglecting other external loads. I left W3 and W4 lift blank because their individual durations are unknown. There are no measured exit velocities for W6 or W7.

The single side view records a frame every 0.10 ms, or about 5.8 mm of travel at launch. Rounding contributes up to 0.005 m/s and 0.005°. The tracking error, out-of-plane motion and precise velocity fitting interval are unknown. The [predeclared limits](D1.md) are engineering checks. They do not quantify experimental confidence.

## Rodin predictions for W1–4

The primary calculation uses zero spin, slip and a fitted finite-element water mesh. It starts at first touch. Exit is the first upward return of the bottom to the still-water plane, interpolated between steps. Errors are calculated minus observed. The following results use the finer mesh and smaller step. Brake and lift are in mN s.

|Shot|Time ms|Speed m/s|Angle °|Speed error m/s|Angle error °|Horizontal error m/s|Brake|Water lift|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|W1|1.924|57.705|0.875|+0.895|−0.065|+0.896|1.22|2.74|
|W2|1.865|53.786|2.391|+2.926|−0.289|+2.934|6.44|6.86|
|W3|2.059|50.584|3.355|+3.164|+0.095|+3.154|11.23|9.44|
|W4|2.397|45.679|4.118|+6.929|−0.202|+6.921|15.30|10.87|

W1 exits about 0.42 ms late. W2 lies just inside the angle tolerance and exits about 0.63 ms early. For W1–4 the errors in vertical momentum change are −0.07, −0.19, +0.37 and +0.50 mN s. The corresponding shortfalls in braking are 1.25, 4.10, 4.41 and 9.67 mN s. Exit direction alone would miss this discrepancy.

### Mesh and time checks

The speed allowance is the larger of 0.5 m/s and 10% of the observed speed loss. A resolved pass also requires the largest grid change at fixed step and the largest step change at fixed grid to stay below half the speed and angle allowances. The separate test for too little braking requires a positive horizontal error larger than the speed allowance plus the range of all four predicted horizontal velocities in at least three shots, with no resolved result in the other direction. W2–4 meet this test on their own.

|Shot|Coarse, base step|Coarse, half step|Fine, base step|Fine, half step|Speed allowance m/s|Horizontal range m/s|
|---|---|---|---|---|---:|---:|
|W1|57.480 / 1.001|57.463 / 0.999|57.734 / 0.871|57.705 / 0.875|0.500|0.274|
|W2|53.835 / 2.421|53.763 / 2.419|53.901 / 2.397|53.786 / 2.391|0.755|0.139|
|W3|50.916 / 3.417|50.737 / 3.415|50.837 / 3.364|50.584 / 3.355|1.124|0.329|
|W4|46.218 / 4.176|45.820 / 4.182|45.967 / 4.124|45.679 / 4.118|1.794|0.534|

W2–4 meet the refinement limits for speed and angle. W1 also shows a horizontal excess above 0.500 + 0.274 m/s, but its speed changes by 0.254 m/s on refining the grid at the base step, above its 0.250 m/s limit. Its largest angle change is 0.130°, below 0.150°. The intermediate grid (horizontal 0.075 R, vertical 0.025 R) gives 57.495 / 0.988 and 57.472 / 0.988. Its proximity to the coarse result would have understated the grid sensitivity.

### How much of the cap is resolved?

For W1 the incoming downward speed and observed duration suggest an immersion of about 0.40 mm, or 0.114 R, under roughly uniform vertical acceleration. That sets the vertical spacing. Each grid below gives horizontal and vertical pitch in radii. The last three columns use the smaller step on each grid, coarse then fine.

|Shot|Coarse pitches|Fine pitches|Steps µs|Deepest bottom below plane / R|Fine vertical intervals|Pitches across chord|
|---|---|---|---|---|---|---|
|W1|0.09375 / 0.03125|0.0625 / 0.015625|1.5 / 0.75|0.152 / 0.169|4 / 8|11.3 / 17.8|
|W2|0.15 / 0.075|0.10 / 0.05|2.5 / 1.25|0.372 / 0.395|5.0 / 7.9|10.4 / 15.9|
|W3|0.1875 / 0.09375|0.125 / 0.0625|3 / 1.5|0.537 / 0.582|5.7 / 9.3|9.5 / 14.5|
|W4|0.1875 / 0.09375|0.125 / 0.0625|3 / 1.5|0.706 / 0.760|7.5 / 12.0|10.2 / 15.5|

The counts use the initial fine layer down to 0.125 R, 0.45 R and 0.75 R respectively for W1, W2 and W3–7. They exclude the graded part below it. The chord is the sphere intersection with the static plane at maximum depth. Spray and surface motion change the loaded area. On the fine grid with the smaller step, W1 has up to 59 loaded cuts per step in the simulated half of the water domain. Initial travel per step is at most 0.417 horizontal pitches and 0.062 vertical pitches in W1–4. The sphere travels roughly 30–34 radii by exit on the fine grid. Following all 16 exits for another 0.10 ms changed speeds by less than 0.005 m/s and angles by less than 0.022°.

### Numerical limits on the water comparison

The fixed strips planned at 6 R and 10 R proved too costly or stalled. I changed the contact iteration and used a translating box with nominal side and floor distances of 3 R, then checked 4.5 R. The box adds still water ahead and attenuates the outgoing wake. An early W4 calculation gave 10.37°. In the [first complete series](D1-early.md) a different treatment gave 4.13° but allowed the attenuated region to come within 0.34 R of the centre. The final series keeps interior mesh columns aligned to keep that region clear of contact. In all 16 primary runs it stayed at least 1.508 R behind the centre. None triggered a mesh quality warning or a repair in the outgoing layer.

The short dense and sparse checks differ by less than 0.000012 m/s per velocity component over 80 µs. The fixed-strip comparisons for W1–4 cover only 51, 147.5, 228 and 201 µs, with maximum component differences below 0.047 m/s. Full stationary exits remain unverified. The box is open. For example, the shifts in the fine W4 run change the water's horizontal momentum by a cumulative −7.34 mN s through the extra frame. This includes export and attenuation of water. It cannot be added to the sphere impulse as a correction.

I independently summed the logged contact reactions by reflection, included the fraction of the last step up to exit and added the tangential impulse. Across 66 exits with the final mesh treatment and wall variants, the largest difference from the sphere momentum balance was 7.0 × 10⁻¹⁶ N s. This checks the force accounting on the ball. It cannot establish conservation of the entire water path. Air, wetting and tensile contact forces are absent. The [methods and numerical changes](D1-methods.md) detail these limits, rejected trials and tolerances.

### Spin, shear and walls

These are separate coarse-grid checks at the base step. The table gives exit speed in m/s. The three shear columns use a tangential impulse capped at 6% of the normal impulse, with initial peripheral speed divided by launch speed shown in the heading. Positive means forward roll. The wall check fixes velocity on the side and floor. The wider box retains slip.

|Shot|Slip, zero spin|Shear, −1|Shear, 0|Shear, +1|Fixed side and floor|Wider box|
|---|---:|---:|---:|---:|---:|---:|
|W1|57.480|57.303|57.471|57.642|57.475|57.585|
|W2|53.835|53.302|54.032|54.393|53.812|54.005|
|W3|50.916|50.174|51.400|51.837|50.875|51.291|
|W4|46.218|45.453|47.036|47.492|46.164|46.881|

Spin alone under normal contact leaves W1 unchanged at either sign. With capped shear and backspin W1 just meets the speed allowance. W2–4 retain horizontal errors of at least +2.45, +2.74 and +6.69 m/s across these checks. The experiment leaves spin, surface condition and distances to the tank walls uncertain. The numerical box is much smaller than the 0.35 m water depth. These checks cover specific assumptions. No value was fitted or selected to match the exit.

## Near the rebound threshold

These shots lie outside the primary decision. They use the W3–4 pitches. On the fine grid at 3 µs, W5 and W6 failed the surface moment check at 1.413 and 1.242 ms. Doubling the fine layer thickness to 1.5 R also produced rejections at that step. I retained the failures and added 0.75 µs on both grids. Each completed entry in the table gives computed speed and angle.

|Shot|Coarse 3 µs|Coarse 1.5 µs|Coarse 0.75 µs|Fine 3 µs|Fine 1.5 µs|Fine 0.75 µs|
|---|---|---|---|---|---|---|
|W5|40.496 / 5.474|39.916 / 5.524|39.925 / 5.532|Rejected|39.125 / 5.462|38.778 / 5.456|
|W6|39.692 / 5.596|39.031 / 5.647|39.043 / 5.658|Rejected|38.118 / 5.590|37.732 / 5.593|

* **W5 fails.** On the fine grid at 0.75 µs the sphere turns upward after 1.36 ms and exits after 3.13 ms. The paper describes reversal around 11 ms and exit after 46 ms [in Figs. 3 and 8 and the accompanying text](https://html.rhhz.net/jmsa/html/20210410.htm). The speed error is +32.56 m/s and the angle error −0.114°. Brake and lift are 26.50 and 13.49 mN s. The angle match conceals a very different path.
* **W6 fails.** Rodin produces a rebound at 3.24 ms on the fine grid at 0.75 µs, with 27.67 and 13.62 mN s of brake and lift. The measured sphere skimmed and entered. The coarse spin, shear and wall controls for W5 and W6 all rebound.
* **W7 is inconclusive.** The observed sphere entered directly. At 1.5 and 0.75 µs the coarse calculation reached the lower clearance limit after 0.978 and 0.974 ms, with the centre near −1 R and vertical speeds −4.34 and −4.29 m/s. The larger step and the fine grid encountered inversion or a surface moment rejection. Deeper layers and boxes up to 6 R did not resolve the later path. The longest run, at 4.5 R and 0.75 µs, reached 1.2495 ms, centre −1.343 R and vertical speed −3.25 m/s before inversion. This is too short to rule out a delayed return. No exit speed or successful prediction is assigned.

## Silicone on a dry plate

[Hurd et al., Appendix A and Fig. 12b](https://arxiv.org/pdf/1704.01540#page=18) describe moulded silicone without specifying whether the specimens had a cover. I assumed an uncoated sphere, free fall and a frictionless plate. Fig. 12 specifies 100 mm diameter. I used the 48.7 mm radius row of Table 1 and its published transient law. The fitted free oscillation begins at maximum spread. The drop simulation must predict that spread from impact.

The observations come from the square markers. Width is divided by initial diameter. Lag is the time to the first broad minimum after maximum spread. Reading allowances are about 0.02 and 2 ms. The acceptance limits are 0.05 for each width and 5 ms for lag. The signed errors below are for N = 8, 10 µs maximum step, plate stiffness 400 G/R.

|Height m|Observed peak / minimum / lag ms|Computed peak / minimum / lag ms|Peak error|Minimum error|Lag error ms|
|---:|---|---|---:|---:|---:|
|0.53|1.338 / 0.896 / 22|1.318 / 0.963 / 28.46|−0.020|+0.067|+6.46|
|1.53|1.627 / 0.828 / 28|1.512 / 0.905 / 25.20|−0.115|+0.077|−2.80|
|2.26|1.663 / 0.793 / 30|1.581 / 0.885 / 22.39|−0.082|+0.092|−7.62|

All three minima are too high. The middle drop misses the peak by more than twice the allowed error. All 27 dry runs reached 80 ms. The high drop has up to 10.55 mm of overlap with the penalty plate and local volume ratios from 0.42 to 1.96. Its minimum also changes by 0.0256 between the two finest meshes, just above the 0.025 stability limit. These limitations prevent assigning the failure to the material law alone. **Set S stopped here.** No vertical water-entry claim follows and no Fig. 7 speed was used. The [dry report and width curves](D1-dry.md) give the full refinement and contact checks.

## Data and checks

The [run table](d1/d1-table.csv) records 279 water trials, including earlier solver checks, and 27 dry drops. There are 120 recorded water crossings and 159 incomplete trajectories. The latter include early stops, rejected steps and domain limits. Each of the 16 primary exits has a complete extra frame. For these runs there were no sampled CPU placement misses, 3,163 remote page observations in 137,005,955 samples of anonymous pages, and a median CPU load of 99.96% of one physical core per trajectory. Throughput ranged from 0.068 to 6.43 simulated µs per wall second. The fine W1 run at 0.75 µs was slowest. Page counts include repeated observations.

The [steel observations](d1/d1-observations.csv) and [dry markers](d1/d1-fig12.csv) are separate from the [width comparison](d1/d1-width.csv), [refinement results](d1/d1-refinement.csv), [reaction sums](d1/d1-reactions.csv) and [short solver comparisons](d1/d1-prefixes.csv). Impulses in the CSV files use N s. The matched runs, commands and histories are archived under `/hoyt/keckj/splash-datasets/d1` on Kraken.

The [public-data search](d1-search.md) found no second verified table of paired oblique exit speeds and angles for a bare sphere. No authors were contacted.
