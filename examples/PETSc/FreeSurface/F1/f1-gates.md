# F1 gates in order

The [plan](f1-plan.md) fixes the physical comparisons. No pressure multiplier or geometry repair may depend on the target force or exit.

|Gate|Requirement|State|
|---|---|---|
|Observations|Published images and movie, saved S3 grid and mesh contrasts|Done, spatial labels absent|
|Verification|Prescribed motion, fold, topology, small cells, energy, exact impulse and trends|Failed at sharp recontact|
|Cap|2, 4 and 6 m/s with all Z4 fifths, means, changes and budgets|Blocked|
|Oblique|Both early force bands and both independent changes|Blocked|
|Soft A|S3 vent grid, valid coupled ledgers, confirmed event and numerical checks|Blocked|
|V2|All prior gates, then frozen optical procedure|Blocked|

## First two pressure spaces

The fitted nodal solve fails upper filling on the first crease step. The face solve removes this failure. At n = 1 with eight steps, overfill falls from 5.33650 over the cycle to 8.88e−16. Across the four face cycles at n = 1, 2 and 16, 32 steps, momentum errors are below 3e−15. The divider changes topology without changing cells. Check actual flux across the reopened divider separately from export.

The next control starts with a dry sliver thickness ε above a moving wet column. A uniform plug crossing the sliver at unit speed should leave through the pressure-free outlet. Require filling, mass, momentum, nonnegative pressure and energy as before. Compare the outlet with max(0, Δt−ε). Test clearance before contact as well as an initially wetted wall.

## Wetting

A dry sliver under translation and a wall crossing a dry clearance test different limits. Corrected transport passes the first. It fails the second. With ε = .001 and Δt = .025, 4 horizontal divisions give the exact .024 export to 1.43e−16 but zero of the unit impulse. A fit at the exact planar event restores that impulse. Next check two disconnected water geometries with the same bulk state and the same first contact. The test asks whether the fitted event can be recovered uniquely.

## Decision

Explicitly keeping the separate liquid pieces recovers both exact layered impulses. On the crease, 16 material faces release at n = 2 and Δ = 1/128. The second update needs recontact within a triangle. At Δ/1024 all new centroids remain outside the solid. Six traces on flat wall patches still point into the body. Advancing points just inside the water confirms the crossing. Pressure-supported edge constraints leave six crossings. Unrestricted constraints require .090895 impulse on edges with no adjacent loaded wall face. This would change our discrete vent rule.

**Stop before validation.** No fitted variant passed a moving crease cycle with distinct liquid pieces and the vent requirement. The volume-fraction cycle passes the balances but loses those pieces. No cap force, oblique force, A difference or new V2 ratio can be reported. The S3 exit targets did not enter any solve.
