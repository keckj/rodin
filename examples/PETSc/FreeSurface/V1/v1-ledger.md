# Impulses, clock time and energy

For the nominal shell the direct film impulse points forward and down on both the descent and the ascent. The **net effect of enabling it** is additional braking. Compare the pressure impulse on each trajectory before attributing a speed change to a local wall tension.

## Separate water forces from the duration of contact

All rows here use frozen slip 35 at h/R = .04 and Δt U/R = .01. The split is at the deepest saved position of each run. Positive B is backward, positive L is upward. Durations end at the interpolated first return. Each pressure minimum is over the whole sphere in each step, using the dual-average convention in [the equations](v1-equations.md).

|Shot and interval|Time ms|B mN s|L mN s|Direct film B mN s|Direct film L mN s|Time at floor ms|Mean attached area mm²|
|---|---:|---:|---:|---:|---:|---:|---:|
|W2 down|.9665|4.055|3.714|−.394|−.466|.1708|36.94|
|W2 up|1.0618|3.770|3.211|−.544|−.453|.2577|38.55|
|W4 down|1.6237|13.009|6.277|−.314|−.401|.2142|37.65|
|W4 up|2.0006|10.616|4.097|−.335|−.505|1.3502|49.05|

The combined effective traction reached 2.325 kPa absolute somewhere on the sphere for .4284 of 2.0284 ms on W2 and 1.5645 of 3.6243 ms on W4. Before the film correction the corresponding times were .7197 and 1.8610 ms. The two sets of steps can differ. These totals count time with at least one such dual and say nothing about the persistence of any one patch. Attached area counts whole supports even at partial fill. The mean W4 attached area over the entire flight through the water fell from 43.94 to 20.33 mm² on requiring full support and to 16.84 mm² with the atmospheric wall floor.

Both shots still reached 2.325 kPa **without the film projection**, for 1.3944 and 2.0526 ms respectively. The saturation solve itself allows near-vacuum suction. Deleting the film projection cannot by itself test the absence of suction.

For each pair below let t* be the earlier return. The common difference integrates the modified and frozen brakes through t*. The tail difference compares their remaining impulses, one of which is zero. Negative numbers mean less braking under the change. The common interval includes trajectory changes. It is not a fixed-path force calculation.

|Change|W2 common mN s|W2 tail mN s|W4 common mN s|W4 tail mN s|
|---|---:|---:|---:|---:|
|No wall suction|−.4438|−.0213|−1.8547|−.3294|
|Release below full|−.1742|−.0016|−.2755|−.0040|
|Disable film projection|−.2049|−.0135|−1.0701|−.0969|

On W4, removing the film projection lowered the pressure brake by 1.8167 mN s. Losing the direct forward push returned .6497 mN s of that difference, leaving 1.1670 mN s less brake. On W2 the same terms were 1.1556, .9372 and .2184 mN s. A change in the return time accounts for only a small part of either difference. [The interval data](v1-phases.csv) also cover every other returned case.

## Where the kinetic energy went

Joules, at the end of the **complete** step containing the return. Fluid work received from the sphere is the body loss plus gravity work, which is below .00000003 J in magnitude here. The work includes the wall constraint. The signed projection term is the difference of body work supplied and water impulse work received. A negative value represents kinetic energy creation in that part of the update.

|Ledger|W2|W4|
|---|---:|---:|
|Body kinetic energy lost at interpolated return|.435912|1.143432|
|Body work supplied, complete step|.435915|1.143434|
|Water kinetic energy still in domain|.007703|.009591|
|Kinetic energy exported at ports|.311288|.910324|
|Transport and mixing loss|.143756|.335229|
|Signed projection loss|−.026832|−.111710|
|Net numerical removal|.116924|.223519|
|Net removal as fraction of supplied work|26.82%|19.55%|
|Film constraint loss, already included|.001219|.002446|

The last three rows are diagnostics. Sum the four rows immediately above them to recover the supplied work up to rounding. Most energy has flowed through the open boundary. The remainder is primarily the net of two large discrete terms with opposite signs. The inviscid calculation contains no measured heat budget. It cannot say which part of this discrete loss would be dissipated by unresolved real processes, or convert the loss fraction into a velocity correction. A small balance residual tests arithmetic and bookkeeping. It cannot validate either force history.
