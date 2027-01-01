# How the fitted sheet is computed

[Plan](z7-plan.md) · [Gates](z7-gates.md) · [Evidence](z7-details.md) · [Code](https://github.com/keckj/rodin/tree/skipping-ball-axis/examples/PDEs/SheetEntry)

## Coordinates and element

Use water density 1000 kg/m³. Scale length by R, velocity by the incident downward speed V₀ and time by R/V₀. Pressure is in ρV₀². The vertical cases use V₀ = 6 m/s, R = .02223 and .02964 m. Z2 descends at unit speed. Z4 follows a cubic Hermite interpolation of saved cap depth and speed. E1 uses R = .0035 m and (30, 0, −10) m/s. Its dimensionless depth equals time. G = 9.81 R/V₀², except in the zero-gravity matches to S2.

Azimuth α runs from front to rear over [0, π]. Reflect in the vertical plane of motion. At each angle the closed section follows the wet underside, the cut, the turning surface, a distant side, the floor and the axis. The first three curves move. The half cylinder translates horizontally with the sphere. The default radius and depth are six. The polar angle θ on the sphere starts at the bottom pole.

Meridian.py uses the Z2 Rodin quadratic triangle tensor. The archived Element.cpp and both identical tables give its origin and values. Triangle supplies connectivity. NumPy assembles mapped forms and SuperLU factors the sparse systems. Volume.py sweeps these sections, sharing axis unknowns. The half-domain trapezoidal weights sum to one because the section forms already include 2πr. Add the energy of the angular derivative at fixed physical r,z,

    (∂αφ − ∂αX · ∇rz φ) / r.

Use the linear angular jump and average of the two gradients in the midpoint chart, at the three edge midpoints per triangle. Meridional stiffness uses the Rodin tensor and the Jacobian at the six P2 nodes. On identical sections the cosine modes separate. Direct transient repeats and the wavy cylinder test in Check.py verify the reduction and angular coupling. The angular derivative of traces is centred with reflection. Use its weighted transpose for a wall divergence.

Remesh the mean section at each evaluation. Extend boundary displacement to the other sections by a harmonic solve or inverse-length weights. Check positive mapped determinants at quadrature nodes and at angular midpoints. The retry series changes the reference section, edge weights and finally straightens curved outer edges if necessary. This check samples the metric. It gives no global guarantee against self-intersection. The nominal pitch h sets the spacing function. The first outer interval is h times min(1, 12d^1.5, 10 times the smallest gap). Gap-scaled trials use the mean gap and rescale near each local turn. The front and rear share connectivity.

## Initial contact and motion

Start at depth d = .005 with disk radius a = √(3d), expansion speed C = 1.5/a and inner scale k = a/(2π²C²). Flow.py matches the Z2 turn to the outer solution. Its local tangent and normal offsets are k(μ²−1−2 log μ) and k(π+4μ). Multiply the initial potential trace by V + U cos α/C, where U and V are the scaled horizontal and downward speeds. This leading disk approximation omits higher order oblique changes of shape.

Through first contact book L₀ = 4a³/3 and B₀ = .8 U d L₀. Include them in mean forces. Keep the work estimate U B₀ + V L₀ separate. In Z2 the estimate is .0024495 and the computed starting energy .0011597. In E1 they are .002538 and .001181. The unresolved start difference is roughly half this first increment. No measured sheet export is available there. All conservation tests and comparisons of work start with the actual field. No impulse is added when a new wall panel appears.

Sheet.py solves for the laboratory potential φ, with normal wall velocity, zero normal velocity at the tank, an estimated velocity across the cut and known free trace. Recover free normal speed from the weak reaction against linear hats. Tangential derivatives and the moving angular chart supply the other components. Advect the free boundary with water velocity and material derivative Dφ/Dτ = |u|²/2 − Gz, subtracting chart motion. Use explicit midpoint with step at most .002 and .58 times the smallest outer interval divided locally by one plus chart-relative speed. Halve both for the time test. Redistribute by cubic splines of arc length and damp sixth differences by .55/64.

Independently solve for the Eulerian derivative Φ. On atmospheric faces Φ = −|u|²/2 − Gz. The cut extends the tip value, except at a released inner end. With n out of water and W the body velocity, the wall flux is A·n + div_wall[(W·n)(u−W)ₜ]. Integrate p = −Φ − |u|²/2 − Gz against the sphere normal using four Gauss points per panel. Positive B brakes and positive L lifts the sphere. Front or rear requires the horizontal x normal to dominate both other components. The remaining panels count as belly. Dry panels carry zero pressure. Signed pressures stay in diagnostic balances.

## Release and truncation

For the initial trigger ignore the final atmospheric panel. Require at least three contiguous panel means below zero spanning at least two local gaps. This is a spatial resolution convention. z7-runs.csv also gives the first isolated negative. Restart from the same complete state, retaining integrated accounts. Newly free interior nodes inherit the potential and obey atmospheric Bernoulli and kinematics. Shorter bands adjoining a released patch can then extend it.

Pocket.py represents the gap normal to the sphere. Fixed θ trials end at a collar near the cut. Moving.py uses θ/θcut = x + .55x(1−x) on 128 panels in the final series. Include the change in cut angle in both stages. Use a linear gap within each curved wall element, averaged reactions, a fourth-difference filter of strength .8/16 inside the patch and first-order upwind damping for relative slip. Clip negative trial gaps, count end recontacts and reject overlap beyond .0001 R. This approximate recontact has no impact solution. The pocket chart requires a wet pole and a single normal distance. It cannot itself carry another overturn. The exterior face is free to overturn.

Locate the first minimum in θ on the exterior, estimate it by a parabola and leave .85 local gaps of arc beyond it, or 1.15 in the cut control. Estimate longitudinal speed q from the end potential slope minus wall speed along increasing θ. Use a uniform longitudinal profile and interpolate transverse velocity. In the lip trials the inner end may leave the wall. Use the normal reaction there or extrapolate its neighbour. For the trimmed sliver use the inner gap at the cut. This is a thin-sheet approximation. The projection trials repeat the potential solve once using the first recovered velocity projected onto the cut normal.

At the rear symmetry plane the outlet speed relative to a cut at radius 1+y is q − (1+y) dθcut/dτ. Cut.py differences saved angles independently. The final controls stop after five negative midpoint values, or when the outer tangent and first chord both point to increasing θ going back into the domain. A nonpositive cut width invalidates the domain immediately. These additional diagnostics came after the first folds. They test necessary assumptions of this truncation. They supply no measured separation time.

## Balances and files

Use φᵀKφ/2 plus gravitational energy relative to still water. Test Kφ against x and z for momentum and integrate boundary moments for volume and head. Keep transport through the moving cut, the sliver removed by trimming and the moving tank window separate. Include side and floor pressures, gravity and hydrostatic corrections. With outward export positive, the defects are

    Δvolume + export
    Δmomentum + export − tank and gravity impulse − (B−B₀, −L+L₀)
    Δenergy + export − integrated wall work.

Reduce.py recomputes these, checks sector sums and joins each restart to its parent. The absolute limits are .005, .02 per component and .02. Relative endpoint limits are .10 of resolved impulse and .15 of accumulated absolute work. Scale linear residuals by max(1, norm of the boundary-adjusted right hand side). The limit is 1e−7.

* [Table](z7-table.csv) gives SI forces, impulses and energies at selected times. The sharp sectors exclude the starting disk. Tilt uses the full impulse. Areas are in R². Rim and wake give the maximum front and minimum rear surface heights in R. The saved steel rows use incident total speed to scale time. Empty entries are unavailable. A balance pass alone cannot qualify a diagnostic.
* [Run ledger](z7-runs.csv) gives dimensionless terminal values, extrema, first events, status and stop messages. “lastBalanced” checks the accounts alone. “forcePass” is a force-band test. The requested depth refers to E1. Z4 has a time target. The launch arguments, code snapshot, trace, log and exit status are archived per batch.
* [Energy](z7-energy.csv) and [pairs](z7-paired.csv) use joules and N s. Energy.py checks the S3 return against Z6, sums step terms, and interpolates cumulative quantities at common times. For S2, port energy equals work + logged residual − stored energy − projection − mixing. For the sharp calculation, jet energy equals trim plus sweep. S2 wet area is fill weighted. The separate loaded area uses active load. Neither equals the geometric contact area by definition.
* [Initial tangents](z7-start.csv) use positions integrated by the original S3 end-velocity rule. Start.py checks all positions and secants. It solves one field with each local tangent in units of its own downward speed. There is no sharp time integration on steel after failed validation.

## Reproduction on Kraken

The archive is `/hoyt/keckj/splash-axis/z7`. On an allocated CPU node, run `sha256sum --quiet -c SHA256SUMS` there and then `bash code/Restore.sh`. The latter works in a new local directory, verifies the history tarball, regenerates every Kraken CSV and the SVG, compares bytes and reruns the released E1 base from its parent checkpoint. It needs compatible Python, NumPy, SciPy and the node libraries. The triangle and plotting wheels, style, Rodin tables and all motion inputs are included. Use the archived runs/PHASE/src and the arguments of the desired run for earlier variants.

The job-specific launcher is Z7-on.sh. Z7.sh stages node-local data. Batch.py discovers allowed physical cores, alternates domains and locks one slot per serial calculation before launch. The [placement log](z7-placement.csv) covers all 193 Kraken launches. Over 10 seconds, the median CPU shares exceed .999 and median local anonymous page fractions exceed .995 in both domains. Median throughput was 3.50 and 3.78 states/s across this mixture of meshes. No sampled CPU migration occurred. The separate [Demeter log](z7-reserve.csv) and logs/reserve.tar.gz preserve the outage controls. They do not enter the tables.
