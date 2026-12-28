# Does a loose fabric skin change the outgoing velocity?

[Comparison with the film](CoverResults.md) · [All computed errors and controls](c1-table.csv)

[Input scales and criteria](CoverBounds.md) · [Earlier traction law](EntryTraction.md) · [Opening constraints](WaterSeparation.md) · [Mesh and stage controls](SolidShots.md)

The [2016 experiment](https://www.nature.com/articles/ncomms10551) used a loose Lycra cover. The experiment does not supply constitutive data for it. Each option represents a separate limiting case. No simultaneous fit of several cover inputs is defined.

## Running one shot

Build PETSc_Entry and PETSc_CoverCheck. Run the latter in an empty scratch directory. It checks areal mass, volume, inelastic capture of resting water, membrane work, traction on a triangle, and the eligibility and impulse limit for a separated wet face. In a separate scratch directory use the P1 half ball, for example

```sh
PETSc_Entry ball4h.mesh skip .20 100 30000 21.32 0 2 6 12.5 -1 1 0 0 31.91 off pickup .6 bisect
```

Omit the pair `pickup .6` for the control. Replace the pair with a single row from the following table for each independent run. The opening rule on the command line stays off. The bridge option installs its own restricted opening problem. A zero input disables each option. For refinement change the mesh to ball12h.mesh, the pitch to .15 and the water step to 50. The 2 mm gap is physical clearance at the bottom of the mesh, including the bulge if used.

|Argument|Unit|Action|
|---|---|---|
|cloth|g/m²|Lump dry mass on the reference skin, moving with the ball at release.|
|pickup|kg/m²|Mix in resting water once per material triangle at the end of its first compressed step.|
|cf|dimensionless|Use the existing limited slip traction on the loaded area.|
|bridge|mm|Allow finite separation for tensile loading on wet rear-facing material.|
|bulge|mm|Shear the stress-free envelope vertically by the given amount at x = R. Negative values reverse the tilt.|
|knit|N/m|Tie a massless tension-only network to the material surface.|

## What is conserved?

In solver units the reference mass per area is divided by density times radius. Each triangle contributes a third of its mass to each vertex. Pickup uses the accepted positive multipliers, so repeated solves, multiple cuts and rewetting cannot spend the same capacity twice. The stock of water initially at rest has weight balanced by support up to capture. It represents water unresolved by the bulk mesh. The fitted tank retains its original volume. The model omits drainage, entrained air and the flow that would supply this stock.

For node mass m, velocity v and increment d, the updated velocity is mv/(m+d). The lost kinetic energy is md|v|²/[2(m+d)]. Both momenta at the node, linear and angular, are unchanged during this operation. The next interval uses the increased inertia in every stage, contact mobility and gravity term. The history columns px and pz include water, solid and attached mass, less initial momentum, gravity and boundary impulses. Use the mass at the **start** of each interval to integrate gravity. An independent check sums −j n on the ball from cuts.csv, adds the applied split traction if present, and compares with the change in carried momentum after removing gravity.

For a reference triangle of area A and edge stretches λₖ the network energy is AK Σ max(λₖ − 1.05, 0)²/3. At equal biaxial stretch λ above take-up it gives nominal tension K(λ − 1.05) in each direction. The discrete gradient takes the secant of each squared extension in edge length and multiplies by the sum of endpoint edge vectors divided by the sum of endpoint lengths. Opposite nodal forces have the same midpoint line of action. Work equals the energy change even on crossing the slack threshold. The truss directions follow the mesh and have no inferred weave orientation. The shape option changes the entire reference envelope through a determinant-one map. It does not resolve a separate flexible fold.

A bridge requires a material triangle with at least one earlier accepted compressive cut. Rebuild the eligible support at each step. On each water triangle keep the closest projected eligible witness within reach with negative horizontal normal, using the common projection direction along the bridge. The same penetration guard as in ordinary contact applies. The existing negative-only projection caps pull at 99 kPa times area times step. The opening constraint limits relative speed, without driving separated endpoints together. The original swept cuts handle compression. A previously wet face stays wet and can meet a different part of the free surface. The pressure ceiling alone cannot bound the area or the total load.

## Reading the files

All extensive solver columns refer to the half domain. For an active new option cover.csv contains original-rubber centre coordinates and velocities in SI units, additional carried mass, unspent water stock, network energy and cumulative capture loss. The reported history.csv centre includes the carried mass. Comparing the two avoids interpreting a change in the distribution of newly attached water as core translation. For pickup use the original rubber centre in the film comparison and distinguish its velocity change from the external contact impulse per initial mass.

Measure 25 positions from 16 through 28 ms after ballistic tangency. Interpolate between saved time rows. Fit a straight line in each coordinate with a free intercept. Use the velocity norm and upward angle and also report the fit over just the unloaded stations. Compare separate component errors and changes within the same executable and mesh. The fixed-scale film intervals describe reading sensitivity, without a statistical model for centre bias or solver error.

## Reproducing the table

Run [CoverReport.py](../../examples/PETSc/FreeSurface/CoverReport.py) with the two batch directories as arguments from a scratch directory with NumPy. Each batch has a directory named off and one directory per test. Each contains the original solver CSV files, the integer exit code in a file named exit, the command and settings in spec.json, and optional placement samples in placement.csv. The archived directories run1 and run2 use this layout. A label starting with zero- is an explicit zero input. The reference label denotes the pre-change binary and legacy denotes the earlier incidence.

In c1-table.csv, B and Z are the velocity-based estimates and bulkB and bulkZ are the full applied impulses divided by the carried mass at release. The delta columns subtract the same-build control. The film columns subtract the stated targets. The gain is the reduction in velocity-vector distance in m/s. The promote column evaluates the numerical screen per row, with the N4 results used for selection. The match column checks the two fits on one mesh. A calibration requires agreement across both. The columns assemblyNs, bodyNs and halfNs give maxima of absolute residuals in N s for reconstructed loads, carried momentum and total momentum.
