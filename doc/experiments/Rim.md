# Resolving the moving water boundary

The fitted P1 water mesh can follow an ejected sheet only while its boundary triangles resolve the sheet. Use an optional target spacing r in ball radii in the local PETSc_Replay and PETSc_Entry examples. The background spacing h still sets the original grading, gap tolerance and relaxation scales.

Append `--rim 0.05` to an [imposed replay](ObliqueEntry.md) at h = .20, or to an Entry command for skip or incline. A value r = h writes diagnostics only. Omit the option for the original path. Refinement takes place on accepted states, before assembling the next pressure problem. It includes the approach and the saved endpoint.

For each surface edge of length L > 1.5r, mark it if the midpoint is within 2r + L/2 of the current triangular skin, within that distance of the closed smooth sphere for incline, or either endpoint is at least r above the still level. The L/2 allowance includes any edge intersecting the two-spacing band. The length threshold allows a square diagonal and modest motion before the next bisection. These are geometric meshing choices. They provide no physical model for breakup.

Bisect each marked edge throughout its incident tetrahedra and surface triangles. First propagate to longer edges in the star and repeat the surface scan until none are marked. The boundary as a set is unchanged by each split. The refined trail remains in the wake. Midpoint interpolation reproduces the P1 velocity and preserves the exact integral of linear momentum. The lumped quadratic energy and angular moment can change. Restore angular momentum with the same bounded correction as for the moving mesh. The cost in half-domain joules per state appears in rim.csv separately from the step transfer.

The file reports counts, the root mean square and largest edge length in radii in the final band (two spacings by midpoint, or raised endpoint, counting each incident surface triangle), maximum height anywhere and behind the current centre in metres, the rear peak coordinates and its vertical water velocity in m/s. A projected maximum can be hidden behind the solid. Interpolate these scalars in time, never the vertex indices. Very small folded cells and the dense response on contacting degrees of freedom can limit the attainable pitch.

## Reproduction and tests

Use the original N4 motion, retaining 0 to 4200 µs from release. Run PETSc_Replay in each of three fresh folders with arguments `motion .20 100 100`, `motion .20 100 100 --rim .20` and `motion .20 25 100 --rim .10`, using absolute motion paths. Run `python3 Rim.py plain monitor refined --pitch .10` with these directory names. The first two runs exercise the aligned storage of the surface moment Jacobians at contact, compare every history field except wall time exactly and check contact impulses. The third checks local edge lengths, propagation, kinetic cost, volume, orientation and conformity by boundary keys after deformation. All three are local examples. The test requires NumPy.

## Single-change replay diagnostics

Append one `--test name` after the optional rim pitch. Compare against an unmodified replay at the same spacing and time step. These diagnostics are confined to Replay. Each test changes a discrete operation or removes a force. No contact angle or traction parameter is introduced.

| Name | Operation |
|---|---|
| sharp | Disable the normal displacement of folded crests. Retain the quality and intersection checks. |
| noslide | Set the tangential ALE slide to zero. Retain the water's normal velocity. |
| material | Use the water velocity for the tangential motion too, before the existing repairs. |
| tangent | Keep the surface part of the element quality correction tangential even after eight sweeps. |
| angles | Admit non-opposing skin and water facets to the gap search unless their common projection direction degenerates. This tests orientation filtering, with no prescribed wetting angle. |
| tight | Measure the existing gap and contact residual tolerance relative to r instead of h. |
| inviscid | Suppress the water viscosity operator. |
| nocap | Suppress water surface tension in both the predicted load and the implicit surface stiffness. |
| midpoint | Transport by the square-root mass midpoint rule with the full donor edge weights. |
| minmod | On the same midpoint rule, use the existing two-star slope limiter. |
| recovered | On the same midpoint rule, use the gradient recovery of commit bb9d6eb53. |

For the last two tests, compare first with midpoint. The recovered rule lumps the tetrahedral velocity gradients onto vertices with volume weights. It reduces each symmetric donor weight according to the relative discrepancy between the edge jump and the trapezoidal line integral of the two gradients, capped at unity. An affine field gives zero dissipation weight. The midpoint scheme imposes no local maximum principle. Report the fastest water speed and transport loss with it. An unsuccessful mesh or contact check terminates that comparison at the last accepted step.

## Deep control and transport on a free ball

Replace `--rim r` with `--deep-rim r` in either example to also refine below the impact point at release. Use the same r in each pair. The starting cylinder has horizontal radius 1.5 R and depths 0.5 to 1.75 R. Both endpoints must lie below the top plane. Test the midpoint against the side and bottom. Bisect edges longer than the body diagonal of a cube with side r, including the same longest-edge propagation as at the surface. The initial cylinder travels with the water mesh. Only the surface criterion is applied again between steps. This experiment separates the initial interior spacing from the boundary criterion. It does not impose a new spacing under the ball for its entire trajectory.

For a matched check, run the .10 replay above again with `--deep-rim .10`. Pass the new directory to Rim.py with `--deep`. Release must have more water cells, the same integrated volume and first moments and identical initial coordinates on all free triangles. Check all subsequent volume and boundary keys separately, since surface motion may differ.

For PETSc_Entry change the single donor argument `-1` to `recovered` to use the gradient estimator described above. Keep the pulse length, boundary and deep mesh option fixed. Check the prescribed skin with the corresponding Replay switch before interpreting a free exit. Both use the same gradient and transport code. The original positional argument and options remain the defaults.

## Checking the shot after separation

The water wake continues to evolve after the ball leaves. To test its influence on the dry trajectory, append `--flight` last to a compression-only skip. The water step must be a proper divisor of 100 µs and a multiple of the material step limit. Once at least one output interval (1 ms) has passed since the last loaded step, test at multiples of 100 µs from release. If every solid node is above still water and the centre moves upward, change only the water step to 100 µs. The solid uses the original substeps throughout. Recompute the pressure and check for contact as before. Terminate on renewed contact, descent or loss of clearance above still water. This experiment is for an outgoing shot. The contact test on a longer step can miss a short event. Check overlap with a fixed-step run.

At the change of step, dry.txt contains release time in ns, number of solid nodes and step index, followed by one line per node of position, velocity and lumped mass in solver units. The solid can be checked independently from this state. For zero contact force its only external acceleration is gravity.

For a reproducible check use a true-volume N8 half ball in two new directories. Pass the same mesh path followed by `skip .20 25 30000 21.32 0 2.0829304889566185 6 12.5 -1 1 0 0 31.9 off --rim .20` to PETSc_Entry. Append `--flight` in the second directory. Run `python3 Flight.py fixed flight` with these directory names. Repeat at 12.5 µs. The test compares every accepted state before the change, all contact impulses, every common dry centre, solid energy, and solid nodes at 1 ms intervals through 30 ms. The two water histories may differ after the step change.

## Results

The [water and exit comparisons](rim/q8-final.md) give the measured change in rear height and late braking. See the [free-shot tables and launch arguments](rim/q8-v2.md) for the matched V2, A and B calculations, the deeper starting mesh and the limits of the finer runs.
