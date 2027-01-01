# F1 methods

The [plan](f1-plan.md) was pushed at 2cb78ffed before the study, from 84cbbc5e0. See the [decision](f1-gates.md) and [numerical evidence](f1-details.md). No shot data set a coefficient or a mesh repair.

## Observation and archive

The [figure and movie notes](f1-details.md) use the previously registered Belden V2 exposure times. The figure labels use the paper's clock. Playback seconds locate frames only. Entry and exit estimates use optical measurements. See the [S3 conventions](https://github.com/keckj/rodin/blob/skipping-ball-fold/examples/PETSc/FreeSurface/S3/s3-methods.md).

[Evidence.py](https://github.com/keckj/rodin/blob/skipping-ball-fold/examples/PETSc/FreeSurface/F1/Evidence.py) checks the S3 manifest digest and all 96 input files. Each trace, metadata file and skin connectivity file comes from the same run. Take the first accepted endpointHits and first ordinary multiple independently and compare both with s3-shots.csv. The endpoint test includes directions through reversed cones. The water test uses old supports and predicted corners. No new intersections can be located from connectivity alone.

Convert nondimensional t to ms as 26.2 t/U. Subtract 4/(w + √(w² + .004g)) ms for ballistic tangency, with downward speed w in m/s and g = 9.81 m/s². Use 26.2 z and 26.2 (z + low) for centre and lowest point in mm. Save minJ, iteration count and compression at the first flagged endpoint. The [figure](f1-fold.svg) joins two detection times for each run. Its lines do not represent uncertainty intervals.

## Fitted water

Fit tetrahedra to the actual triangles. A ray can meet the wall arbitrarily often. Two disconnected pieces have different cell and pressure indices even when coordinates coincide. This avoids both a single height and a prescribed outgoing rim. It requires a valid triangulation as contact changes. The implementation constructs the verification geometries and local replacements only. It has no general remesher for a moving ball.

Use unit density and nondimensional coordinates. Keep liquid amount m and constant laboratory velocity u per cell. Forms.cpp builds a Rodin LocalMesh and assembles the P1 gradient form. It returns the volumes V, physical basis gradients and stiffness in input numbering. Water.py uses these data for the discrete operators. NumPy and SciPy handle geometry, sparse solves and the linear fit. No second finite element library is used.

For local vertex f the opposite outward area vector is S = −3V∇N_f. For straight vertex paths, integrate the quadratic area vector by Simpson's rule to obtain S̄. The signed sweep W is Δt S̄ dotted with the mean of the three vertex speeds. Check positive endpoint volumes and ΣW = V′ − V cell by cell. Each shared face has opposite signs on its two sides.

### Pressure impulse

Let M repeat m for the three velocity components. The inverse vanishes on empty cells. G maps an impulse to integrated gradients. T maps the same impulse to material nodal loads.

* In the nodal comparison G uses V∇N and T uses the consistent triangular mass times the normal. On full cells check GᵀM⁻¹G against the assembled Rodin stiffness.
* In the face scheme G uses S̄. At fixed geometry this is the integrated gradient of the Crouzeix–Raviart basis 1 − 3N_f. A material triangle contributes S̄/3 to each vertex in T. Nonnegativity applies to the face impulse degrees of freedom. It gives no pointwise sign guarantee inside an extrapolated linear polynomial.

For partially filled cells share the void V − m among faces in proportion to area magnitude. Denote each share by d and sum incident d/Δt into g. For full cells both vanish. With material speeds w and impulse p solve

    A = Gᵀ M⁻¹ G
    b = Gᵀ u − Tᵀ w − g
    p ≥ 0,  A p − b ≥ 0,  p · (A p − b) = 0
    u⁺ = u − M⁻¹ G p,   material impulse = T p.

Fix p = 0 at outlets, free surfaces and supports touching empty cells. Apply complementarity on the remaining indices. Use diagonal scaling and a primal active set. Reject singular systems or failure to settle within 100 iterations. Check the original residual after scaling. The absolute verification limit is 1e−10 in test units.

Check actual momentum change plus material impulse. The paired wall velocity gives water work −w · Tp. Its excess over the measured kinetic change is ½‖u⁺ − u‖²_M + p · g. Check both sides separately. These are prescribed-wall cases except for the flooded impulse below.

### Transfer

Take the outgoing request Δt S̄ · u⁺ − W − d for each cell face. For an interior face subtract the positive request on the right from the positive request on the left. Set wall transfer to zero and permit export only at outlets. This defines one signed sweep q. Let B count outgoing sweeps positively and incoming ones negatively.

For the corrected transfer (remap), if V′ + Bq falls below m, solve the obstacle problem with BBᵀ and right hand side m − V′ − Bq on cells. Include only interior faces and outlets in B. Add Bᵀμ to q for the nonnegative solution μ. This gives a sufficient capacity bound. It changes transfers without applying a physical impulse. The dry impact control tests that limitation.

Orient the corrected sweeps from donor to receiver. Let H have diagonal V′ plus outgoing volume and entries −|q| in the receiver row and donor column. Solve

    H [c′, c′u′] = [m, m u⁺],    m′ = V′ c′.

Use the same donor values for exported mass, momentum and energy. The implicit solve handles thin cells without clipping. Check filling, local residuals and global changes including export. The kinetic loss equals half the sum of old mass times |u′ − u⁺|² and each internal transferred mass times the squared jump in final velocities. Compare this sum to the energy difference.

### Solid response

Use the S1 nonlinear material at rest with speed scale 10 m/s. Stack similar N4 skins from radius 1 to 2 with 2, 4 or 6 intervals, split each prism into three tetrahedra and check every interface area. Prescribe initial translation −e_z, still water, outer pressure zero and exact reflection at y = 0 by eliminating the normal water velocity there.

Response.cpp forms the tangent volume constraints with Material::project. For nodal load map L and constrained inverse mass C, add LᵀCL to the water operator on the skin. Use the same L for the incoming normal speed and the actual combined kick. Compare the quadratic work with the independent kick and twice its kinetic energy from rest. Check x and z momentum and the total loss against half the combined jump norm. Values are for the half domain in water units. This instantaneous solve excludes the finite deformation, gravity, film iteration and accepted-displacement work correction needed in S3.

## Test data and sharp reconstruction

Checks.py contains the following controls.

* In the unit cube set bottom speed 1 + .5 cos(πx), side slip and upper pressure zero. From rest the exact impulse is 1 − z + .5 cos(πx) sinh(π(1 − z))/(π cosh π). Compare at face or node positions and compare −∇p at cell centres with volume weights. Wall work is 1 + .125 tanh(π)/π. This test has no transport.
* For bottom height .1t² and fixed open top 1, use secant wall speeds through t = 1. The exact integrated impulse is the integral of .2(1 − .1t²). Place the last interior plane at 1 − ε for thin tests.
* For the divider alternate closed and open six steps of .01 across x = 0 in [−1,1] × [0,1]² with open top. Duplicate seam vertices on closure. Start the sides with x velocities 1 and −.25.
* For dry and impact tests use a unit column, speed 1 and Δt = .025. Add the empty layer above moving water or below resting water. Exact export is max(0, Δt − ε). Only the latter requires impulse 1 when Δt > ε. In event mode remove the gap at known contact and use the time left.
* For the layers test the domain height is 1. Set g = .01, a = .1, b = .9, l = a + (b − a)(1 − 1/√2)/2, r = 1 − l. Compare [g,l], [.5,r], [b,1−g] with [g,a], [l,.5], [r,1−g]. The signed difference alternates over [a,l], [l,.5], [.5,r], [r,b]. Symmetry cancels the zeroth and centred second moments. The chosen l cancels the first. Each tetrahedral slice area in a single vertical slab is quadratic in height, so every cell stores the same mass for both. The nearest interface at both vertex heights is g away. Check the exact fractions before rounding to 14 decimals for the common input. The first plug alone recoils at contact. Its thickness equals the exact impulse per unit area.

For the S2 crease remove [−1,1] × [0,1] × [−1,1] from [−4,4] × [0,2] × [−2,2]. Set pitch 1/n and include z = .5. Translate solid x by 4(1 − |2t − 1|)(max(0,z − .5) − 1/16) for 0 ≤ t ≤ 1. Taper the displacement to zero on the fixed exterior. Only z = 2 discharges. At peak shear intersect the fitted faces with λ(2,.5,1) and check the extra hit at the tank, λ = 2. Compare the inner interval with S2 CreaseCheck.

1. For the first opening solve a linear program minimizing the largest volume error. Require nonnegative normal clearance at every incident vertex. Then insert one point per open triangle. Move its centroid towards the opposite tetrahedron vertex by the ratio of gap volume to final cell volume. Subdivide into three wet children. Check total child volume against capacity, transfer on the reduced parents and give all children the parent's final velocity.
2. On the second step freeze the pressure update before fitting the new free surface. With the rim on the moving wall, integrate each free triangle's relative flux along the straight paths. This is affine in the motion of the shared apex because the repeated displacement cancels in the triple product. Solve three equations for that motion, or pool their sum and move along the ray to the opposite vertex. Also try one new centroid per free triangle and one flux equation per patch.
3. Check orientation and clearance, then relative normal speeds on coplanar rims at both eighth points. Recheck the analytic solid inequality from interior points after min(.01 Δt, 1e−7). See the [crossing](f1-details.md) for coordinates. This is a trajectory diagnostic of the proposed constant velocity field.
4. For edgeforce add paired normal reactions at the most restrictive endpoint of each rim segment. For supported allow only edges of a wall triangle with positive pressure in the unaugmented solve. Recheck the support after solving. This is the tested adaptation of S3's positive-pressure condition for vent. It is an assumption about discrete support. A free edge alone has zero wetted area.

## Reading and replaying the results

The [table](f1-table.csv) maps to runs/batch/run. Empty cells do not apply. A control label means no specific audit flag. It gives no overall pass. Errors are absolute maxima over the recorded prefix. Projection and mixing are minimum step losses, min_p the lowest pressure impulse, wall and export the corresponding sums. The steps field gives the count for a history, radial intervals for sphere, a geometry index for layers and the first step denominator for split. For substep the last number in the run name divides the second step alone. The thin field gives −log₁₀ ε. For the split tests use second_ fields for the second pressure solve. No failed trial advances beyond its test.

On Kraken use a new dedicated splash-fold-f1 allocation after checking oarstat -u. The original command was

    oarsub --project hysop --name splash-fold-f1 -l /nodes=1/core=96,walltime=24:00:00 "sleep 86400"

Set JOB and NODE from the running allocation and export both. Use the launcher beside astra or its copy in the F1 example. For a replay point the wrapper and the guard in Run.sh at the same fresh archive. Leave the S3 inputs read only. The wrapper checks job identity and uses oarsh. On the original 96-core allocation each of the four batches fit at once. The largest needs 84 physical slots with this launcher. Run from the work directory.

    ./on.sh start
    ./on.sh sync
    ./on.sh init
    ./on.sh forms
    ./on.sh campaign
    ./on.sh 'python3 src/examples/PETSc/FreeSurface/F1/Audit.py'
    ./on.sh collect

The stack, ball meshes and S3 records are staged under node-local /tmp. The reference campaign used D1/placement.py to enumerate allowed domains and physical cores, remove siblings and distribute independent workers across domains. Strict memory and CPU binding precede numerical initialization. The slot locks persist for each worker. The logs include actual CPUs and repeated anonymous page counts. The [status](f1-status.md) gives the measured distribution.

Campaign.sh lists every argument. To reproduce only the decisive comparison after forms use

    ./on.sh 'batch witness substep,substep,2,1024 substep,edgeforce,2,1024 substep,supported,2,1024'

Inspect values.csv and children.csv under runs/witness. Audit.py requires the full four batches. Compare.py additionally uses the earlier duplicate campaign. The final archive includes exploratory work under separate batch names. Verify MANIFEST.sha256 with sha256sum --quiet -c on an allocated node in /hoyt/keckj/splash-fold/f1. The final log and manifest digest were added to the branch after sealing.
