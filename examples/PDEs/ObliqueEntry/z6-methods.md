# How the two calculations share a path

[Decision](z6-final.md) · [Results](z6-details.md) · [Frozen tests](z6-plan.md) · [Validation](z6-early.md)

## Motion and units

Use radius R, incident speed U and density ρ as units. Scaled time τ = Ut/R. The centre is (X,0,1−d). Positive B brakes the sphere, positive L lifts it. Multiply either integral by ρR³U for N s, a force by ρR²U for N and an area by R². W2 and W4 use R = .0035 m, m = .001397 kg, ρ = 1000 kg/m³, U = 58.41 and 56.69 m/s. Initial downward angles are 2.60° and 4.53°.

[Paths.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Paths.py) uses the S3 refined off histories at spacing 1/30, radial step 2/30, minimum radius 4 and time step .005. Integrate each end velocity over its preceding step from tangency. Interpolate positions linearly. On a coarser clock impose the secant velocity. The largest height discrepancy is 6.1e−13 R. [Check.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Check.py) also recovers the S3 velocities from B, L and weight within 6e−12 m/s. Interpolate both velocity and cumulative impulse through the first rising crossing of d = 0.

The speed estimate is |v₃ + (−ΔB,ΔL)/m| − |v₃|, with dimensional fitted minus prescribed impulses through the same time and the saved crossing velocity v₃. All later impulses and the crossing time stay fixed. The momentum defect divided by m gives a scale for the error. No load or trajectory depends on the measured exit.

## Independent fitted domain

[Water.cpp](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Water.cpp) solves the [Z2 harmonic problem](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/SharpEntry/z2-methods.md) on a 3D rectangular tank. The graph permits disconnected contact and release without prescribing a contact curve. One height cannot follow an overturning sheet or retain liquid on both sides of an air pocket. Fluid fills −H ≤ z ≤ η over a half box of length 2H and width H, reflected at y = 0. A column with reference depth s maps to

    z = η − a s,     a = 1 + η/H,     w = 1 − s/H.

The top nodes in contact lie on the lower sphere after the step, to solve accuracy. Between nodes the surface is bilinear. No cut, fill, pressure transport or radial chart from S2 enters this solver. Both codes use the same one-dimensional Rodin element routine, L1/Line.cpp. It assembles the segment P1 mass and gradient forms and returns row sums and negative off-diagonal stiffness entries.

Use their tensor product. At fixed s let ∇ denote horizontal derivatives. Assemble the transformed Dirichlet integral K from

    a |∇φ|² + 2 w φ_s ∇η·∇φ + (1 + w² |∇η|²) φ_s²/a.

Lump the transverse mass. On each horizontal–depth rectangle take w at mid-depth, the edge slope of η and the average a. Average the two opposite squared edge derivatives and use the product of mean derivatives for the cross term. The flat vertical term uses the nodal a. The sides and bottom have zero normal flux. Spacing starts at h in all directions. Beyond the central patch and below the first layer, intervals grow by 1.28 with the last adjusted to span the tank.

**Independent spatial check.** With H = 1, use η = .1 cos(πx) cos(πy) and the exact potential cos(πx) cos(πy) cosh(k(z+1))/cosh(k), k = π√2. Prescribe its top trace. [Weighted relative RMS errors](z6-harmonic.csv) at h = .025 are .00533 for the field and .00906 for projected flux. With grading, field error rises from .00457 to .00620 when the bottom interval grows on refinement. With uniform depth intervals both errors decrease at every refinement to .000719 and .00183. The norm of K applied to one stays below 1.25e−14. This checks the moving-domain operator on a smooth surface.

## One step

1. Shift the horizontal mesh by ΔX. Interpolate height and predicted atmospheric trace f at the new positions by four-point Lagrange interpolation in x. Use linear interpolation next to the ends and copy the last value. Rebuild the column metrics. Controls use linear interpolation or no shift. A separate damping test subtracts (strength Δτ/16h) times the square of the lumped line Laplacian scaled by h², in each direction on both traces.
2. Let A be the lumped horizontal area and b the new sphere underside. In the sphere footprint minimize ½φᵀKφ − Σ A(b−η)φ/Δτ with trace φ ≤ f. Set φ = f elsewhere on top. Solve by active sets with diagonally scaled conjugate gradients. Remove contact if φ > f and restore it if the free flux violates the height bound. Thus π = f−φ is a compressive pressure impulse. The projected flux q = (Kφ)/A on top gives η′ = η + Δτ q. Release has no delay or adhesion. Limits are 40 active sets and 2800 linear iterations per solve. The largest measured residual norm is 1.01e−9.
3. For ψ the solved trace, advance the atmospheric prediction using centred chord slopes and one-sided end slopes,

       f′ = ψ + Δτ [ ((q + ∇η·∇ψ)²/(1 + |∇η|²) − |∇ψ|²)/2 − Gη ].

   Here G = gR/U² in early checks. S3 applies gravity to the free body. On prescribed paths its effect is already in the motion. The matched fluid calculations set G = 0. Retaining head in the graph changes B at τ = 1 by at most 1.1e−8 on the .06 grid.
4. For x measured from the centre and n = √(1−x²−y²), add 2Aπ(x/n,1) to (B,L) and 2A/n to loaded area. Front and rear require |x| ≥ max(y,n), split by sign. Fold the other sectors into belly. Stop at contact with n < 16√(machine epsilon). A maximum centred slope of six on the remeshed input surface also stops the step after logging it. This threshold warns of steepness. It does not locate a fold. Early filter trials predate the equator safeguard.

## Balances and stopping

Double all half-domain sums. Use η′ for volume. Compute stored energy E = φᵀKφ + G Σ Aη² on the solve geometry. Accumulate work W from (ΔB ΔX + ΔL Δd)/Δτ. The momentum integral after cancelling unsteady tank pressure is P = 2Σ Aψ(−η_x,1). With T = |u|²/2, the remaining tank terms per unit time are twice the signed end integral of ∫T dz + Gη²/2 in x and −2Σ A(T_bottom + Gη) in z.

For window shift ΔX, accumulate exports on each x end with factor −2 n_x times its y weight, where n_x points out. Use η ΔX for volume, ψ ΔX for vertical momentum, −ψ Δη for horizontal momentum and (∫T dz + Gη²/2) ΔX for energy. The horizontal term includes both remap and update, each with its own trace. End terms use nodal quadrature. Test volume change plus export, P − (B,−L) − tank impulse plus export, and E − W plus export. The immersed tows begin at rest with η = min(0,b) inside the footprint and G = 0. Subtract their initial volume anomaly.

As a second accounting check, polarization gives the kinetic energy as the cumulative sum of

    −2Σ Aπq + 2Σ A(f−ψ_old)q + φ_oldᵀ(K−K_old)φ_old − (φ−φ_old)ᵀK(φ−φ_old).

These terms are pressure, trace, geometry and minus kick. Old and new vectors use the same indices through a mesh shift. The maximum difference from the field energy at G = 0 is 2.28e−8. Closing this identity does not recover the work lost when imposing contact.

[Early.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Early.py) ends the absolute interval at the first failed step. Require |dm| ≤ .005, |dx|, |dz|, |de| ≤ .02 and residual ≤ 1e−7. Relative tests apply at positive-work endpoints within that interval. Momentum defect must be ≤ 10% of resultant impulse and energy defect ≤ 15% of accumulated absolute work. Later samples are diagnostic. [Report.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Report.py) records the first failure, preceding step and last qualifying endpoint separately. A guard before output appears in the log field. Return code 3 marks an interrupted graph, 0 reaching the requested time. Neither implies validation.

## Reference motions

For E1, transform the expanding disk with radius √(3RVt) using t = T s² and r = √(3RVt) sin θ. Use product Gauss quadrature in s, θ and azimuth. V = 10 m/s is downward speed and T = 10.5 μs. This removes the edge singularity from the integral. The nonlinear graph instead starts at tangency with still water. For Z2 prescribe d = τ. For Z4 linearly interpolate from tangency to d = .005 at τ = .005 and then through every stored depth of capPrefix/6-base. Both vertical checks stop at .2. Z2 and Z4 include a disk impulse at their initial time. The graph computes that interval explicitly.

## Replay and observations

[Replay.cpp](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Replay.cpp) delegates projection and power to the unchanged [S2 Power study](https://github.com/keckj/rodin/blob/skipping-ball-soft/examples/PETSc/FreeSurface/S2/s2-methods.md), with off, both stages, dual, scheme 35, zero inverse mass and zero shear. A read-only observer uses the existing friend interface. The sources match L1/Line.h, L1/Line.cpp, L1/Water.h and S2/Power.h under examples/PETSc/FreeSurface in the soft worktree at 84cbbc5e0. The archive includes the sources and hashes. The common physical assumption is inviscid slip with immediate release under tension. S2 evolves bulk momentum, fill and a separate film. The potential approximation also assumes irrotational flow.

Across the 50 replays the largest position differences are 1.84e−12 R horizontally and 1.58e−14 R vertically. On the S3 grid the largest cumulative B, L differences against the saved trajectory over the replay are (3.83e−7, 8.90e−7) for W2 and (7.76e−6, 1.18e−5) for W4. Prescribing the final displacement removes recoil within the pressure and film stages. All sector sums close within 1e−9. S2 volume, momentum, energy accounting and stage defects and pull stay below 9.1e−11 in scaled units.

Read the [main table](z6-table.csv) by case, setting and τ. Unprefixed fields are fitted. S2 denotes prescribed replay. S3 denotes saved free motion. The fractions use S3 at that instant divided by S3 at crossing. The two flags distinguish the absolute interval and the endpoint balance test on the fitted side. S2dE includes booked losses. S2netE subtracts projection and mixing to show the change in mechanical energy plus export less work. In the [long histories](z6-s2.csv), plane velocity always identifies the imposed S3 path. Rows marked saved come from S3 itself.

* The graph area sums active contact. S2area uses positive pressure or nonzero film impulse, S2wet weights the wall by fill after transport and S2film counts film flags. The long histories retain the original pre-transport wet and pressure areas.
* Rim is the highest forward height, wake the lowest rear one relative to still water. Exclude active contact in the fitted wake. S2 samples half-fill crossings on edges within |x| < 2 and y < 1.6. For the [profile file](z6-surface.csv) retain centre sections and extrema within |x| ≤ 1.5, y ≤ 1.25. Samples are every .1. Blank S2 shape fields have no simultaneous sample.
* The [figure](z6-force.svg) uses the S3 grid. Each mean force comes from the impulse change over .1. Heights include the wet wall on the graph. The half-fill contour cannot distinguish a thin air gap or film.

## Resolution and fallback choices

[Batch.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Batch.py) lists the matrix. The matched paths use H = 4, patch .84, base h = .06 and step .01. Rough and fine change h to .08 and .05. Time halves the step and wide uses H = 5. Match and s3 use .04 and 1/30 at .005. S2 uses the same nominal h with radial interval 2h and minimum radius H. A linear shift or damping changes only the fitted side. The longer S2 runs use .10 and .04, with separate pitch, step and width changes. Exact-grid S2 replay extends to 1.6 and 1.4, past both graph stops.

For each fallback choose the largest norm of the saved resultant over 200 consecutive steps. Hold depth at the centre of that window. Let V be the local horizontal speed there. Prescribe speed V(3s²−2s³) with s = min(τ/4,1) through τ = 12. For the second tow use .05V and s = min(τ,1) through τ = 2. Interpolate the exact antiderivative tabulated every .005. The patch is 1.15. [Coast.py](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Coast.py) differences every sampled cumulative impulse after τ = 1 against that at 1. Require both endpoints to pass, then apply the same relative checks to differences of defects, impulse and absolute work.

At .8 and 1 the [sensitivity sum](z6-changes.csv) adds absolute changes of both solutions. Use the finest pitch pair (.04 to 1/30 on paths, .05 to .04 on tows), base to half step, wider tank, altered motion of the grid and damping. Add asin(min(1, momentum defect / fitted resultant)) for angle or the corresponding percentage for magnitude. Norm differences use the same fitted reference at that time. The sum mixes grids and includes failed controls. It measures sensitivity without assuming convergence or giving a confidence bound.

## Reproduction on Kraken

The archive root is `/hoyt/keckj/splash-axis/z6`. On an allocated CPU node, verify `sha256sum --quiet -c SHA256SUMS` there and run `bash code/Restore.sh`. [Restore.sh](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Restore.sh) unpacks into a fresh node-local directory. It recomputes the paths, harmonic check, tables and plot, compares them with the archive and repeats one fitted and one S2 run. It needs compatible Kraken libraries and Python with NumPy. [Archive.sh](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Archive.sh) gives the checks. The job-specific [launcher](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Z6-on.sh) and [build script](https://github.com/keckj/rodin/blob/skipping-ball-axis/examples/PDEs/ObliqueEntry/Z6.sh) document the original staging, compiler flags and link lines.

The histories archive holds every batch source snapshot and each run's arguments, status, timing, placement and raw outputs. For an individual repeat replace the path in args by the restored file of the same name. Water takes the arguments directly. Replay reads them from standard input. Run in separate empty directories. Use the batch source for earlier variants. Two preliminary output files, pilot and pilot2, predate source snapshots and are excluded from all tables.

The allocation exposed 24 physical cores on each of NUMA nodes 6 and 7. The placement helper intersects CPU and memory masks with topology and removes sibling duplicates. Workers alternate between domains. Each binds its core and memory strictly before starting, with one thread. In [10,550 samples](z6-placement.csv) there were no CPU misses. Anonymous page observations counted 93,289,589 local and 5,883 remote on node 6, 36,726,154 local and 4,667 remote on node 7. These include repeated pages. Median worker CPU fractions were .991 and .990 and median rates 10.54 and 13.75 steps/s across mixed workloads.
