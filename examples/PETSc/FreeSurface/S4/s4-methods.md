# How to repeat the force checks

[Plan](s4-plan.md) · [Data](s4-table.csv) · [Measurements](s4-sources.md) · [Results](s4-details.md)

## Motion and force

Use R = 3.5 mm, U = 57 m/s, ρ = 1000 kg/m³, q = ρU²/2 and τ = Ut/R. Divide both forces by qπR² = 62.518 N. For scale, Re based on diameter is 399,000 at ν = 10⁻⁶ m²/s and Fr is 218. These prescribed tests omit gravity, viscosity, spin, recoil, surface tension and gas dynamics. Ambient pressure applies at the free surface and open boundary, hence σ = 0. No vapour pressure drop is imposed across the cavity.

A translates down from tangency. Centre height is 1−τ in R. The whole sphere is below the initial surface for 2 < τ ≤ 10. B translates horizontally from rest in the water at fixed centre height 1−d. B4 to B10 denote bottom depth d = .4 to 1. Initially the water is still, with a one-cell transition across the plane. B has an impulsive start. Exclude startup from both scores.

S2 uses both stages, dual, scheme 35, slip. The nonnegative pressure projection changes velocity. The separate volume remap carries donor momentum. Film imposes the normal velocity on retained wall water. Scheme 35 suppresses film on upward-facing supports. Off forbids a tensile total impulse. Vent also requires positive pressure for film. Bound allows a net deficit of 99 kPa and on removes this limit. Neither changes the ambient gas pressure.

Raw S2 drag and lift columns are reflected impulses in ρR³U. Use 2/(π Δτ) times the sum over the window. A drag uses raw lift. B uses drag against motion and lift up. Tilt is atan2(D,L) from vertical. Average on 7–10. Span is the range of the last three unit means, sd is the population deviation over all steps there. See [unit means](s4-units.csv). The [checks](s4-checks.csv) include force reconstructed from rings, work increments, the imposed motion and cumulative balances including boundary fluxes.

## Wall and wake

In a reflected half-domain use coordinates (x,y,r) with physical position r(fx,fy,1−2f), f = 1/(1+(x²+y²)/4). Pitch h grows by a factor 1.16 past 1.6 in the chart. Radial pitch starts at 2h and grows from r = 1. The table gives requested minima and actual endpoints. Inflow uses the flat exterior, with quiescent incoming water. Every finite chart omits a cap about the positive z axis. Its angular ports cut the wake. Check their wall load separately from the outer radius.

A private build accepts depth and chart size. Its observer reads the two impulses after film. Assign each support to the [5° ring](s4-rings.csv) of its wall vector relative to motion. Add signed axial force from both stages. Tensile counts the axial contribution where their sum pulls. Edge is the sum of magnitudes at wall supports touching an angular port. EdgePct divides its mean by the mean sum of magnitudes over the wall. The [nose table](s4-nose.csv) groups these rings. AxialPerArea is π times ring drag divided by summed wall area in R².

For A, convert area S to an equivalent cap angle acos(1−S/(2π)). Active takes positive pressure, full takes initial step fill ≥1−10⁻⁷ and wet weights by initial fill. None identifies a photographed contact line. Ring fill and the next radial layer use end-step water. Rear covers represented angles ≥90°. The [wake probes](s4-wake.csv) group end-step volumes by centre-relative z in [z,z+1) and cylindrical radius in [r,to_r). Fill is liquid volume over represented volume on 7–10. Peak and after2 are maximum individual fills there and after immersion respectively. A blank with zero volume is outside the chart.

## Loss accounting

At fixed unit speed, wall work divided by distance gives D. For each of the following energies in ρR³U² multiply the window sum by 2/(π Δτ).

    D = pressure loss + film loss + mixing + retained + exported
    retained + exported = fluid pressure work + fluid film work − mixing

The two projection losses are wall work less fluid work in each stage. Mixing adds the kinetic variance of arriving and retained masses relative to the mixed velocity. It conserves momentum, changes the state used by film and later pressure, and has no separate wall impulse. Retained uses the change in stored kinetic energy. Export follows by subtraction and the solver checks the balance with its own port flux. Lift does no work here. [Changes](s4-changes.csv) are run minus reference at the same law, motion and times. MixPct changes are percentage points.

For the [existing S3 rows](s4-existing.csv) use the first rising bottom crossing. Water brake impulse is m times the fall in horizontal velocity. Lift impulse is m times the rise in vertical velocity plus mg times duration. Use interpolated velocity and time. The S3 energy ledger includes the complete crossing step. Depth is the recorded maximum. No S3 shot was run again.

## Two sharp calculations

**Moving Z2.** Sharp.py runs the archived Flow.Entry and Meridian.py with prescribed speed, G = 0, a spherical wall and a closed tank. Use the original disk start at .005, release enabled at .2, a negative pressure patch spanning two cut thicknesses, cut .85, drain .20 after .25 and filter .55. Quadratic axisymmetric elements solve for the potential and its Eulerian time derivative. Advance the surface and its potential by explicit midpoint. Integrate the resulting pressure impulse J, including the same initial estimate. The cut removes spray and estimates its outgoing mass, momentum and work. A lost boundary or a bad balance invalidates later samples.

Sharp dt is a cap. Edge_or_cfl is the displacement multiplier. The first six tests use trim .30 or .33 after release. For supplemental runs, start at .30 and apply the listed trim from τ = 1. GrowthFactor multiplies the grading increment for fine starts below h/2 on the released outer surface. The pressure and release tests stay fixed. Report validTo just before the first cumulative defect exceeds .01 in volume, .02 in momentum or energy, or the solve residual exceeds 10⁻⁷. ValidMean covers 2 to validTo. A late D with balance false is diagnostic only.

The [earlier comparison](s4-matched.csv) cuts cumulative impulse at 2.38 and 5.38 by linear interpolation. Only sharp histories valid through the end enter. Its sharp ring check integrates stored endpoint loads by trapezoids. Its momentum and work checks subtract 2Δdp/(3π) and add 2Δde/(3π) to the impulse result. Here dp and de are the signed cumulative Z2 defects. S2 uses step impulses prorated at both cuts. Angle is sharp contact or S2 active area expressed in degrees.

**Steady check.** Steady.py reuses the Z2 harmonic elements and wall quadrature in the body frame, z downstream. Set Φ = z on the inlet and side, Φ_z = 1 at the outlet and zero normal speed on wall and wake. Join the sphere at (sin θ,−cos θ) to a spline of initial slope cot θ and natural end. Use quadratic boundary panels. Solve simultaneously for θ and the remaining knot radii by least squares on wake speed minus √(1+σ) at four points per panel. The linearized slip condition contributes −∫ δn uₜ ∂ₛv dS to the harmonic right side for normal displacement δn, plus −2πr δr v at the outlet. Limit the step and remesh. Stop below 10⁻⁵ in the largest proposed change or at 40 evaluations.

Use Cp = 1+σ−|∇Φ|² relative to the cavity. Integrate Cp times the axial normal out of the liquid over the wall and divide by π. For a separate check, subtract unit-speed mass flux from axial momentum flux. The side term cancels, leaving

    D_flux = σ r_out² + (∫outlet uᵣ² dS + ∫inlet (u_z−1)² dS)/π.

Recover inlet velocity from the boundary reaction with a consistent mass matrix. Check peak speed error, linear residual, clearance at quadrature points, minimum Cp and force against flux. Dspan and angleSpan here cover the last five iterations. The model enforces irrotational flow with a smooth tangent departure. It omits the entry transient and the physical boundary layer.

## Reproduction on Kraken

The archive at `/hoyt/keckj/splash-soft/s4` contains source in `src`, the installed stack tarball and launch copies in `inputs`, Z2 files in `axis`, and the three binaries. See `logs/versions` and `logs/topology-2137241`. Build and run in fresh scratch. Keep the sealed directory read only. The wrapper checks the assigned node and job before oarsh. On the node the S4 scripts run from the staging root with S = src/examples/PETSc/FreeSurface/S4.

1. Run `bash "$S/Run.sh" init`, then actions `check`, `loads` and `probe`. Only the node-local source is instrumented. The inputs come from the read-only Z4 stack and Z2 archive. The original binary was saved before instrumenting.
2. Use Run.sh batch with each name in Batch.py, one batch at a time for a simple replay. Use `bash "$S/Cases.sh"` for the production steady set. Each exploratory steady folder has its own script and arguments. Use Verify.sh replay for the two original histories.
3. Run Run.sh reduce and Verify.sh check. To recheck the archived results alone use `sha256sum -c SHA256SUMS` from the archive root on a compute node.

The placement helper intersects CPU and memory masks with the physical topology, then alternates free cores between the usable domains. Each worker binds CPU and memory before loading data. One thread per process. [Auxiliary samples](s4-aux.csv) omit unbound launcher samples. Page counts sum observations on mappings with anonymous pages, including shared pages. Timing includes sampling delay. A lost monitor left three return codes unknown. Their exception logs and traces remain in the archive.
