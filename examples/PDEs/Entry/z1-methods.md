# What is resolved by a meridian calculation?

The [protocol](z1-plan.md) defines the continuum approximation and the acceptance bands. The [unit checks](z1-early.md) reject direct MMG interpolation on volume and energy grounds. The alternative keeps the body fitted and allows a water front inside the mesh. Use the meridian of the water with pressure on Rodin P1 triangles. Liquid volume and Cartesian meridian momentum reside on the corresponding vertex control volumes. This is a conservative mixed discretization with a diffuse front. An angle with water in its control volume need not carry pressure.

## Geometry and pressure

Use y positive **down** relative to the translating centre in the code, so physical height in radii is 1−d−y. Coordinates are r=s sin θ and y=s cos θ with s ≥ 1 and θ from the downward pole. For the cylinder after the equator set r=s and y=π/2−θ. The upper computational boundary is at θ=π. In the straight extension θ is a length coordinate in radii. For n intervals per quadrant the surface pitch is π/(2n). Use radial increments starting at h and growing by 1+γ, merging a final remainder smaller than half a pitch. Unless varied, γ=.10, h=1.6/n and the nominal outer radius is 6. The last row holds reservoir data. The prescribed velocity face is at the midpoint of the final interval. The exterior velocity is zero in the laboratory, the upstream fill at that row is the undisturbed level, and the moving surface admits a mass flux. This is a truncation of the exterior problem.

The weighted weak pressure stiffness before stabilization in the spherical part is

    2π ∫ sin θ (Pθ qθ + s² Ps qs) dθ ds.

On the extension it is 2π∫s(Pθ qθ + Ps qs) dθ ds. Grid.cpp assembles these forms on a uniform logical triangulation using Integral(metric * Grad(p), Grad(q)). On a right triangle the legs carry the two diagonal metric entries. Integrate each half of its dual face and use the midpoint in the other direction. Sum both triangle contributions. Thus in a spherical ring the normal conductance is 2π s_mid² Δ(−cos θ)/Δs, and the angular one is 2π sin θ_mid Δs_dual/Δθ. Take the off-diagonal entries with sign reversed. Dual volumes and signed vector areas integrate the physical factor 2πr. The axis has zero area. Radial impulses and remapped radial momenta on the symmetry axis are projected to zero and the latter kinetic loss is counted. An initially still filled volume is the analytic intersection of each spherical sector with y≥1. No prescribed contact radius enters.

## Time step and work

Use density one in scaled variables. Write m_i, D_i and f_i=m_i/D_i for the initial mass, capacity and fraction. On a face e oriented i→j use S_e for the integrated outward vector area, ℓ_e for the distance along the coordinate line, z_e=P_i−P_j and α_ie=f_i/(f_i+f_j). A dry pair has no velocity or pressure load. Let G_i P be the sum of α_ie S_e z_e at each end, with the same vector sign on both ends and the stated axis constraint. The scalar reaction J is the sum of P over wall supports weighted by their downward projected area. Upper spherical supports carry the opposite sign. The straight continuation has no vertical projection. The paired velocity is the α-weighted average. For any admissible velocities and translation V,

    ∑ u_i · G_i P − V J = ∑ z_e S_e · (ū_e − V e_y).

Include prescribed zero exterior velocity in the right side at the far face. This identity follows from vertical area closure. The numerical transpose residual uses both sides separately with the actual kick. The incoming liquid fraction does not enter this identity as a multiplier on the area.

Use the larger of the assembled stiffness and

    ∑_{i on e} α_ie/(m_i ℓ_e) ∑_{b at i} α_ib |S_e · S_b| ℓ_b

for mobility K_e, taking a dry endpoint's contribution as zero. Weighted Young inequalities on all incident face pairs bound the kick norm squared by ∑K_e z_e². For the gravity predictor use H_e = (min f)² (gR/U²) Δτ (y_i−y_j), apply −G H and use −K H in the volume flux. Here G H denotes the same area lift applied to the face differences H. Tapering in partial volumes regularizes the inverse fill factor. This is a discrete gravity approximation. The far face has zero mobility and no gravity impulse.

Let V* follow the gravity and optional air kick, b=J/M for free recoil and b=0 when speed is prescribed. Compute the upwind fraction F_e from the pre-gravity water velocity u and V*. The final oriented transfer rate is

    Q_e = F_e S_e · (ū_e − (V*−b)e_y) + K_e (z_e−H_e).

Enforce nonnegative P complementary to D_i−m_i+Δτ div_i Q, with div the oriented sum. The attached variant uses equality on sealed full cells. Solve the active rows with a modified incomplete LDL preconditioner and a conjugate direction recurrence. The wet recoil term is a nonsymmetric rank-one perturbation. Accept only the recomputed projected equation residual at most 2e−11 in local fill. Use up to 1500 iterations per pass. The original 60 passes were insufficient at γ=.025. The extended solve allows at least two passes per radial layer. The advective outflow limit is .46 of capacity, and the final outgoing total may consume at most .98 of available mass. A retry takes .9 times the limiting step. A switch of flux direction after recoil can select an empty donor. Where this occurred, zero the affected empty-donor carrier and solve again, retaining the pressure pair.

Advance by u⁺=u*+m⁻¹GP and V⁺=V*−b. Use V⁺ for the depth step. The projection loss is J(V*−b/2) minus the liquid kinetic change across pressure. The body kick follows M(V⁺−V*)=−J. As an independent expansion, let g_i=D_i−m_i, w be the water gravity velocity increment, and C the dot product of P with g/Δτ+div Q. With V⁺ in the relative velocity,

    loss = P·g/Δτ + ∑ K z² − ½||GP||²_{m⁻¹} + J b/2
           − ∑ z(1−F) S·(ū−V⁺ e_y) − ∑ K z H − ∑ z S·w̄ − C.

The first term measures room for filling. The first term on the second line measures the effect of wet upwinding. Its sign is not guaranteed. The base records check the direct work and independent transpose expansion. The instrumented replays also evaluate this longer expansion. Positive loss is a measured condition for each accepted step.

After the impulse, exchange donor mass and momentum at rate Q. Check the change of kinetic energy independently by summing half the incoming mass times the squared difference of each source velocity and the new mixed velocity, including retained mass. Include the axis correction, prescribed port exchange and any explicitly discarded spray. Clamp saturated values within the algebraic tolerance and record the mass error. To avoid reciprocals of subnormal mass, discard only unpressurized fills below machine epsilon divided by 100 in the base calculation. These are booked as outflows. Raw budgets use ρR³, ρR³U and ρR³U². The pressure projection and donor remap have distinct numerical losses. Neither is a measured dissipation in the tank.

## Contact alternatives and measured timing

A full support is at stored capacity before the solve. Flood unsaturated neighbours across shared faces, starting at unsaturated upper supports and dry reservoir supports. Gas reaches the first full neighbour, but traversal stops there. The primary calculation permits a void to open everywhere. The attached alternative enforces equality and signed pressure at full supports outside this accessible set. Both permit release at the exposed front. The label attached has this narrow meaning. It does not impose wetting or prevent a moving contact line.

Count a binding floor only at a positive-mass support with P=0 and post-flux unfilled capacity greater than 2e−11 D. Full cells then open a void. Partial cells can simply retain old empty space. The contact table gives time-averaged meridian areas for full bulk and all partial supports and revolved area for the wall, plus angle extrema over the union of active times. The wall profile uses surface-area-weighted averages in 5° rings. Pressure units are ρU². Wet angle means the largest wall coordinate with at least half fill. The outermost full and positive-pressure coordinates are also tabulated. A dilute spray tail is not a continuous wet sheet.

In the additional stress test, the known gas pressure field enters the predictor with the opposite sign to the hydrostatic head difference. The pressure anomaly still uses the stated projection, the known wet contribution is added to J in the output, and the gas impulse on exposed wall is separate. The predictor work column includes this applied water load. Neither gas test simulates compressible air. The 45° and equator controls are strong drains at a specified angle. The jet cut discards only pressure-free, dilute, upward-moving wall spray beyond 45°.

[Duez et al.](https://arxiv.org/pdf/cond-mat/0701093) give a wetting-regime entrainment scale near .1 times surface tension over viscosity. With .072 N/m and .001 Pa s this gives about 7.2 m/s, an estimate for their regime. [Del Buono et al.](https://arxiv.org/pdf/2103.15132) discuss negative pressure without immediate detachment. Neither establishes the state of this nose. [Antolik et al.](https://doi.org/10.1017/jfm.2023.820) subtract free-fall acceleration and set the time origin from departure from free fall. The 22.23 mm radius is the complete hemisphere. Reintegrate with a one-sample timing change at 20 kHz and separately with ±2.5% incident speed, including the time coordinate. In z1-clock.csv a positive shift samples later data. Blank entries lack coverage. The primary comparison never shifts the signal.

## Test of a wetted surface

The sealed-pressure law still lets water separate wherever connected gas reaches it. The separate wetted model places every positive mass in a wall control volume next to the solid. Thus incomplete fill denotes water against the wall with a free outer surface. Suppress the outgoing advective part of radial flux between an unsaturated wall support and an unsaturated neighbour. Tangential transport can still reduce that mass. Its outflow budget leaves positive water wherever there was water before, up to the booked roundoff deletion and discharge at the end of the cylinder. This requires neither a minimum physical thickness nor a prescribed wetted angle. It represents the geometry within one cell by assumption.

Use pressure equality for saturated supports surrounded by saturated neighbours. Let the last full surface row thin when its volume multiplier reaches zero. Unsaturated volumes have atmospheric pressure until filled. In the first attempt at signed volume constraints throughout the full region, 20 of the 36 wetbase cases had negative step losses outside tolerance. For example the adverse fraction term reached 1.27e−5 against 8.01e−6 mobility in a free 6 sphere step. The final surface rule makes no use of those forces. The first three wetcheck trials also lacked a consistent upper boundary for the straight cylinder. The working domain has an atmospheric outlet 1.571 R above the equator. Discharged mass, momentum and energy are accounted for. The tall control doubles this length. The upper pole of the sphere is closed.

Independently of the volume pressure, impose a normal constraint after transport. Use outward unit normals n=(sin θ,cos θ), continued as (1,0) on the straight side. With post-remap momenta m u and body speed W, solve simultaneously on **all** wet wall supports

    Jw = Σ m n_y (W n_y − u·n) / (1 + M⁻¹ Σ m n_y²),
    λ = m [(W − M⁻¹Jw) n_y − u·n].

Use zero inverse mass for a prescribed body. Apply λ n to each liquid momentum and −Jw to the body. The latter is exactly the negative sum of the vertical water impulses. Check power against Σ λ n·(u−W e_y). Check kinetic gain against body work Jw(W−M⁻¹Jw/2) less (Σ λ²/m + M⁻¹Jw²)/2. Add this projection loss and wall work to their respective totals. The volume flux used the preceding velocity, so there is a splitting error. Time refinement tests this error. Even liquid with zero volume pressure transmits signed wall force. For a sheet advancing by Δθ≈vΔτ, rotating the tangent by Δθ requires a normal impulse per area approaching −ρ a v²Δt/R for thickness a. This follows by projecting the old tangent on the new normal. Straight sides do not turn the sheet.

Use λ per wall area in wall.csv, divided by step duration like P. There is a small quadrature difference between integrating that profile with the exact projected area and using the nodal n_y in Jw. The actual force uses the latter. The column traceError measures the difference. Contact clip counts always use the volume multiplier alone. In the wetted case an active volume floor need not mean detachment. Angles on the cylindrical side are meridional distances in R after π/2 expressed in degrees. The half-fill angle and the last positive pressure can include isolated patches. The columns covered10, covered50 and covered90 give the contiguous arc from the pole on which mean fill exceeds each fraction. The continuous angle includes traces at any positive mass before the numerical exit cut. The angles of vanishing fill, vanishing pressure and geometric contact cannot be identified with one another.

### Checks before wetted entry

First compute the full translating-sphere potential in the same Rodin space, with the analytical external dipole trace, and evaluate steady Bernoulli pressure directly. In the body frame the potential is −s cos θ−P, so the wall speed is sin θ−∂θP. Use a centred angular difference, zero tangent at both poles, and a quadratic one-sided radial derivative for the normal check. The signed pressure coefficient is 1−speed² in half dynamic units. The exact solution gives 1−(9/4)sin²θ. Project the whole signed trace for drag.

|n|Max Cp error|Minimum Cp|Absolute drag|Max normal speed error|
|---:|---:|---:|---:|---:|
|20|.007857|−1.242143|7.52e−16|.024181|
|40|.002026|−1.247974|6.96e−15|.006733|
|80|.000514|−1.249486|1.91e−15|.001778|
|160|.000130|−1.249870|3.43e−14|.000457|
|320|.0000325|−1.249968|2.48e−14|.000116|

Pressure orders are 1.96, 1.98, 1.99 and 1.99. Forebody suction contributes −.34720 to drag at 320. This verifies the direct potential calculation. It does not show that the transient donor scheme preserves that steady state. The repeated added masses give the same errors as in [the early report](z1-early.md). In wetrest a dry outflow of 1.26e−15 occurred at 80. A newly unilateral row could accept a negative warm start within the volume tolerance. Projecting such guesses back to the admissible sign before the convergence check resolved the failure. Mean hydrostatic force errors at 40…320 are −1.835e−6, −4.594e−7, −1.147e−7 and −2.866e−8, order two. Maximum scaled speed decreases from 5.62e−10 to 8.11e−11, with zero stationary wall work.

## Transport and work comparison

Use a second momentum reconstruction on the released case. The centred trial has extreme velocities above 200 U despite satisfying the global energy budget. Exclude both centred trials. For the limited trial add half the smaller absolute one-sided velocity difference to the donor value in the direction of flow, componentwise with its sign, when both differences have the same sign. Otherwise use zero slope. Use no correction at dry neighbours or a missing upstream point. Limit the mass multiplying the correction to the minimum of the transferred mass and each endpoint mass before and after transfer. Apply opposite momentum corrections βd to the pair. For the vector of all corrections, cap β at one and solve the quadratic in the [protocol](z1-plan.md) if needed. This retains at least half the measured donor variance as loss each step. The reduction verifies the net kinetic change independently.

For the comparison with work inferred from measured acceleration, integrate the piecewise-linear record and its first time moment exactly. If A is upward acceleration scaled by U²/R from the gravity-subtracted record, estimate V(1)=1+G−∫A and d(1)=1+G/2−∫(1−τ)A. The resulting estimate of hydrodynamic work is M[(1−V²)/2+Gd]. It assumes unit initial speed at the reported clock origin and that the measured acceleration represents the body. Compare with the computed wall work in ρR³U² in z1-work.csv. A similar size of work excess and numerical loss does not establish a causal link.
