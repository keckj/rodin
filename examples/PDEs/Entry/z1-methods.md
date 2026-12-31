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
