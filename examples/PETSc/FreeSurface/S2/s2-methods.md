# Restoring the kinetic energy inequality

The [stage measurements](s2-early.md) separate water transport and velocity constraints. The original L1 pressure serves two purposes. It enforces capacity using a clipped transport flux and also changes momentum through a different gradient. For S2 solve two problems separately. Keep the Rodin line forms, moving dual mesh and original clipping in the volume remap.

## Velocity impulse

Use M for old lumped water mass, G P for the velocity load split across the endpoints of each oriented face in ratios αᵢ = cᵢ/(cᵢ+cⱼ), and T P for the wall load into the water. Discard mirror-normal components. At ports apply the entire one-sided load. The sum of G P equals T P in x and z by area closure. Dry nodes have zero pressure and receive zero impulse. Let gᵢ=max(Dᵢ−mᵢ,0)/Δ for old capacity D. Write b=C T P for recoil with C twice inverse scaled body mass in the half problem, projected to x,z. For prescribed motion C=0. Solve

    0 ≤ P ⟂ A P + Tᵀ b − d ≥ 0,
    d = Tᵀ V* + wall trace of prescribed deformation − Gᵀ u − g,
    u' = u + M⁻¹ G P,     V' = V* − b.

The trace for row i is Wᵢ·wᵢ. The wall used in the transpose is exactly the one used for force and work. A partially empty dual has slack g. No bulk tension acts in this correction. The optional tensile treatment acts on the film. On the active set P·A P is evaluated as a sum of conductances times squared jumps. SOR has the L1 1e−12 fill tolerance.

For a face e let Sₑ be its vector area, kₑ the Rodin tensor conductance, zₑ the pressure jump. At a node i use reflected components as in G. Apply 2|ab|≤a²+b² to each pair of incident faces after scaling jump terms by √kₑ. This gives

    |Σₑ αᵢₑ Sₑ zₑ|² / mᵢ ≤
      Σₑ zₑ² (αᵢₑ² / mᵢ) Σ_f |Sₑ·S_f| √(kₑ/k_f).

Use the larger of kₑ and the sum of these diagonal bounds on internal faces. Ports use the bound directly. Then A ≥ Gᵀ M⁻¹ G. This is a stabilized projection. Its kinetic loss using the mean centre velocity across the kick and prescribed shape rate is

    Dp = P·A P − |GP|²_{M⁻¹}/2 + TP·b/2 + P·g + P·(d−A P−Tᵀb).

Only the last term can be negative, up to convergence error. Compute work and loss directly from impulses and pre/post velocities as an independent check. Gravity acts before pressure. For the original whole-step average used by the translation ledger, subtract the half gravity increment dotted with the total fluid impulse from the sum of the two kick works. Geometry and frame factors in clipped advection no longer enter pressure work.

## Transport and film

E2 uses post-pressure laboratory velocity and fixed post-pressure translation in a separate capacity solve. The L1 cut flux, mesh sweep and donor reserve enter here. Its nonnegative scalar multiplier redistributes volume through the graph. Those transfers carry donor momentum. They do not accelerate the water a second time. This split introduces a kinematic approximation near mixed supports. Pressure is no longer the multiplier of the bounded remap. Mass, momentum, upper filling and transport work are checked from the actual transfers.

For slip film, L1 solves the normal velocity constraint on the transported masses with simultaneous centre recoil. The final relative normal velocity vanishes. Thus Df is half the sum of squared water velocity jumps weighted by the new masses plus the corresponding recoil norm. The scalar projection and release checks use the same paired normal as L1. The pressure-only controls omit this stage. In film isolation the mass remap remains active but its impulse is zero. Each reported gross loss is the sum of absolute step losses. The two projection stages are taken separately before summation.

## Coupling and numerical scope

E3 excludes velocity pressure on fractions at or below 1e−12, the fill resolution of SOR. G uses the same convention. Mass transfer still uses every positive mass. With E2 a port mass 5.48622e−312 at zero pressure gave an infinite mobility in the graph sum. Q5 reproduces the overflow when evaluating the old quotient. The new zero-pressure term is evaluated directly as zero.

In the nonlinear controls the pressure work from velocity iteration needs a correction. With the load on the solid projected off translation, subtract its product with the difference of accepted displacement rate and trial deformation velocity. acceptedCorrection contains twice this signed half-domain correction. The graph identity uses the trial wall, while the reported pressure loss uses the accepted motion. The separate film solve uses the full constrained tangent inverse mass. The work uses the wall's mean material speed across that impulse. The material contribution to the predicted film loss is half the mass norm squared of the material velocity jump, doubled by reflection. The material multiplier work is still carried separately as in S1.

Use S2_LAW=off or S2_LAW=vent with SoftEntry for the two controls. The original interface remains active when S2_LAW is absent. The prescribed spheroid run uses the exact change in affine displacement at the old ray labels. S2 keeps S1's orientation and capacity guards on the actual material. CreaseCheck is a separate geometric test of multiple intervals. The steel and vertical calculations do not use that extension.
