# What PhaseEntry advances

This derivation uses [Line.cpp](../L1/Line.cpp), [PhaseEntry.cpp](../L1/PhaseEntry.cpp) and [Group.py](../L1/Group.py). All dynamic equations below use radius R, incident speed U and water density ρ as units. Let μ = M/(ρR³) be the dimensionless sphere mass, Δ the step in R/U, and G = −(gR/U²)e_z. Reflection doubles the computed half-domain x and z integrals and cancels transverse momentum. Write Π for restriction to x,z. The upward axis is z, and B,L are minus the x and plus the z body impulses respectively.

## Why the frame term is present

With a translating origin X and V = dX/dt, let u denote laboratory velocity sampled at X+x, c water fraction, and w = u−V. Neglect fluid weight and viscous stress as in dynamic slip 35. The intended conservation laws are

    ∂t c + div(c w) = 0
    ∂t(c u) + div(c u ⊗ w) = −∇p.

Here p is gauge pressure in ρU². Writing c u = c w + c V and subtracting V times continuity gives the relative momentum equation with extra term −c dV/dt. At discrete level,

    (m w)⁺ − (m w)ⁿ = (m u)⁺ − (m u)ⁿ − (m⁺−mⁿ)Vⁿ − m⁺(V⁺−Vⁿ).

Thus advancing laboratory momentum with relative flux and updating the body already incorporates the acceleration. Adding a separately forced acceleration to laboratory momentum would count it twice. The code lags parts of the flux, as shown below. Only the free sphere gets gravity during an impact. The still mode supplies a reference head and its opposing gradient explicitly, a weak test of hydrostatics.

## Geometry and continuity

On each coordinate line Rodin assembles P1 mass and gradient forms. The row sum wᵢ of the former is the dual length and the negative adjacent off-diagonal of the latter is 1/Δq. For f = 1/(1+(ξ²+η²)/4), the chart r(fξ,fη,1−2f) has scale factors rf,rf,1. Hence the capacity Dᵢ = (rf)² wξ wη wr and mass mᵢ = cᵢ Dᵢ. The positive edge conductance K is transverse weights divided by coordinate spacing, multiplied on radial edges by (rf)² at mid-radius. This is a tensor finite element operator with lumped transverse quadrature. Transport uses planar faces on its nodal dual. The starting fraction is a clipped linear ramp over the dual's vertical range. It need not equal the exact volume cut.

For an edge directed i to j, let S be its oriented area vector. With V* = Vⁿ + ΔG, the predictor multiplies

    [(cᵢuᵢ+cⱼuⱼ)/(cᵢ+cⱼ) − V*] · S

by the upwind fraction (zero rate when both dry). Scheme 35 then subtracts V*x times a correction to c Sx. For a partially immersed reference dual it interpolates the x projection between 0, the clipped circulation −∮min(z+Z,0)dy, and Sx at fills 0, reference fill, 1, using the donor of the translation term. This treats uniform horizontal translation specially. The vertical carrier still uses the donor fraction. Open ports take incoming flat fill and zero laboratory momentum, outgoing local water. No mass crosses the sphere or mirror.

Let q⁰ be the resulting flux after limiting each donor's tentative outgoing volume to .9 mᵢ. The coefficient θ of the subsequent recoil correction uses the scaled upwind fraction capped at both ends by clamp(2(.9mᵢ−Δ outᵢ)/Dᵢ,0,1), with outᵢ the original tentative outgoing rate. Thus θ is a frozen limited weight, not the derivative of the clipped carrier. At the port only the inner cap applies. For pressure impulse P (in ρRU), body velocity loss b and wall vectors Wᵢ pointing from solid into liquid, the corrected interior flux is

    b = (2/μ) Π Σwall Pᵢ Wᵢ
    qᵢⱼ = q⁰ᵢⱼ + θᵢⱼ Sᵢⱼ · b + Kᵢⱼ(Pᵢ−Pⱼ)
    mᵢ⁺ = mᵢⁿ − Δ Σoutward qᵢⱼ.

The port uses exterior P = 0 and K = |S|²/Dᵢ. Opposite signed internal fluxes cancel. Fractions outside [−10⁻⁷,1+10⁻⁷] stop the run, small negative roundoff is clipped. Closure after clipping is a measured check.

## Pressure coupling and added mass

Let A be the edge Laplacian including port diagonals, Hᵢ the signed sum of θ S at i and T P = Π Σ PᵢWᵢ. Define dᵢ = (mᵢⁿ−Dᵢ)/Δ − Σ q⁰. Requiring mᵢ⁺ ≤ Dᵢ gives

    0 ≤ P−ℓ ⟂ A P + H b − d ≥ 0,      Vᵖ = V*−b.

Here ℓ is zero except on previously full supports (within 10⁻⁷) that may sustain suction. There the lower bound is −Δ times the allowed pressure deficit in ρU², raised by neighbour supply limits. Each adjacent node j contributes a lower bound −sⱼ Dⱼ/(2Δ Aⱼⱼ) using its remaining-fill cap sⱼ above. Port rows have zero floor. This is an upper fill constraint with a pressure floor. It does not impose a resolved free boundary or a two-phase cavitation law. Projected SOR changes b after each pressure change, relaxation 1.65, at most 3000 sweeps. The stop tests max Δ|δPᵢ| Aᵢᵢ/Dᵢ < 10⁻¹² on the applied relaxed, clipped changes over candidate rows. That test differs from an independently recomputed global residual.

For a fixed free set F with nonsingular A_FF and fixed complementary pressures P_C = ℓ_C, eliminate P_F. The body solve becomes

    (μI + 2 T_F A_FF⁻¹ H_F)b
      = 2 T_F A_FF⁻¹(d_F − A_FC ℓ_C) + 2 T_C ℓ_C.

This is the discrete pressure added mass. A prescribed body sets the inverse mass to zero. H comes from covered transport faces and T from wall geometry, so symmetry and positivity of this response require additional hypotheses. The familiar constant added mass of a fully submerged sphere would be unjustified here. The active set changes within the trajectory.

## Laboratory momentum and the wall

On each interior edge the code splits (Pᵢ−Pⱼ)S between the two nodes in ratios cᵢ and cⱼ, provided their sum is positive. Both shares have the same sign. At a port the impulse is PᵢS. Regrouping by node and using dual area closure recovers the fluid wall impulse Σ Pᵢ Wᵢ in x,z when all contributing shares are applied. A skipped dry impulse or clipped mass can spoil that argument, hence the endpoint audit. The body receives the opposite. Optional ITTC shear exchanges equal and opposite impulses before transport. It is absent from the frozen law.

Let u* be the post-pressure water velocity, uᴰ the donor transport result and a = (u*+uᴰ)/2. Internal momentum transfer from i to j is

    Δ q [u*donor + γ((aᵢ+aⱼ)/2 − u*donor)],

where γ is the minimum of the two old and two new fractions when all are positive, zero otherwise. The correction acts antisymmetrically. Inflow has zero laboratory velocity. Outflow carries u*. The mirror suppresses transverse velocity.

After transport, full wall supports seed the film. A support above 10⁻⁷ fill may remain attached or become attached via any incoming angular transfer from a previously attached neighbour. The condition is on individual directed fluxes. No connectivity test for ventilation is made. For 35 the film is cleared where Wz > 0. Pressure can still act there. For a surviving wall support let n = W/|W| with the transverse component dropped on the symmetry row. Write uᵗ for transported velocity. Its water impulse is λ n, where

    λ = m⁺ (V⁺−uᵗ)·n / (n·n)
    V⁺ = Vᵖ − (2/μ) Π Σ λ n

for slip. This sets (u⁺−V⁺)·n = 0. Define Q = nnᵀ/(n·n). On a fixed attached set the additional body inertia is 2 Σ m⁺ ΠQΠᵀ and the right side is μ Vᵖ + 2 Σ m⁺ ΠQ uᵗ. This layer mass is mesh dependent. The fixed point starts at the post-pressure velocity, checks a 10⁻¹³ speed change and allows 30 iterations. A support needing λ < −|W|(P + Δ p_deficit) releases and stays out for this solve, even if a subsequent iterate would have allowed attachment. Saturation is solved before this correction. The updated film velocity does not reproject that step's fluxes. No wall pointwise velocity equality is implied on a released dual.

The effective absolute pressure diagnostic in Pa is

    101325 + ρ U² (P + λ/|W|)/Δ.

Use λ = 0 when released and recover it from the projection along the actual symmetry normal. For 33 the scalar includes the adjacent layer. ITTC shear is excluded. This quantity is a step-averaged normal traction over the whole dual. A partly wet patch may have a different local pressure. Summing negative pieces of P and λ separately may count suction where the net is compressive. V1 tests their sum before counting tensile brake. Direct brake from projection is 2 Σ λ n_x in impulse units, positive when the body loses forward momentum.

## Energy identity

Use energy unit ρR³U². For body impulse J excluding gravity, define W = −Σ J·(Vⁿ+V⁺)/2 and Wg = μ Σ ΔG·(Vⁿ+V⁺)/2. The kinetic energy identity gives Kbody,0−Kbody,end = W−Wg. Because Z advances with the new velocity, Wg differs from potential drop by an endpoint term for a uniform step. In dimensional units the check uses −MgR[Z_end−1 + Δ(Vz,start−Vz,end)/2] with nondimensional speeds. Use the complete step, including the small overshoot. Shot impulses and speeds instead prorate the last step.

For water, sum each applied impulse dotted into the mean of its before and after velocities to obtain Wf. The donor mixing ledger uses half the retained and incoming masses times their squared velocity differences from the receiving velocity, less the momentum correction dotted into the receiving-minus-sending final velocity. Denote this signed sum by Dmix. With initially still water and net advected port energy Eout,

    W = Kwater,end + Eout + Dmix + (W−Wf).

The last term is the signed projection residual, including wall treatment. Its sign need not be positive. The water and body operators are not a single orthogonal projection. The separate film solve has kinetic loss equal, for slip and exact constraint satisfaction, to half the sum of water mass times squared projection changes plus half μ times squared recoil change. This follows by dotting paired constraint impulses into final relative velocity, which gives zero. The diagnostic film_loss_J uses the paired midpoint work for that solve. film_increment_J is the change in the cumulative projection ledger when that correction is included with the whole-step body average. These are overlapping diagnostics, never extra energy sinks.

In the inviscid slip model, projection plus mixing measures the net energy removed by the discrete operations. No resolved viscous heat, air energy, wave potential or surface energy account exists. Some losses may stand in for unresolved processes. The fraction of real dissipation or the error in the horizontal force cannot be obtained by identifying all discrete losses with a correction to the shot.
