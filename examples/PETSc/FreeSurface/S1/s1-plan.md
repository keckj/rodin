# S1 experiment plan

Frozen before numerical trials on skipping-ball-soft, starting at ad1dac76b. Can a deforming Rodin ball drive L1 water without specifying a wet patch, and what horizontal impulse survives? R1 found excess late lift in a different calculation. L1 is provisional. No inference of cause or calibration from the shots.

## Moving boundary and equations

Use R, launch speed U and water density 1000 kg/m³ as water units. In the translating centre frame let u be laboratory velocity, V centre speed, w shape mesh velocity, c water fraction, A oriented dual face area and P pressure impulse. With outward rates Q on non-wall faces use

    (c Ω)' − c Ω = −Δt Σ Q
    Q ≈ c (u−V−w)·A + Kij(Pi−Pj)
    Δ(c Ω u) = −Δt Σ Q u* + pressure and film impulses
    0 ≤ c' ≤ 1, P ≥ Pmin, (1−c')(P−Pmin)=0.

Keep [L1's tensor line elements, cut x transport, midpoint momentum, bounded tension, spreading film with equator release and slip](../L1/l1-methods.md), P13 scheme 35, with its pressure tolerances and open boundaries. No water gravity during entry, no gas compression or skin drag. Air remains at ambient pressure. Carry body gravity 9.81 m/s². Keep centre recoil implicit in projection and film. Use identical pressure and film impulses, with opposite signs, on the two bodies. No previous water contact rule.

Use radial rays fixed in angle. Intersect the moving skin relative to the centre, correcting the planar interpolation by its reference radius so the undeformed and rotated reference sphere is exact. Tangential motion can slide past the rays. Interpolate the radial displacement to zero at the outer shell to keep rays ordered even under large flattening. For each radial quadrilateral integrate the swept volume by differences of oriented volumes to the origin. Angular faces sweep zero relative to the centre. Preserve the original lumped volume at identity by accumulating the change in geometric volume. Use old geometry for area and pressure metrics, end capacity in saturation. A positive two-point approximation retains L1's tensor stencil on skew cells. Check orientation, radial ordering and capacity. The chart needs a single-valued radial boundary, with the centre inside. Reject an invalid map or uncovered trajectory and retain the prefix. There is no unconstrained continuation through a fold.

The existing Ball material uses F = ∂x/∂X, J = det F and

    Ψ/G = (F:F−3)/2 − log J + 64(J−1)²(1+1/J)/4
    M Δv + ∫ (P_elastic + P_viscous + p_s cof F) ∇N dt dX = I + M g Δt
    ∫macro (J−1) dX = 0.

Use E1's N4 P1 half ball, triangular trace and macroelement pressure, radius .0262 m, density 937 kg/m³, G = 12300 Pa, viscosity 6 Pa s, no spin initially. Keep Ball's discrete gradient, midpoint solve, tolerance 1e−10, 12.5 μs substep cap and aligned bisection down to 1/1024. Follow Entry.cpp for the constant impulse rate on substeps. Separate mean translation, advanced as in L1. Interpolate material motion to wall supports and transfer impulses by the transpose. Iterate relative shape velocity and fluid response from the same old state using relaxation or Anderson acceleration. Require maximum shape velocity mismatch ≤1e−6 U, fail on iteration exhaustion. A separate very stiff small-strain check may use the constrained linearization at identity with backward Euler, G = 1e14 Pa. Record deformation and compare to the unmodified solver.

## Order and decision rules

All allowances below are engineering choices. A failed implementation check requires investigation before launching shots. Preserve failures and describe any change before repeating checks.

1. Prescribe a volume-preserving spheroid down to .4 axial stretch with rotation and recovery. Check positive volumes and uniform-state geometric conservation including wall and port sweeps. Require maximum local volume defect divided by initial capacity and final relative volume drift below 1e−10.
2. Repeat L1 static discrete head test, .12 R, dr=2h, 100 steps, maximum speed <1e−9 U, volume residual <1e−10 R³. For the dry degree-two free mode excite .001 m/s without viscosity, fit the modal displacement over 40 ms, 25 μs. Compare with [the existing check](../../../../doc/experiments/QuadraticBall.md), 2.665622189 √(G/ρs)/(2πR) = 58.66785 Hz. Require 1% for Q2 N4, 10% for the coarser P1 N4.
3. For an independent added-mass check use the flooded linear limit. Prescribe normal speed increment a Y_l, Y₁ = cos θ or a horizontal direction cosine, Y₂ = (3 cos²θ−1)/2. The decaying exterior harmonic potential is −a R (R/r)^(l+1) Y_l/(l+1), by its radial derivative. Therefore pressure impulse at the wall divided by ρaRY_l is 1/(l+1), giving translating mass ρ 2π R³/3 and quadrupole mass ρ 4π R³/15 for unit pole speed. Impose analytical far data at truncation, test the wall response on the represented part by projection onto Y_l, within 10% for both. Also examine frequency reduction of a free mode with fluid inertia. State the space of the motion being checked.
4. Prescribe (30,0,−10) m/s on the 3.5 mm stiff ball for 10.5 μs at h=.025, dr=2h, 80 steps, 3 R. [L1](../L1/l1-verification.md) gives .113916 N brake and 1.233923 N lift. Require both within 2% and check [the early theory](https://pmc.ncbi.nlm.nih.gov/articles/PMC4985040/) bands .10584 ±30% and 1.470 ±20%. W2 launches at 58.41 m/s, 2.60° down, mass .001397 kg. Compare the interpolated first upward bottom crossing with L1 on a matched grid at 4 R. Require agreement within .1 m/s in both components, .05° and .05 ms. Use .04 R/.01 R/U if feasible, otherwise a matched .08 R/.02 pair and report transfer separately to L1's .03333/.005 result (52.7832, 2.28015 m/s, 2.47355°, 1.9773 ms, .42209 R). [Measured W2](https://html.rhhz.net/jmsa/html/20210410.htm) is 50.86 m/s and 2.68°. This tests reproduction of a calculation.
5. Write s1-early.md after the rigid tests. Audit water mass, x and z momentum, boundary exports, kinetic energy including projection and signed mixing, body impulse, work, stored energy and viscous loss. Include a short free soft vertical entry. Require residuals below 1e−7 in ρR³, ρR³U, ρR³U² for water, 1e−6 for the body, and filling within 1e−7. Report numerical work separately. A closed ledger can include large losses.
6. Only then run the crossed matrix. Keep E1 ball fixed, two water pitches .125 and .10 R with dr=2h, outer 4 R, 50 and 25 μs, 2 mm gap to 30 ms. These coarser meshes test feasibility and sensitivity. They do not inherit L1's fine-pitch force check. Report signed force direction atan2(brake,lift), bottom depth, centre motion and vertical compression 1−height/(2R) by step. Stop on invalid states or centre below −.25 R in the chart. Retain the last accepted step separately. A stopped history cannot establish a non-return.
   
|Case|Launch m/s and degrees down|Comparison from R1's r1-shots.md|
|---|---|---|
|V2|21.32, 31.91|Horizontal .475 [.439,.517], upward .573 [.533,.650]|
|A|16.35, 15.6|Horizontal .825 ±.040, upward .700 ±.040|
|B|13.2, 24.2|Contact 15 ±2 ms|

Follow E1's scoring. Divide outgoing horizontal and upward speeds by incoming horizontal and downward speeds. Use the specified 31.91° for V2 in place of E1's rounded 31.9°. Fit 25 evenly spaced centre positions 16–28 ms after ballistic tangency. For A use departure, for B the span from start of first loaded step through last loaded step before departure. Require 2 ms unloaded, rising and bottom above the still plane in the gap. A load means nonzero pressure or film impulse on the wall. Also report time to 99% of absolute impulse and missing endpoints. Compare the full spread, without choosing a favourable mesh. The optical and timing estimates are from [Belden et al.](https://www.nature.com/articles/ncomms10551) and [supplement p. 18](https://pmc-oa-opendata.s3.amazonaws.com/PMC4743002.1/ncomms10551-s1.pdf#page=18), as transcribed by E1/R1.

Run under on.sh on the assigned Kraken node with /tmp staging and physical cores grouped and memory bound by allowed domain. Archive under /hoyt/keckj/splash-soft/s1. Only release the dedicated allocation.

## Split after the first balance failure

The M1/T1 trial log shows the attached area switching between .004991 and .024848 R² per half. Changing that constraint changes the impulse passed back to the same interval's filling test. After 60 iterations the velocity mismatch is still .04931 U. Keep this failure. For the nonlinear solid separate pressure and film in the same order used for translation by L1. Converge pressure and mean deformation velocity first, transport, then solve the attached film velocity constraint and the volume-constrained instantaneous material response together at fixed position. For unit normals, water masses D, normal trace T and constrained inverse mass H, solve

    (D⁻¹ + T H Tᵀ) j = T v − u_n

including translation. Drop any support needing tension beyond L1's bound and solve again. Use a mass-scaled conjugate gradient residual ≤1e−10 with unit floor. Count the equal and opposite impulses, work at the arithmetic mean velocity, capacity and conservation as before. The stiff small-strain check retains its backward Euler treatment of the joint load. Keep the same gates and all soft inputs. No soft shot used.

## Work check before the matrix

T2 now reaches .4 R/U and passes the ledger allowance. Its material imbalance 3.02e−7 merits an independent check. Ball enforces zero volume change over the midpoint step. Its endpoint velocity need not be tangent to the new volume constraints. Measure the signed work of the constraint impulse −Bλ against the mean material velocity at film attachment, retaining the pressure work separately. Repeat at identical settings and test vertical 10 m/s through 1.2 R/U at all four proposed water settings. This diagnostic changes no forces. Keep the 1e−6 limit after accounting for the multiplier.

## Supplemental free mode check

The first estimate kept the dry mode fixed. Also integrate the nonlinear N4 P1 ball with a rank-one fluid inertia. Project the surface velocity on the quadrupole Y₂, using a lumped surface area rule normalized by the sampled Y₂ norm. If b is the resulting linear functional, solve the material midpoint step with impulse −bᵀ m₂ b Δv and m₂ = 2πρR³α₂/5 per half. Compare the computed .05 R flooded coefficient and the analytical 1/3 in otherwise identical runs. Include zero inertia. Start with the solenoidal affine velocity .001(−x/2,−y/2,z) m/s on the unit sphere. Fit over 40 ms with 25 μs steps. Require the dry P1 band, a decrease and a wet frequency difference within 2%. Check energy including added inertia within 1% of the initial excitation. This isolates an added-mass mode and permits other material modes. The full phase and film test remains the free vertical entry.

## Derivative regression

Before production compare the constrained stiff displacement block and macroelement volume derivative at identity against centred differences of the nonlinear Piola residual and integrated volume. Perturb the P1 coefficients by a fixed sine sequence with symmetry imposed. Require relative Euclidean errors below 1e−7 at perturbation 1e−6 and report the 1e−5 results.
