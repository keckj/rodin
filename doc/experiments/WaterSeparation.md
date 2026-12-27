# Q5 · What keeps water on a departing ball?

## Rule fixed before implementation

Start with the fitted water and faceted material in 145408162. Let n point from the material into the water, u be the projected water velocity and v the material displacement divided by Δt. Evaluate both at the same two traces as the normal impulse. Positive r := n·(u−v) means opening. A scalar impulse j contributes j n to the water and −j n to the ball, distributed with the two sets of barycentric weights.

At the **beginning** of each interval, intersect opposing facets in the Q4a mortar projection. Use the closest touching witness per water triangle, requiring a separation within the existing geometric tolerance .001 h. Count that triangle once with its current area A. This is a support area, generally larger than a contact polygon. Merge coincident trace rows, summing their areas. New impacts in the interval use the original compressive swept cuts. Rebuild the wet set after every mesh move. No spring, history of separation, pull at a resolved distance, restriction on fore/aft direction or velocity of ventilation enters.

Keep the original compressive cuts. Add the opening constraint on each wet witness, **only for tension**, with −L ≤ j ≤ 0 and L := 99000 Pa A Δt. The projected solve requires r = 0 inside this interval, r ≥ 0 at −L and r ≤ 0 at 0. Thus a still-opening saturated row cavitates. This projection uses the initial normal and ignores any sub-tolerance initial gap. The swept cuts still check geometric closure. Loads at distinct points of one triangle can have opposite signs. The reported tension is the pull required on the initial witness. A releasing row loses this additional constraint completely. Re-solve from the same unadvanced state, including pressure, material and swept contact. Never advance on a failed solve.

In the surface dual graph join triangles across complete edges. Flood from the exterior through dry triangles and through touching triangles carrying tension or already released. The boundary at y = 0 reflects, with no source there. A dry hole inside a ring is not independently supplied with air. A zero-load touching face is marginal. Let air cross it if it carries no compression. Release all reachable pulling rows simultaneously and permanently for this interval. If one occurrence of an identical constraint vents, vent that row. Repeat to a fixed point, at most the initial row count in nonempty rounds. No single-layer advance per time step. The bound disables the flood, retaining the same cap and geometric wet test. Off retains the unmodified unilateral problem.

## Discrete work and limitations

Summing the two trace powers over the interval gives j r joules. This vanishes for a held or released wet row and is nonpositive on a cavitating row. A finite velocity residual ε permits at most |j| ε of positive work. The analogous equality for an active swept compressive plane with offset b is −j b/Δt plus residual work. These offsets need not be positive on sliding facets. Hence there is no sign theorem for all the cuts together. For water use ΔK = u·M(u−û) − ‖u−û‖²_M/2, for material the interval-mean velocity. Check pressure work, the backward projection loss and transfer separately. Gravity, the predictor and the midpoint material integration have separate budgets. Prescribed withdrawal includes work of the drive. The two impulses cancel before symmetry and wall reactions since each trace partitions unity.

Air access on the water triangulation approximates the 3D gap. A shared vertex alone is no air passage. Moving normals, untracked sliding, multiple features per face, crest smoothing, wet area quadrature, the pressure floor without a vapour phase and under-resolved films all limit interpretation. The negative-only rows can oppose swept compression on other planes. Report that overlap. There is no gas inertia, capillary contact angle, bubble evolution or finite travel time. A nontrivial speed or direction change must survive refinement. The never-vented case bounds permitted pull per row, with no ordering theorem for coupled exits.

## Independent information on air entry

[Korobkin et al., §4, equations 41–42](https://ueaeprints.uea.ac.uk/id/eprint/56226/1/Korobkin_et_al_2015_.pdf) obtain a contact point moving at the local liquid velocity to leading order for an idealised lifting plate. Their early constant-acceleration retreat scales as time to the 4/3 power. Zero gauge pressure at the line can coexist with negative pressure immediately inside. It does not imply instantaneous exposure of the entire negative-pressure component. [Vega-Martínez et al., §3 and Fig. 5](https://arxiv.org/pdf/1811.06314#page=9) resolve no line motion during the first 4 ms of their disc experiment and discuss elastic edge motion. Neither that delay nor a constant propagation speed can be transferred to this oblique covered ball on these data. A better experiment would advect the line with the computed local interfacial flow relative to the moving skin and check edge resolution against plate recoil. No such law or delay is fitted here.

## Protocol

Use the original N = 4 polyhedron, zero spin, 2 mm initial gap, .20 R water, 100 µs maximum, 12.5 µs material cap, 6 Pa s, 64G, seed zero, explicit donor, normal crest rounding and the Q4a height switch off. Compare 30 ms histories, nominal ballistic tangency, first dry after final load and mass-centre slopes at 0.5 ms spacing over 16–28 ms. Compare with the measured trajectory. Treat an incomplete or still-loaded trajectory separately. Check .3 m/s or 1° against off. For a promoted effect compare .15 R / 50 µs with the N = 8 equal-volume mesh, then the original N = 4 any-exit test at 125 ms and the two requested angles. No change of input chosen by exit error.

## Reproduction and limits

Build PETSc_Entry and PETSc_Withdrawal. For a half mesh of nominal radius one use

```
PETSc_Entry ball4h.mesh skip .2 100 30000 21.32 0 2 6 12.5 -1 1 0 0 31.9 sealed
PETSc_Withdrawal plate sealed
PETSc_Withdrawal sphere bound
PETSc_Withdrawal ring sealed
```

Omit the final Entry argument or use `off` for unilateral contact. Use `probe` to discard the signed solution before advancing. The file suction.csv contains one row per trial. Use its last row per time step for the accepted pull in sealed and bound runs. The first row measures all potential pulls. Areas and impulses are SI on the half domain. History contains the half mass and cumulative ball impulse. Subtract successive samples before taking a load angle.

At .20 R with the V2 launch and no spin, the centre fit gives 11.905 m/s at 29.61° off, 11.904 at 29.59° sealed and 11.806 at 28.08° bound. The measured matched fit is 10.749 at 36.89°. The bound both lowers lift and weakens braking. It admits large opposing loads on the same supports.

### Optional travel time

The diagnostic argument `air=MPS` specifies an air advance speed in m/s (calibrated on the film shot). Zero selects the bound. The instantaneous limit is sealed. Use only one physical advance allowance per time step, independent of the number of solves. The length from a triangle centre to its edge midpoint counts only on separating or already released supports. Dry paths have zero cost. Find the shortest paths from the exterior on the current water surface. A previously accessible support can carry its remaining distance into the next interval while still separating and connected. Vent every tensile row reached in that interval, recompute the load, and commit the remaining distances only after the release iteration terminates. Wet supports that cease to separate lose this history. A coincident row vents at its first reached support.

This travel rule is relative to a moving discrete surface. Edge distances, water support identity, changing contact, projected normal and sampling time can all influence its predictions. Correct units alone do not ensure grid independence. Use this instrument to test whether a delay can improve both components of the exit velocity.
