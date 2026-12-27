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

### Delayed release screen

Revision 80a0c2ae1 stores the optional travel experiment separately. Its air advance speed in m/s (calibrated on the film shot) was screened at 1, 8 and 32. On V2 the errors in the 16–28 ms centre velocity were 1.9786, 1.8414 and 1.9061 m/s against 1.8434 off in the same build. The closest case lowered the elevation to 29.36°, moving it further from 36.89°. The gain of .0020 m/s was smaller than the difference between builds for the bound. The extra state also perturbed last digits on the off path. Keep the parameter-free implementation and its original trajectory when off.

## Which loads change the exit?

From the example source directory, run the two diagnostics with Python and NumPy. Give Opening the water pitch in radii for each mesh. It assumes the nominal film radius, clearance, uniform steps and archived gap and mesh records. It measures the sign of a local hold correction. A signed probe requires solving the coupled problem.

```
python3 Opening.py --pitch .20 path/to/off
python3 Impulses.py path/to/off path/to/sealed path/to/bound > loads.csv
```

Impulses checks the force against the ball history before binning. The final row for each case covers the full recorded duration. Columns B and Z are braking and lift in velocity units. A tensile cut brakes only if its normal has negative x component. On V2 the bound gives +.023 m/s from those tensile cuts and −10.906 from other tensile cuts. Compression contributes +18.567. Large cancelling loads make the pull alone misleading. Retaining opening constraints only for negative x normals in a separate build increased braking by .042 relative to off.

In compression alone the .20 R shot already accumulates only .223 m/s of braking in the first millisecond, with the impulse tilted 6.56° back from vertical. The .15 R shot with the same solid and step gives 7.23°. A particle reference at R/8, for the same launch, gives 14.66°. Different opening treatments cannot by themselves identify the reason for this early difference.

At .20 R the film needs a change of (−1.753, +.570) m/s on the matched 16–28 ms window. Scaling the elastic stress and energy by 1.4 gives (−.486, −.382). Raising solid viscosity from 6 to 12 Pa s gives (−.645, −.468). Changing density from 937 to 1000 kg/m³ gives (−.382, −.227). No single change tested recovers both components.

## Refinement and departure

At .15 R, 50 µs and N8 with the true sphere mass of 70.588 g, V2 gives 12.348 m/s at 28.39° off, 12.351 at 28.38° sealed and 12.321 at 27.76° with the bound. The sealed result still misses the measured 10.749 at 36.89°. On the 22 m/s launch, enclosed area integrated over time is 1.09% of all tensile support in the N8 signed probe. The corresponding contribution is forward by .071 m/s. The N4 figures at .20 R, 100 µs are .53% and .065 m/s forward.

On N4 at .20 R, any upward exit within 125 ms gives 6.390 ± .095 m/s at 21.68° and 8.249 ± .058 at 30.06°, identical brackets off and sealed. The bound gives 6.581 and 8.480 with the same half-spacings. Require two consecutive one-ms frames on ascent with water separation greater than .00524 mm, the entire ball above the undisturbed level and no intervening load. The measured markers are 7.63 and 9.23, each with a reading allowance of .60 m/s. The step sizes quantify the launch brackets alone.

All primary shot projections had negative net energy increments, including the refined shots. A separate diagnostic permitting pull only with negative x normals had one positive net projection of 4.14 µJ in the half domain before transfer. At that step there was no tensile cut. Transfer made the combined increment negative. The contact work sign of one constraint does not bound the combined calculation.
