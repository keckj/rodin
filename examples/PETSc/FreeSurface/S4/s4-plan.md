# S4 plan before the first run

Known are the [source readings](s4-sources.md), S2 release tests, S3 exits and mixing, E1 tilts and Z2/Z4 vertical results. In particular S3 W2/W4 vent gave 53.447/42.692 vs 50.86/38.75 m/s and about 44/33% mixing. Z2 prescribed release at 6 m/s averaged .413 in the fifth ending at one radius, with contact about 58°. Smooth potential detachment is known to give high drag in Brennen. No established S4 forces are known. No fitting, free shots or selection by agreement.

## Two prescribed motions

Use S2 dual, both stages, scheme 35, slip, ρ = 1000, R = .0035 m, U = 57 m/s, no recoil. No gravity in the prescribed water update. Time τ = Ut/R. Use drag against motion and B lift upward divided by qπR². Off and vent are co-primary from S2. Bound (99 kPa) and on (unlimited) are controls.

* A starts vertically at tangency to still water. Drive down to τ = 10. Only τ > 2 has the whole sphere below the original plane. Use ambient pressure in the wake and at outside ports, σ = 0. Check that the wake is open within the chart, including the shoulder, and that liquid stays away from the back of the solid. Report leakage, truncated wake and film separately. Vary angular coverage as well as outer radius. A port cutting the loaded region or loss of the void invalidates a steady comparison. Report the longest valid interval in that event.
* B starts horizontally in quiescent water cut by the sphere at fixed bottom depth .4, .7 and 1 R below the plane. Run to 10. Exclude startup. Check the upstream chart edge. Give atan2(drag,lift) from vertical beside E1's 56.19°, 59.97°, 67.52° for W2–4 as context only. A fixed depth cannot stand in for integrated force along a changing path. No matched two-component measurement found.
* Both primaries use pitch h/R = .10, .075, .06 with first radial step 2h, Δτ = .0125, minimum outer radius 5 and chart limit 2.4. At .075 separately halve Δτ, raise minimum radius to 9, and extend chart limit to 6. Run controls at .075 baseline. Add further resolution or extension if sensitive. Check last three unit means and use their aggregate. Require range ≤.01 in each coefficient, extend to 16 or further if still drifting. Report within-window variation. Require separate last pitch, time and domain shifts ≤.015 per coefficient and ≤3° in angles. Check conservation residuals ≤1e−6 in solver units and absence of meaningful energy gains. Show unsuccessful attempts.
* Run the sharp Z2 prescribed sphere independently, gravity zero, release rule unchanged, same entry to 10, tank radius and depth 16 then 24. Use .04 and .032, step cap .002 then .001 with displacement multiplier halved. Start .005, release enabled from .2. Check residual ≤1e−7, Z2 cumulative volume .01, momentum .02 and energy .02 limits. Retain valid prefixes if exceeded. Check intervals and the effect of truncation. No imposed contact angle.

## Decision and loss

[Hsu and Perry](https://authors.library.caltech.edu/records/0z4a3-w7169) give about .265–.287 and 76–79° at small positive σ. Allow .23–.32 and 71–84° as an engineering screen for the open limit, including scatter, reading and a margin for unmatched σ. No exact zero-σ measurement is assumed. Require steady, resolved force outside this band in the same direction for both primaries for (a), inside for (b), otherwise (c). Report any contact discrepancy separately, using wall occupancy and pressure extent as proxies. Inspect angular force integrals from the nose, including tensile parts. No measured pressure distribution is assumed.

Use the same time interval and law across grids. Express mixing both as fraction of work and as lost energy per distance in force units. Split drag into that term, pressure and film loss, and retained plus exported kinetic energy. Report changes, including lift. This is accounting, with no causal assignment. Check the existing S3 comparisons without new shots.

## Supplemental Z2 tests after the early balance failures

The first 16 R run already lost .047 R³ at τ ≈ 3.05 and the spray outlet grew to .27 R. Increasing trim worsened energy balance. Keep the original runs. Test retaining more of the spray from τ = 1 onward, with trim fractions .05, .12 and .20, and independently halve grading growth on the outer face of the released solution. A fourth control keeps normal grading at .12. Check the original cumulative limits on all of them. These are attempts to resolve the mass and work fluxes. No change to release or force scoring.

## Domain checks

B at depth 1 has full wall supports and force on the original chart edge. Repeat its pitch (.06), step and radius checks with chart 6. Check a further increase to 10 on B at 1 and on A, and run A at .06 on chart 6. Report the edge share of the sum of absolute forces, including any trace load on the wider charts.

## Independent steady check after Z2 loses its spray

The time-marching runs fail the volume test or lose the outer surface. Add a separate steady calculation with Z2's original harmonic mesh, Rodin forms, wall quadrature and smooth free boundary. Solve for a tangent free streamline of unit speed leaving a translating sphere in a zero-σ liquid. Solve for angle and shape together. No spray cut, imposed angle or experimental inputs. This is a supplemental steady boundary problem. Keep the time-marching verdict separate.

Check the wake speed residual, pressure sign, clearance, linear residual and the axial momentum flux at the outside boundaries. Seek peak speed error below .02, integrated force error against momentum below .01, minimum wall Cp above −.02, and require the same pitch and domain force/angle checks. Compare at least three pitches and extend the wake outlet and tank. A solution that fails these checks is diagnostic only.

## Supplemental refinement and finite σ

Halving outer grading growth with .12 late trim reached full immersion within the volume limit, then drifted. Try factors .25 and .125 and refine pitch at .25. Keep the same gates. For the steady independent check, vary the initial angle, pitch and downstream length. Add σ = .04 by changing the free speed to √(1+σ) and referencing all pressures to the cavity. Check the change against the zero case and test outlet sensitivity. This ideal auxiliary comparison cannot correct S2.

## Depth and cavity diagnostics

S3 depths are closer to .38, .59 and .81 R for W2–4. Retain the three planned immersions and add .6 and .8 on the same .075, .06 and extended .075 settings. These give more direct fixed-depth context for W3 and W4. Check the void away from the wall by saving occupancy in the rear on A chart 6 and 10. Repeat the .075 histories for this diagnostic. Compare histories byte for byte. No changes to the main scores.

## Last tow checks

B at .8 has a small edge load (.0000375 absolute at .06). Repeat at .06 on chart 6. Complete the step and radius checks there at .075 and on the default chart at .6. Repeat the two B controls at 1 on chart 6. No change to the original comparisons or tolerances.

## Short matched comparison

Two quarter-growth sharp runs give just over three valid units after immersion, ending at 5.392 and 5.403. Their last valid three-unit means are about .334 with spans about .009. Compare on 2.38–5.38, fixed after seeing these two histories. Run the same .04 setting to 5.5 with time cap and displacement limit halved together, and separately with tank radius and depth 24. Keep the same gates. Retain the original 7–10 test even if this secondary interval works.
