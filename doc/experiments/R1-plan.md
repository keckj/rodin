# R1 protocol before computation

I expect a narrower taper to preserve the incoming geometry in the failed W7 shift. I expect the fitted calculation to miss part of the early vertical peak and to sustain more upward load late than an added-mass derivative alone predicts. I expect a larger oblique brake than a flat, equipotential surface predicts once the front rises. A failure will not identify a cause by itself.

## Window

Use the untouched E2 executable or its exact source and its saved W7 geometry under /hoyt/keckj/splash-braking/e2. Require the incoming, tapered and repaired counts 0, 3 and 1 and the specific E2 cell sets. Keep accepted shifts unchanged. On failure retry from the original state with less attenuation of interior columns, leaving the trailing wall at rest. Check all signed determinants, wall coordinates and surface crossings before accepting. If no shift is possible retain the whole incoming state and origin and report deferral. No credit for a deferred replay. Check net exchanged water and x,z momentum from changes of lumped P1 mass and momentum including taper and repair. Mirror symmetry cancels transverse momentum. The snapshots have no velocities. Test the map with a separate nonzero velocity field and audit the actual runs. Require replay ledger errors below 1e-12 kg and N s, rigid volume after exchange below 1e-12 m³ and cut/body residuals below 1e-9 N s.

Check identical CSV states except timing for E2 prescribed .075 and .05 R tests (41 each, B/L .1080885584/1.460974033 and .09270957263/1.206287773 N), an unaffected translating control and the failed W7 prefix (2448 states). Then repeat W7 at 56.78 m/s, 10.23°, side 3 R, floor 4.5 R, layer .75 R, arc, through, h = hz = .25 and .1875 R crossed with 1.5 and .75 µs. Seek 3.5 R bottom depth, exit or 2.2 ms, retaining all prefixes. W7 reported direct entry. Distinguish E1 immersion (top submerged, descending for 100 µs with > R floor clearance) from a longer descent. Flag taper within a radius, guard errors, deferred shifts, and censored cases.

## Force references

Use prescribed translation, zero spin and shear. Use the same dimensional regime as a 22.23 mm radius sphere with 6 m/s speed, via similarity if necessary. Keep E1 equal pitches, base treatment, 1 R fine layer, 3 R side and >=4.5 R floor. For both tests use h/R = .15, .10 and 100, 200 uniform steps per vertical radius, crossed. Use a larger box check. Score mean forces over five equal intervals of d = vertical penetration/R from first contact to d = 1. Use cumulative impulses at the interval boundaries. Report the full curve. Divide upward L and backward B by qπR² with q = ρ(speed)²/2. For angle α below horizontal give drag B cos α + L sin α and lift L cos α − B sin α.

* Vertical. Use the [corrected Shiffman–Spencer sphere curve](https://github.com/harrislab-brown/WaterEntrySHO/blob/main/shiffman_corrected_dmdx.csv) in [Antolik et al., JFM, Fig. 3b and equations 3.4–5](https://doi.org/10.1017/jfm.2023.820). Published C at d = .14243, .40683, .92081, 1.00021 is 1.0613, .7021, .1009, .0614. This is a high-mass, constant-speed added-mass model. Check separately against the public rigid R2223 6 m/s mean and SD in g (M = .578 kg, five drops, 20 kHz, nominal speed uncertainty up to 2.5%, about 5% in force scale alone). Set d = Vt/R as in their scaling. Check 2–5 m/s as context. The nose is hemispherical, with finite recoil. Treat the last bins cautiously because the sphere model does not resolve sustained cavity drag. Also compare to [JMSE 7, 122, Fig. 7](https://www.mdpi.com/2077-1312/7/5/122#fig_body_display_jmse-07-00122-f007) at d ≈ .10, .20, .30, .40 (constant 16 m/s, R = .15 m, numerical C ≈ 1.04, .95, .76, .59 from the longer black curve, visual ±.03, no extrapolation). 
* Oblique. Use [Miloh 1991, pp. 80–89, Eq. 6 and Figs. 2 and 5](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/Miloh1.pdf) at 60°. With his energy normalization, B* = C1' sin(2α) and L* = C2' sin²α − C1' cos²α. Digitize the full curves before any run. Treat this as a model comparison with unknown systematic error, especially after separation. His analytical approximation replaces the deformed surface by a plane. [The ONR symposium discussion](https://www.onr.navy.mil/media/document/recent-contributions-basic-hydroballistics#page=21) mentions 51° oblique sphere measurements and time-scale discrepancies but gives no usable force ordinates there.

For each vertical comparator require fine-grid, fine-step absolute errors ≤ max(.08,20% of target) in every bin and ≤15% in radius mean. Require both last mesh and time changes ≤ max(.05,10% of target) in each bin. Apply the same vertical-component rules obliquely, with max(.04,30%) for B and max(.025,15%) for changes, 25% in radius mean B. These are engineering allowances, fixed independently of runs. A discrepancy with an approximate reference alone cannot establish a solver defect. Missing bins preclude a pass. Also require vertical spurious radius-mean |B*| ≤ .03. No measured pressure or separation target assumed. Bin reflected normal impulse on exact spherical bands of 10° from the downward pole including dry area, split oblique fore/aft. Report the angular edge of positive traction separately from a geometric detachment estimate, azimuthal variation and sensitivity to h and dt. Check that integrated cuts recover forces.

## Decisions and execution

On failure isolate changes in stabilization, transport and surface motion, including wider walls. A correction needs a reason from the equations, a reproducible predicted change and confirmation on both references. Recheck E1 shallow means .10584 and 1.470 N (30/20% and 15/10% refinement allowances). Freeze before repeats. Reproduce W1–4 and then V2, A, B per E1 frozen and reproduction documents, with unchanged controls if no correction qualifies. No shot-based tuning. Keep reversals, failures and disagreements.

Work only on skipping-ball-window, Rodin finite elements only. Build, compute and test via on.sh on own Kraken allocation 2135580 or its dedicated successor. Stage /tmp, enumerate allowed cores by NUMA domain and bind CPU and memory before workers start. Check samples, rates, archive copies and terminal status. Preserve E1/E2. Archive under /hoyt/keckj/splash-window/r1, push finished steps to fork and release only this allocation. No external contact.

## Frozen before the first trajectory

[Full tabulation](r1/r1-reference.csv) and [source checks](R1-sources.md). The five vertical bins are .934, .875, .553, .287, .118 for the constant-speed sphere model, and .847, .801, .478, .316, .270 for the rigid experiment. The oblique literal B/L means are .31425/.41021. Carry the half-scale comparison .15712/.20510 throughout because of the internal discrepancy documented in the source checks. Keep the original pass rules. Run on the assigned portion of job 2135579 per the 12:35 UTC on.sh update. Never release that shared job.

## Supplemental geometry test after the first fine W7 failure

The .1875 R, 1.5 µs run failed as in E1 near the sphere, outside the outlet. For meridional motion only, invoke E1's carried retreat on the first otherwise inverted configuration immediately before measurement. Retain the usual retreat elsewhere. Predict no change of accepted histories to failure and a longer prefix. Require exact agreement on those histories and keep the original mass, moment, surface, gap and energy guards and 2.2 ms endpoint. Treat this as a separate mesh-motion test. Keep it out of the base prescribed and frozen runs.

## Single-change screen after the first coarse failure

Run existing alternatives one at a time at .15 R, 100 steps per vertical radius, at both angles. With this late excess I predict reducing donor mixing (midpoint then central with midpoint held, also smooth vs midpoint) will reduce late drag, and allowing tensile water contact in the unvented limit (bound) may reduce the upward component. Check vented opening (sealed), half stabilization (pressure), half horizontal relaxation rate (relax), no rounding (sharp), tangent-only repair (repair), sweeps (sweep), and meridional slide (arc). Separate equal-width controls and the 4.5 R larger side test. If sharper momentum transport reduces the discrepancy, compare its energy ledger and its force distributions under refinement. Requiring simultaneous agreement in both force directions rules out choosing a small vertical error alone.

## Confirmation after the coarse screen

Removing the symmetric donor term at fixed midpoint lowered late vertical drag, but also lowered oblique B. Check central on the full crossed grid and both base and central on the E1 shallow controls before considering any adoption. Add .075 R at 200 and 400 and .10 R at 400 to judge whether the reduction survives further refinement, with unchanged criteria. Keep all failed runs.

## Equation checks after the crossed base runs

The donor ledger accounts for about .197 of the input work in vertical entry at .10 R and 200 steps. The present antisymmetric edge integral evaluates both the relative P1 flux a and a basis function at the centroid. On a tetrahedron the exact integral of φⱼ a is V/4 times (ā + (aⱼ − ā)/5). Replace that product alone, including the projected pressure subscale. Predict unchanged row sums up to roundoff, a smaller effect than removing donor diffusion and lower late force with central vs donor after this change. Check these predictions at both angles on the two planned pitches and steps. Require agreement with independent degree-two quadrature. Test separately using the material surface speed instead of redistributing tangentially. The latter should directly reduce relative transport there but may cause mesh failure. Keep the same acceptance tests. No production change without simultaneous support.

## Depth resolution and interaction checks

Central still carries appreciable late load, and material surface speed changes the late force at coarse pitch. At both angles compare central against central with material surface speed, and central against central with E1's bounded tensile contact, separately. Predict lower late vertical force if surface transport or detachment contributes with donor mixing removed. Independently halve only the fine vertical pitch at fixed horizontal pitch, layer and step for both base and central. This tests the dependence on near-surface depth resolution. Use the same comparison bands, log any lost histories and keep the original controls.

## Shallow taper clearance

The E1 shallow tank places the leading edge of its 1.5 R buffer within 1 R behind the centre. Repeat the three shallow base checks with the existing .75 R buffer at fixed walls and inputs. Predict minimum trailing clearance above 1 R and changes smaller than the original E1 refinement allowances. Keep the original runs.

## Width check after the base box comparison

At .10 R and 200 steps, moving the side walls from 3 to 4.5 R decreases late base vertical drag from .551 to .505. Compare central at those widths to test the width effect independently at zero symmetric momentum diffusion. Predict lower drag but continued failure against the same targets. Keep the 4.5 R floor.

## Opening check at the planned finer setting

At .10 R and 200 steps, changing only the opening rule at zero symmetric momentum diffusion reduces late vertical drag from .473 to .373 and gives negative mean pressure over 60–90°. Complete the same two-pitch two-step comparisons using only bound and only sealed with original donor transport. Expect less late vertical force if contact can sustain tension. Check whether allowing only enclosed tensile patches retains any substantial part of that reduction. Do not select either physical extreme by agreement with a force.
