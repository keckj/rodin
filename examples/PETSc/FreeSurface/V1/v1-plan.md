# V1 protocol before numerical work

Audit ad1dac76b. Reconstruct exposure from the chronological L1 log, versioned plans, implementation and actual inputs. Separate results available to the investigator from evidence of choices made on those results. Keep earlier failures. No correction from a shot or reselection on a new force.

## Selection and independent test

Keep L1's prescribed 10.5 μs oblique mean targets .10584 N backward and 1.470 N up, errors ≤30% and 20%, separate pitch and step changes <15% and 10% of targets. For the 4 m/s rigid vertical case retain .05-wide rolling peak 1.05, late mean .26706757 over [.5,1], full .522697 (supplementary), errors ≤25%, peak and late changes <12.5% of targets, and loading past 45°. Distinguish nominal passes from confirmation at minimum radius 8 R. Retain the still speed and volume limits 1e-9 and 1e-10, dynamic mass, x and z momentum and energy residual limits 1e-7 in L1 units, and tangent drift <.1 m/s. Do not equate aggregate closure with accuracy.

Test **frozen slip 35** against the [Antolik et al. rigid 6 m/s record](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V6_rigid_R2223.csv), [JFM §§2–3](https://doi.org/10.1017/jfm.2023.820). This is a different set of drops in the same apparatus. Use the reported R = 22.23 mm, M = .578 kg, finite recoil and body weight. Predeclare R1's measured coefficients over successive fifths of tU/R to one, .8467968, .8013230, .4779515, .3156154, .2696384 and mean .542265. Reintegrate g readings linearly without a shift, normalize by ρπR²U²/2 with ρ = 1000 and g = 9.81. Require every bin within max(.08,.20 times reference), mean within 15%, |mean lateral coefficient| ≤.03. At minimum radius 8 R compare h/R = .05, 400 steps separately with .06667 at 400 and .05 at 200, requiring each bin change ≤max(.05,.10 times reference). Report 4 R as well. Use R1's prescribed vertical sphere model independently as a theory check (.9339538, .87483, .5530061, .287121, .1175898, mean .5533001, same bands). No retuning on either test.

## Wall and domain

Use W2 (58.41 m/s, 2.60° down), W4 (56.69, 4.53°), R = 3.5 mm, M = 1.397 g, h/R = .04, dr/R = .08, Δt U/R = .01, minimum outer radius 4 R. Hold scheme 35 fixed except for these separate changes.

* Enforce no tensile wall pressure at either stage, keeping interior suction. Also suppress suction everywhere as a separate control.
* Use 101325 Pa ambient. A literal one-atmosphere absolute floor is identical to zero gauge tension. To cover the distinct interpretation of one atmosphere of available suction, also allow 101325 Pa deficit (zero absolute floor) instead of 99000 Pa. Report the combined normal traction and the pressure stage separately.
* Release film on loss of full coverage. Additionally disable only the film projection to bound the effect of this operation including flow feedback. Compare to the direct signed film brake, its pulling part and the tensile part of the combined traction in the frozen calculation.
* Include other documented reference passes. Include 23 and 35 with ITTC as marginal controls even if they fail wide confirmation. Check near misses 31 and 33 as diagnostics. Recheck vertical peak and late, and prescribed early force for alternatives. A failed gate excludes physical inference, never the requested sensitivity run.
* Repeat frozen shots at minimum 8 R and report actual radius, angular truncation and residual loading at return. Check horizontal tangent and moving ledgers. Predict that deleting attachment will change the pressure force as well. Test whether changes exceed half the shot speed bands.

Interpolate the first upward return of the bottom to the static plane. Compare to [Lyu et al., Table 1](https://html.rhhz.net/jmsa/html/20210410.htm) speeds and angles 50.86 m/s, 2.68° and 38.75 m/s, 4.32°. Keep existing engineering limits .755 and 1.794 m/s for speed and horizontal comparisons, .30° for direction. Stop at 1.25 R depth or 50 ms, never score an incomplete return. Separate body work, retained and outgoing water kinetic energy, transport and projection including wall work at full steps. Independently compare momentum and energy with the body change including weight. Report physical assumptions and what the ledgers cannot identify. Require a robust event, force tests and both shot comparisons for an unconditional positive verdict.

## Execution

Only Rodin PhaseEntry through on.sh on the assigned part of 2135579. Isolate scratch and archive from L1. Stage inputs and build in /tmp, bind workers and memory per actual domain before initialization, record page maps, use and throughput. Save complete and failed histories under /hoyt/keckj/splash-audit/v1. Never release the shared job. Mirror V1 documents on skipping-ball-audit.

## Supplemental theory check before running the oblique case

Keep the primary tests unchanged. To probe backward force independently of the vertical drops, also prescribe R = 22.23 mm, U = 6 m/s, 60° down for one vertical radius. Use the same h, steps and widths as for fixed6. Use R1's pre-existing readings of [Miloh, Eq. 6 and Figs. 2 and 5](https://www3.eng.cam.ac.uk/~hemh1/dambusters/calcs/Miloh1.pdf). The five backward coefficients are .0416233, .1717978, .3185891, .4584522, .5807783, mean .3142481. Upward they are .5469219, .6429375, .4890000, .2828750, .0893125, mean .4102094. Repeat with all targets halved given the reported normalization conflict. Keep the vertical tolerances for lift. For brake use max(.04,30%) per bin, max(.025,15%) for changes, 25% for the mean. This is supplementary approximate theory, with no new selection. Check transfer of the original 4 m/s reference at the shot pitch and step as a diagnostic.

## Diagnostic refinement after the shot-resolution vertical miss

The completed 4 R .04/100 transfer control has late .361593. Test the same 4 m/s case at .04 and 200, 400 steps and .03333 and 100, 200, 400, at minimum radius 4 R. Add .04/400 at 8 R. Use the same late, peak and change allowances. Check the original prescribed oblique case with the shot time increment .01 and final fractional step to 10.5 μs, on .04 and .03333 at .01 and .005 in the 4 R domain. These controls expose the effects of transferring the original passes. They will not select a new treatment.

## Transfer of the measured holdout after completing the 4 m/s refinement

Apply the same measured 6 m/s levels at .04 and .03333, 100, 200 and 400 steps, 4 R minimum. Add .04/100 and .04/400 at 8 R minimum. Keep the primary 8 R .05/400 test, its tolerances and the frozen model unchanged. Check refinement in 4 R between .04/400, .03333/200 and .03333/400. This checks whether disagreement on the 4 m/s case carries over to the independent velocity.
