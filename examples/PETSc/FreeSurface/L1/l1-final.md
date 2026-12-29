# L1 · The independent water calculation gives a mixed result

**The cause of the speed gap remains undecidable.** The independent calculation agrees with the measured exit speed and angle within the predeclared allowances on W1, W3 and W4. W2 remains too fast. W5–7 reach the depth limit before any return. Compared with frozen E1, the horizontal velocities agree within the speed allowance on W1 and W2 and differ on W3 and W4.

**The W1, W3 and W4 matches do not validate the method.** The subsequent S2 work audit showed that scheme 35’s pressure step creates kinetic energy beyond the work supplied by the wall. S2’s modified water calculation gives **53.47 m/s on W2 and 42.86 m/s on W4** on the nominal mesh. Both exceed the measured speeds by more than their allowances. Its own vertical force checks fail too. The change is large enough to alter the W4 verdict. The two calculations leave numerical error, missing physics and uncertainty in the observed velocities unresolved.

![W2 and W4 trajectories from the original fitted and independent captured calculations](l1-paths.svg)

## What was compared

L1 uses a Rodin tensor finite element mesh moving with the sphere, conservative water fraction transport, ambient gas, slip and coupled translational recoil. It has no fitted water surface, contact search or wake taper. The frozen variant projects the relative normal velocity on an attached film and stops that additional projection above the equator. Saturation pressure still applies there. Its tensile and release rules are assumptions. No physical coefficient was estimated from the seven exit records.

The comparison starts at first touch and ends at the first upward crossing of the sphere bottom through the undisturbed plane. This follows the duration description in [Lyu, Yun and Wei, Table 1 and discussion of Figs. 2 and 10](https://link.springer.com/article/10.1007/s11804-021-00236-9). The optical tracking and velocity estimator are incompletely specified. The observed speeds and angles below are the D1 transcription. Components on the measurement side are inferred by resolving those two quantities. The E1 figures use its frozen repeats.

|Shot|Measured speed / angle|E1 speed / angle|L1 speed / angle|L1 minus measured speed|Speed allowance|
|---|---:|---:|---:|---:|---:|
|W1|56.81 / .94°|57.40 / 1.05°|57.18 / 1.11°|+.37|.50|
|W2|50.86 / 2.68°|53.36 / 2.46°|52.83 / 2.47°|+1.97|.755|
|W3|47.42 / 3.26°|49.72 / 3.44°|47.78 / 3.42°|+.36|1.124|
|W4|38.75 / 4.32°|44.76 / 4.23°|39.57 / 4.39°|+.82|1.794|

Speeds are m/s. All four L1 angles are within .30°. The table uses h/R=.03333, first radial pitch twice that, Δt U/R=.005 for W2 and W4 and .01 for W1 and W3. W1 and W3 each have a matched .04 R repeat. The two-mesh, two-step matrices for W2 and W4 and a wider repeat on each give total speed spans of .130 and .359 m/s. Each separate refinement respects the planned half-limits. W4’s fine-grid angle changes .140° on halving the step, close to .15°. W1 and W3 have no separate time refinement. The limits are engineering comparisons rather than statistical confidence intervals.

|Shot|Inferred vx / vz|E1 vx / vz|L1 vx / vz|E1 / L1 maximum depth in R|E1 / L1 duration ms|Reported ms|
|---|---:|---:|---:|---:|---:|---:|
|W1|56.802 / .932|57.387 / 1.056|57.170 / 1.106|.129 / .182|1.447 / 1.801|1.5|
|W2|50.804 / 2.378|53.313 / 2.287|52.783 / 2.280|.354 / .422|1.775 / 1.977|2.5|
|W3|47.343 / 2.697|49.634 / 2.987|47.692 / 2.849|.532 / .675|1.960 / 2.576|—|
|W4|38.640 / 2.919|44.638 / 3.301|39.451 / 3.026|.698 / .961|2.239 / 3.510|—|

The two methods disagree on how long and how far the ball penetrates. No comparable measured sphere depth is available here. The reported W2 duration exceeds L1 by about .52 ms. W1 lasts .30 ms longer in L1 than reported. A match in exit speed can coexist with a timing discrepancy.

## How W4 acquired additional braking

The finer W4 trajectory receives 23.836 mN s of brake, compared with E1’s 16.589 and 24.969 inferred from the measured velocities. The front sector alone contributes 21.495 in L1 and 13.220 in E1. Mean total braking force is actually smaller in L1. At E1’s exit time, L1’s bottom is still .841 R below the plane and its accumulated brake is 18.542 mN s. **Another 5.294 mN s arrives after E1 has returned.** This accounts for most of the extra 7.247 mN s. The sign of this comparison follows from the histories. The cause of the different trajectories cannot be inferred by subtracting exit speeds.

W2 behaves differently. Only .097 mN s arrives after E1’s return. The total is 7.777 mN s, against 7.036 from E1 and 10.541 inferred. In W3 the corresponding totals are 15.153, 12.439 and 15.640. In W1 they are 1.956, 1.653 and 2.470.

|Shot|L1 front B / L|L1 belly B / L|L1 sides B / L|L1 rear B / L|L1 saturated / film area|E1 loaded area|
|---|---:|---:|---:|---:|---:|---:|
|W1|−.026 / .012|1.126 / 1.754|−.018 / −.068|.005 / −.001|8.53 / 47.34|1.33|
|W2|2.628 / 1.825|1.199 / 1.586|.105 / .085|<.001 / <.001|15.30 / 37.83|3.54|
|W3|4.995 / 2.587|.759 / .944|.128 / .074|<.001 / <.001|21.54 / 39.42|5.10|
|W4|6.124 / 2.325|.518 / .624|.149 / .052|<.001 / <.001|25.38 / 44.07|6.68|

Whole-interval means use N and mm². B is backward and L upward. Small rear entries are bounds on magnitude. The upper zone gives zero. The film area is an estimate based on attached supports. Even W1 shows how much this can differ from saturated area. The experiment supplies neither sector loads nor these areas. See [the full sector comparison](l1-sectors.csv), [equal-time sectors](l1-common-sectors.csv) and [the W2/W4 analysis](l1-pair.md).

## W5 to W7 stopped during descent

The chart excludes the north-polar cap. Both pitches stopped on every deep case at the preset 1.25 R bottom depth, with the centre about .25 R below the static plane. These are finite intervals. They cannot establish permanent entry or rule out a late rebound.

|Shot|L1 stop ms|L1 vx / vz m/s at stop|E1 depth at same time|Brake E1 / L1|Lift E1 / L1|Mean loaded area E1 / L1|
|---|---:|---:|---:|---:|---:|---:|
|W5|1.059|50.56 / −2.49|1.007 R|12.889 / 9.796|7.505 / 4.827|8.56 / 24.39|
|W6|1.018|50.65 / −2.71|1.026 R|12.414 / 9.374|7.245 / 4.664|8.51 / 24.37|
|W7|.484|52.48 / −8.03|1.195 R|6.599 / 4.743|4.308 / 2.881|8.72 / 23.87|

These impulses in mN s and areas in mm² use the same elapsed time in each row. The L1 film areas are 36.57, 36.37 and 36.29 mm². The corresponding mean front braking forces are 8.09, 8.03 and 7.94 N against E1’s 9.79, 9.81 and 10.48 N. Full matched forces and both resolutions are in [the common-time comparison](l1-common.csv) and [sector file](l1-common-sectors.csv).

W5’s measured return is 6.22 m/s at 5.57° after 46 ms, compared with E1’s 38.97 m/s at 5.59° after 2.73 ms. The L1 endpoint precedes either return. W6 is reported to enter after skimming, whereas E1 rebounds at 38.10 m/s after 2.81 ms. W7 is reported to enter directly and E1 records immersion at 2.11 R. L1 does not reach that depth. None of the three L1 stop velocities is an exit velocity.

## Why the force checks were insufficient

The [plan](l1-plan.md) preceded the runs. In the retained discretization, the 100-step still check reached 6.39 × 10⁻¹² in scaled speed and 1.35 × 10⁻¹³ in volume error or less. The moving mass, momentum and energy residuals passed their 10⁻⁷ limits. The prescribed 10.5 μs oblique result was .113916 N of brake and 1.233923 N of lift against .10584 and 1.470 N. The final pitch and step changes passed separately. The horizontal control had zero impulse.

For [Antolik et al.’s vertical nose entry](https://doi.org/10.1017/jfm.2023.820), the wide, refined rolling peak was 1.00489 against about 1.05. The late coefficient was .332736 against .267068 from [the public 4 m/s record](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V4_rigid_R2223.csv), narrowly below the .333834 limit. The final fifth still gives .30206 against .19545. Net normal impulse past 45° was tensile. The ITTC wall-law variant missed the refined wide-domain late limit at .339405 and was excluded from the final shots. See [verification](l1-verification.md) and [the time intervals](l1-steep.csv).

The water energy ledger closes even when a step injects energy. The subsequent S2 analysis isolated the defect in the pairing of the clipped carrier and frame fluxes with the full-face pressure impulse. At nominal W4 settings, .04 R and .01 R/U, the wall supplied 1.17419 J at pressure and the fluid gained 1.28835 J. Film dissipation of .00245 J leaves a combined projection gain of .11171 J. Mixing then dissipates .33523 J. The corresponding combined projection gain on L1’s finer mesh and step is .11413 J.

At those nominal settings S2’s revised W4 returns after 2.79 ms from .805 R at about 42.86 m/s, versus L1’s 3.62 ms, .971 R and 39.71 m/s. S2 also changes advection and release, so the 3.15 m/s change cannot be assigned solely to pressure work. The corrected cases still miss the late vertical force. W1 and W3 have no corrected counterparts in that comparison. Sources are the independent S2 reports at `~/Documents/rodin-splash-soft-work/astra/s2-final.md` and `s2-l1.md`. These results became available after the frozen L1 launches.

## Audit and files

There were 542 recorded attempts in 51 batches, including 178 vertical comparisons and 76 shot trajectories. Twenty attempts failed to complete. These comprise 15 phase-bound failures, one exhausted pressure iteration and four malformed inputs. Completed histories include rejected methods. Initial donor shots failed the tangent control, and P3 shots failed the later force check or exhibited extreme water speeds. The final 20 trajectories include 14 returns and six depth stops. They are marked diagnostic because of pressure work. The largest scaled mass, momentum or kinetic-energy ledger residual in the final series was below 1.23 × 10⁻⁹. Every archived history and status file was checked against scratch. Both deep batches were recovered after terminal disconnects.

[All attempts](l1-table.csv) · [Frozen cases](l1-frozen.csv) · [All shot comparisons](l1-comparison.csv) · [Separate refinement changes](l1-refinement.csv) · [All force sectors](l1-loads.csv) · [Method](l1-methods.md) · [Extensions](l1-extension.md) · [First result](l1-early.md) · [Run log](l1-status.md) · [Placement](l1-placement.csv) · [Reproduction](l1-reproduce.md)

Code and reports are on fork/skipping-ball-levelset under examples/PETSc/FreeSurface/L1. The raw archive is `/hoyt/keckj/splash-levelset/l1`. The two assigned nodes finished the L1 work. The reservation is shared and the project’s final instruction is to leave it to expire.
