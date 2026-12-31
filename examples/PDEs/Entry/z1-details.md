# What changes the late force?

The [resolution tables](z1-resolution.md) show each geometry, motion and pressure rule, with the [predeclared tests](z1-plan.md). The [method](z1-methods.md) distinguishes volume pressure, the normal constraint on a wet wall and the actual reaction on the body. The sign of the latter matters most where water turns around the shoulder.

## Does the pressure floor remove important suction?

In a replay of released free 6 m/s on the cylindrical body at n=320 and cap .00025, the following time-averaged areas have a binding volume pressure floor. Each entry gives area in R² followed by the angular span of the union over time. Full bulk and all partial supports use meridian area. Wall rows use area of revolution. The partial wall subset overlaps the all-partial row. An angular span can include inactive gaps. Above 90° on the cylinder the coordinate denotes arc length, with one radian per R.

|Region|.6–.8|.8–1|
|---|---:|---:|
|Full bulk|.001202 at 63.00–86.91°|.001242 at 62.44–97.31°|
|Full wall|.001879 at 58.50–59.34°|.001704 at 58.22°|
|All partial|7.349 at 58.50–171.84°|8.433 at 58.22–180°|
|Partial wall|3.603 at 58.50–93.38°|3.544 at 58.22–93.38°|
|Sealed full bulk|.000616 at 73.69–83.81°|.001055 at 81.28–87.47°|
|Sealed full wall|.000033 at 58.78°|0|

The sealed full bulk opens on 354 and 259 steps, the sealed full wall on one and zero. The partial area includes previously empty space in dilute cells. It does not measure new cavities. Full-wall, half-fill and positive-pressure angles average 58.57°, 65.07°, 58.57° in the fourth fifth and 58.11°, 64.03°, 58.11° in the fifth. The complete [diagnostics](z1-contact.csv) include both shapes and separate controls. Twelve replays at n=160 and 320 reproduce every common history column exactly.

The signed sealed law prevents those isolated openings. Yet at n=640 across both caps, geometries and motions the largest bin shift from released is below .000010. The proposed explanation by lost suction inside sealed water fails. The front remains exposed to gas in both laws.

## Does transport determine the positive-pressure angle?

The angle below is the last positive pressure from the downward pole averaged in each bin, for free 6 on the cylinder. The [angle table](z1-angles.csv) keeps the pressure angle, water coverage and still level separate. The signed wetted rule requires a separate interpretation because of possible pressures of both signs, including on the rear surface.

|Released run|.6–.8|.8–1|Gross projection|Gross mixing|
|---|---:|---:|---:|---:|
|40, cap .00025|56.45°|56.25°|.0678|.2145|
|80, same cap|57.69°|57.38°|.0467|.1757|
|160, same cap|58.26°|57.91°|.0315|.1373|
|320, same cap|58.57°|58.11°|.0214|.1081|
|640, same cap|58.72°|58.25°|.0147|.0897|
|640, cap .000125|58.69°|58.23°|.0143|.0908|
|320, cap .00025, minmod|58.30°|57.90°|.0218|.0740|

Limiting the reconstruction reduces mixing at 320 by .0341 and changes the last angle by −.21°. Its fifths are .92518, .77490, .51443, .43889, .41197. Compare .92521, .78574, .52730, .44878, .42122 with the original donor. This is a measurable transport effect but does not support a release angle set mainly by donor mixing. There is no claim of separate convergence of mixing in time.

Using the recorded acceleration to infer work gives .84685 in ρR³U² at 6 m/s. On joint refinement from 320 to 640 the released excess work changes from .12301 to .12316, while summed loss decreases from .12946 to .10515. At 4 m/s the estimated work is .81863, excess .16784 to .16821 and losses .13068 to .10615. The comparable magnitudes do not imply that subtracting the numerical losses would correct the force. See [work and momentum](z1-work.csv).

### Independent comparison

[Heinz Struck, NASA TM X-53568 (1966), printed p. 8 and Fig. 9](https://ntrs.nasa.gov/api/citations/19670010932/downloads/19670010932.pdf#page=13) reports a smooth separation angle of about 56–57° from the stagnation point and a zero-cavitation-number drag coefficient .31 for the steady free-streamline sphere. These are theoretical results read in the report text. The same discussion places observed tunnel detachment nearer 80°. No abstract-only number is used. At fixed 6 the released sphere has a final-fifth coefficient .43147. The pressure edge is near the theoretical angle, but the force is larger. The transient load includes acceleration of water, gravity and evolving geometry. It cannot be equated to steady drag. [Brennen, chapter 8](https://media.library.caltech.edu/CaltechBOOK%3A1995.001/chap8.htm) discusses the difference between potential-flow detachment and observed cavities.

## Other controls

At n=320 and .00025, the exposed-air term changes any bin by at most .000012 and the spatially varying stress by .000075. Removing dilute spray at the wall changes at most .000434. The equator drain is essentially inactive. A 45° drain changes the free 6 cylinder by −.00037, −.19723, −.10949, −.07089, −.06213. That strong sink also spoils earlier bins. None of these tests resolves a squeezed air layer or identifies a physical separation angle.

For the released free 6 cylinder, outer radius 6, 8, 12 gives .42122, .41254, .40860 in the last fifth at the same pitch. At 6 R, growth .10, .05 and .025 gives .42122, .41351 and .41020. The fixed 10% grading leaves finite spacing away from the nose, so shrinking the contact pitch alone does not establish a continuum limit everywhere. The estimated effects of grading and width enter separately. The [control table](z1-controls.csv) gives every signed change.

A clock shift of +50 μs raises the measured first fifth by .06319 at 6 and .04415 at 4. A negative shift lacks first-bin coverage. Either shift changes the last fifth by less than .00284. Varying incident speed by ±2.5% in both time and normalization changes that fifth by at most .01306. These are [measurement sensitivities](z1-clock.csv), separate from the unshifted score. No contact time or speed was selected by agreement.
