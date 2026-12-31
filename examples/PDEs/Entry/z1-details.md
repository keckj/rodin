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

## What water on the wall can carry

The signed normal constraint does change coverage. At n=320 and cap .00025, free 6 on the cylinder, the half-fill angles with the wetted law are 91.58° and 102.11° against bin-mean undisturbed coordinates 72.25° and 83.88°. The outermost full supports are still near 58°. At n=640 and the same cap the half-fill values are 91.08° and 102.58°. There is therefore water in the first wall volume well past the level of undisturbed water. At the same time a 90% mean-fill criterion would end near 66°. Interpret these as properties of the computed water distribution. None is an observation of the experimental contact line.

On the cylindrical body at 6 m/s the integrated turning term in the last bin at fixed .00025 cap is about −.0092, −.0046, −.0022 and −.0011 in L at n=80,160,320,640. The [wall profiles](z1-wall.csv) give last-bin gauge pressure at 60–65° of −.01472, −.00733 and −.00366 in ρU² on the first three of these grids. Half fill of a wall volume represents half as much liquid per area when the normal pitch halves. The calculation does not demonstrate a mesh-independent thickness of turning water. A kinematic wetting condition and a resolved layer carrying finite suction are distinct claims. The full sphere also allows fluid to turn around the back and reach the upper pole. The cylinder has no vertical component of normal reaction on its straight side.

No physical fill threshold switches on the projection. Moving the roundoff cut from machine epsilon/100 to 1e−12 in the free 6 cases changes all bins by less than 3.3e−8. The doubled-height cylinder trials at n=320 produce identical stored force averages despite changing how much water leaves the upper edge. Each control is computed on its own trajectory. There is no interpolation between the release and wetting laws.

## Earlier three-dimensional calculations

The Y1 fitted first fifth .868 → .743 → .602 as vertical pitch decreases from .05 to .0125 R fails its refinement test. The Z1 released prescribed first fifth instead changes from .920 to .931 to .940 at .01, .005 and .0025 R with a common .00025 cap. These different numerical methods do not establish why Y1 lost force or why its meshes inverted.

S2 with corrected pressure work gave .40079–.44831 in the last fifth at 6 m/s and .43900–.49293 over the late half at 4 m/s, versus .26964 and .26707. The same late excess survives a much finer meridian calculation with a different treatment of the surface. This weakens the idea that the vertical discrepancy requires coarse three-dimensional resolution. Common model errors, remaining discretization effects and differences from the experiment have not been separated uniquely.

## Exclusions

Of the first 280 attempts, eight early runs stopped on invalid mass or velocity, six grading runs stopped in the active set and two jet controls stopped on empty donors. The recovered series retained the original tolerances. The wetting developments exclude all three wetcheck trials, all 36 wetbase trials (20 step-check failures) and all three wetdiff trials. The latter consist of an earlier deletion variant with an energy failure and two centred reconstructions with speed extrema about 270 and 247 U despite passing the global ledger. The accepted minmod variants stay below 5.45 U. The failed static trials are recorded separately under logs/restA and logs/wetrestA. The raw archive includes incomplete prefixes. No failed interval contributes to a score.

## Final audit

The full [attempt table](z1-table.csv) has 425 records. There are 367 accepted records and 1,659,644 accepted steps. The largest absolute step residuals were 8.58e−17 for transpose, 5.09e−10 for mass, 2.45e−12 for momentum and 1.28e−12 for energy. The largest run sums of absolute mass and energy residuals were 8.13e−9 and 1.97e−10. Maximum volume drift was 7.80e−9 or less. Independently reintegrated finest fifths differed by at most 1.63e−13. Gross projection and mixing losses each fell along every joint sequence in the [resolution tables](z1-resolution.md). Horizontal reaction is zero by symmetry.

The largest post-projection gap speed was 1.78e−15 U or less. Volume and turning projection losses passed separately. Minimum instantaneous wall pressure over the accepted wetted cases was −61.6 kPa to one decimal, above the −99 kPa warning. On the finest free 6 cylinder at 6 R the fourth and fifth minima were only −.100 and −.072 kPa. The largest integrated-profile difference from nodal turning quadrature was 9.23e−6 or less, reaching 5.82e−9 or less in those two finest bins. At the finest pitch the mean pressure in the 60–65° ring in the last bin was −.00184 in ρU².

All 34,461 CPU samples matched their requested physical core. The two NUMA domains each used 23 solver cores with the remaining cores available for monitoring and reductions. Anonymous page observations counted repeatedly gave 398,814,405 local and 28,609 elsewhere on domain 6, 344,117,435 local and 16,880 elsewhere on domain 7. Median CPU fractions were .9989 and .9988. Median throughput over mixed cases was 12.12 and 14.58 steps/s respectively. Exact binary replays at n=80 reproduced the archived free 6 cylinder records under all three surface rules. The [data guide](z1-reproduce.md) identifies source revisions, executable names and units.
