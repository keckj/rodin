# Vertical entry converges within the specified tolerances and overpredicts late force

**Fifths 1–3 pass. Fifths 4–5 are too high.** This holds for both shapes and all three surface rules, for free entry against the [Antolik records](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) and for prescribed 6 against both measurement and corrected Shiffman–Spencer theory. The measured late forces lie below both released and wetted predictions.

Mean upward force divided by ½ρπR²U², with initial U and time Ut/R. The free calculations below use the experimental hemisphere with cylindrical continuation. The prescribed rows use the full sphere.

|Motion and source|0–.2|.2–.4|.4–.6|.6–.8|.8–1|
|---|---:|---:|---:|---:|---:|
|6 m/s measured|.847|.801|.478|.316|.270|
|Free 6 released|.934|.785|.524|.447|.419|
|Free 6 wetted|.928|.780|.521|.445|.418|
|4 m/s measured|.869|.806|.471|.272|.195|
|Free 4 released|.936|.792|.533|.459|.434|
|Free 4 wetted|.931|.786|.531|.457|.432|
|Sphere theory|.934|.875|.553|.287|.118|
|Prescribed 6 released|.940|.799|.536|.459|.431|
|Prescribed 6 wetted|.935|.796|.541|.460|.432|

Rodin P1 on a translating meridian reached .0025 R near the wall after direct MMG interpolation failed the transfer check. Last binwise spatial, cap and width changes were at most .0107, .0004 and .0079. Estimated numerical uncertainty including grading reaches .0271. The radius means at 6 m/s touch allowance edges within uncertainty. At 4 the mean fails, the rolling peak passes and the late half fails despite loading beyond 45°.

Allowing suction in sealed liquid changes no finest fifth by .000010. Enforcing wetting carries half fill beyond the still level but the load reduction is small on the cylinder and absent on the sphere. **The predicted systematic late reduction is refuted in this discretization.** Suction in the thin turning layer shrinks with pitch. Establishing physical attachment needs independent contact observations.

The late excess also seen in S2 survives fine meridian resolution. Y1’s falling first fifth is not reproduced. These comparisons do not isolate the cause of either 3D result or the gap to experiment.

[Figure](z1-force.svg) · [Refinement and uncertainty](z1-resolution.md) · [Diagnostics and sources](z1-details.md) · [Attempt table](z1-table.csv) · [Plan](z1-plan.md) · [Checks](z1-early.md) · [Equations](z1-methods.md) · [Reproduction](z1-reproduce.md)
