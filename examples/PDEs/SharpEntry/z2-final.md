# Keeping the water attached lowers the late entry force

**The prediction holds for all three motions and both shapes.** The first two fifths stay within .041 of Z1 released. In free entry at 6 m/s the last fifth drops from .402 released to .172 attached on the sphere and .132 attached on the cylindrical continuation. The measurement is .270. Both late measurements at each speed fall between the two laws. **The experimental contact line was unobserved, so these forces cannot identify the cause.**

Mean upward force in units of ½ρπR²U² over fifths of τ=Ut/R, using initial U and the original clock. Each released solution applies to both shapes. The cylinder continues a hemispherical nose.

|Motion and source|0–.2|.2–.4|.4–.6|.6–.8|.8–1|
|:--|--:|--:|--:|--:|--:|
|Corrected theory|.934|.875|.553|.287|.118|
|Prescribed 6 attached sphere|.938|.759|.417|.230|.174|
|Prescribed 6 attached cylinder|.938|.759|.417|.221|.131|
|Prescribed 6 released|.938|.771|.513|.440|.413|
|[Measured 6](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862)|.847|.801|.478|.316|.270|
|Free 6 attached sphere|.932|.746|.411|.228|.172|
|Free 6 attached cylinder|.932|.746|.411|.220|.132|
|Free 6 released|.932|.758|.502|.429|.402|
|Measured 4|.869|.806|.471|.272|.195|
|Free 4 attached sphere|.934|.752|.420|.240|.188|
|Free 4 attached cylinder|.934|.752|.420|.231|.147|
|Free 4 released|.934|.765|.511|.441|.417|

Z1's effective wall layer thinned from .00842 to .00103 R with refinement. Here the free 6 cylinder retains .08349–.08403 R at wall arc 110° at τ=1 across four pitches. The turning layer carries tension. At 6 m/s the attached cylinder misses low in both late fifths, release misses high and the sphere verdict is sensitive to truncation. At 4 m/s both attached shapes pass all force tests. Release misses both late fifths, the mean and the late half.

Rodin quadratic elements and an independent pressure potential passed the [unit checks](z2-checks.md). All 152 scored trajectories passed the [balance tests](z2-budgets.csv). Last pitch, time and width changes were below .0010, .0008 and .0072. The larger uncertainty comes from the spray cut. Moving its transition shifted prescribed release from .298 to .384 R among completed cases and moved the attached sphere's last fifth by up to .02711. **The alternate cut reached −1,473 kPa** near the artificial outlet at startup, below the −99 kPa warning. Primary runs stayed above −20 kPa. The model omits cavitation and the tip beyond the cut. Physical release time and the uncut limit remain unknown.

[Forces](z2-force.svg) · [Surfaces](z2-surface.svg) · [Results and published comparison](z2-details.md) · [Methods](z2-methods.md) · [Plan](z2-plan.md) · [All attempts](z2-table.csv) · [Scores](z2-scores.csv) · [Reproduction](z2-reproduce.md) · [Log](z2-status.md)
