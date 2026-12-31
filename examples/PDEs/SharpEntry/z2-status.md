# Sharp entry log, 31 December 2026 UTC

10:36. OAR 2137241 running on kraken-c10, 144–167 on domain 6 and 168–191 on domain 7. Original release guard retained. Added isolated sync, command and download paths to on.sh for Z2. Use the existing node-local Rodin build and R1 CSVs. Source branch skipping-ball-axis starts at 85efbffff.

The Z1 interpretation is supported, with one qualification. In the 70–75° ring the wetted calculation holds about 83% of the wall dual volume. That volume itself is only half the normal pitch. In units of R the equivalent uniform thickness is [1+f((1+.8/n)³−1)]^(1/3)−1, from the spherical volume per solid angle. Use last-fifth free 6 on the cylinder at width 6. The wall file has only the finer cap for the finest matched pitch. Full angles and signed turning contributions use the common .00025 cap from the angle file.

|n|Profile cap|Mean fill|Thickness/R|Last full angle|Turning L|
|---:|---:|---:|---:|---:|---:|
|80|.00025|.84068|.0084201|57.375°|−.009190|
|160|.00025|.83425|.0041747|57.836°|−.004586|
|320|.00025|.83063|.0020774|57.938°|−.002245|
|640|.000125|.82613|.0010329|58.058°|−.001115|

The partial volumes have zero volume multiplier. Their signed wall impulse by itself cannot pull on the exterior liquid. A layer of fixed positive thickness is unsupported by these data. Ring averages cannot establish the precise topology of separation. Sources are z1-wall.csv, z1-angles.csv and Grid.cpp in ../Entry.

10:42. Quadratic Rodin forms built on the node. Boundary refinement alone gave irregular dipole errors because Triangle left a coarse interior. Added concentric interior seeds. The impulse diagnostic initially used the pressure sign for the force on the outer tank instead of on the water. Correcting the sign left a coarse error of 3.61e−6, above the diagnostic's initial 1e−8 target. A quadratic interpolation of the curved metric is inexact. Check this diagnostic against 1e−5(10/n)² and retain the entry tolerances. The four values decrease through 1.83e−9. See [checks](z2-checks.md).

10:47. The flat startup, constant-potential cuts and angle-based trims failed near the tip (logs/start, jet, jet2, jet3 and trim). A Neumann cut using the surface derivative survived the 400-step flux test but developed ripples. Applied a sixth-difference filter of strength .55 at the Nyquist frequency. The first prescribed early trial (filter, start .01, pitch .04) reached .2 in 2414 steps. The cumulative force coefficient .94119 includes .02205 from the analytic startup. Compare Z1 released .940, corrected .93395, measured .84680 and leading Wagner 1.97249. Maximum mass, momentum, energy defects .0001891, .001962, .002718. Minimum −1.65 kPa. This is a feasibility trial with a larger startup than planned. Check smaller starts and the time and space changes before interpreting it.

10:49. The distance rule alone cut across a gap of .687 R at the end. Reject radius and both failed no-cut restarts (stop and late). Limiting the amount trimmed after d=.25 retained a much thinner jet. Drain1 reached angle 127.7° but missed the mass gate. Drain2 had a terminal cut .116 R thick and drain3 folded. The first ledger counted discarded segments only. It also needs transport relative to the moving normal section across the part of each step before trimming. Add that quadrature to every run and retain the original trials.

10:53. The sweep restarts retained a thicker layer and met the three cumulative gates on their test suffixes. The two-sided release pilot exposes the wall potential, advances both sides and cuts at an approximately normal exit. The pilot with small trim folded at the outlet. The largest trim (.45) failed energy. Two intermediate trials completed. Running from independent matched states next. The prefix phase reruns the initial interval with the moving-section ledger.

10:53. All attached spatial runs completed. The first release law worked at .04 and lost its inner face on both finer meshes. At .032 the remaining arc compressed into three tiny panels as contact overtook the exit. The two-thickness patch criterion now gives three stable pitches through late time. Prefix controls and complete radius checks in progress. No force comparison used in the patch rule.

10:57. The interim matched free 6 cylinder gives .932, .746, .411, .220, .132 attached and .932, .758, .502, .429, .402 released. All primary cumulative budgets pass. The alternate cut gives a −1158 kPa warning at .00501023 in prescribed 6. Replays locate this at the terminal panel with just one negative panel behind it, .268 times the local thickness. None of the early negative events extends even .28 thicknesses beyond the end panel. The cutoff pressure is sensitive to the startup and physically unreliable. No pressure floor is applied. On the cylinder at 110° and τ=1 the retained layer thickness changes from .08403 to .08349 to .08383 R over the main three pitches in free 6. At 75° the late wall-normal ray often meets the tank before any free surface.
