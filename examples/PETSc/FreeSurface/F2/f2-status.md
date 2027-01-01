# F2 log in UTC

1 January 2027. Read F2 and F1, checked oarstat -u and reserved a dedicated hysop node for 24 hours. Job 2137621 on kraken-c12, 96 requested cores. No earlier allocation reused. The F2 launcher writes only under /hoyt/keckj/splash-fold/f2 and new node-local scratch. Earlier archives are inputs only.

Before runs, inspected L1/Water.h and S2/Power.h. S2 uses one fraction per nodal dual volume. It has a spherical chart and can compare a spherical nose. It has no plane-wall column geometry. The prescribed path will use the original gap argument and vent law.

03:14. Plan pushed as c7b1cd8d8. Verified CPUs 0–95, domains 0–3 with 24 physical cores each. Built FoldForms and FoldApproach locally on kraken-c12. The C++ driver passed the repository formatter and lint. S2 completed the eight prescribed approaches. Its premature impulse is .01779, .02394, .01319, .00850 for Courant .25. The initial F1 calls in plain exhausted the 100-iteration cap on four runs. Very small wet supports also produced large unscaled residuals. Retained all four incomplete prefixes. Used S2's 1e−12 pressure resolution, strict reflection and a longer scaled free set solve in sector. All 24 histories completed.

The stationary-wall result in sector at Courant .125 gives .91938, .91269, .90750, .90317 instead of 1. Early impulse falls to .01793. No water left the domain. The corresponding piston gives .99999 at the finest pitch. The sector cap has a decreasing early load. Investigate liquid left in the trailing layer and repeat with a volume-matched plane at the wall.

03:17. Batch remedy completed all 72 cases. Limiting pressure to reconstructed contact (plane) removes premature column load. At h = 1/64 and Courant .125 it still gives .90321. Water above z = 1 retains .062128 momentum and is still moving at unit speed. The old void share can cancel an outgoing sweep in a mixed cell. Removing it from the transport request (flow) restores .99987 but gives .20673 early. Combining full transport with the pressure mask (both) gives 1.00019 and .09149 early. Next use reconstructed wet areas in transfer.
