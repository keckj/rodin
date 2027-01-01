|Test|Reference|Computed with vent|Decision|
|---|---|---|---|
|V2 horizontal|.475 [.439,.517]|.60880–.67802|All high, numerically unsettled|
|V2 upward|.573 [.533,.650]|.49164–.50523|Settled below the band|
|V2 first fold, N6 minus N4|S3 −1.150 ms at .0625 R, 25 μs|+.025 ms there, −1.150 ms at 50 μs|Advance depends on step|
|A against S3, .05 R, 25 μs|.87512, .66478|.87782, .66407|Numerical checks pass|
|Z4 means at 2, 4, 6 m/s|Measured .6381, .4542, .3905|.6416, .4871, .4273|27/27 fifths, both means and budgets pass|
|E1 brake, lift|Theory .10584, 1.470 N|.08493, 1.21399 N|Pass|
|S4 drag at .06 R|Measured .265–.287, sharp .309, S2 .368|.38285|Report only|

**All eight V2 runs reached 30 ms through a fold.** The 25-position fits are entirely after release. Halving the time step raises the horizontal ratio by .0213–.0320. Its range exceeds .020 on both ball meshes. The upward ratio passes the numerical checks but misses the bottom of the measured band by at least .0278. No exit data entered a solve.

**The earlier N6 fold moves between two regions.** At the matched S3 setting the first three-hit ray appears at 5.125 ms on N4 and 5.150 ms on N6, both near the side. At 50 μs a leading N6 face reverses first. At .05 R the N6 advance falls from 1.050 to .250 ms on halving the step. No first reversed face carried pressure. These are computed overhangs. The images do not establish an overhang in the experiment.

**After seeing F1, the lead replaced exact sub-cell impulse by demonstrated convergence of impulse and timing.** S2 also stores one liquid amount per control volume. At 64 cells per length, the half-speed column gives .11785 premature impulse if any wet corner activates a whole face. Requiring a full owner removes it. Integrated error decreases at about first order. In the cap test at 1/8 Courant, premature impulse falls from .003400 to .000047 over 8 to 96 cells per radius.

Splitting water transfer restores the A event and stability checks. All four fine A horizontal ratios still exceed the experimental .865 limit. Z4 budgets include numerical losses. V2 mixing takes 44–55% of wall work. The method conserves through these folds, with substantial dissipation and no general self-contact test.

[Figure](f2-force.svg) · [Details](f2-details.md) · [Methods](f2-methods.md) · [Attempts](f2-table.csv) · [Scores](f2-V2.csv) · [Rays](f2-rays.csv) · [Gates](f2-gates.md) · [Plan](f2-plan.md) · [Log](f2-status.md)
