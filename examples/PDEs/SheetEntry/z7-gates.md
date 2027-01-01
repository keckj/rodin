# Gate 1 passes for vertical entry

|Case|Reference|.06|.06 half step|.05|.05 half step|
|:--|--:|--:|--:|--:|--:|
|Z2|.9381|.93437|.93203|.94081|.93957|
|Z4|.9204|.91677|.91443|.92310|.92189|

These are computed mean lifts through .2 from tangency, divided by ½ρπR²U². The Z4 path follows the archived cap trajectory. All eight errors are below .0061. Changes are below .008, compared with limits of .08 and .04. The largest absolute defects in volume, vertical momentum and energy are .000320, .001914 and .008720. Horizontal momentum vanishes to roundoff. At .2 the largest relative defects are .66% in momentum and 3.03% in work. This qualifies the vertical comparison before E1.

Three and four angular intervals span the half cylinder. The 3D operator separates on an identical mesh at each angle. Only the constant mode has a load here. All angular rows enter the residual check. On a wavy top with harmonic field x, relative nodal error falls from .00785 to .000120 on refining 3 to 24 intervals. A direct assembly matches the cosine solution on the flat cylinder to 2e−11. Finer and direct transient controls follow.

|Additional vertical check|.04|.04 half step|.05 direct with two angular intervals|
|:--|--:|--:|--:|
|Z2|.94382|.94345|.94081|
|Z4|.92610|.92574|.92311|

All six pass. Direct assembly solves every angular unknown at both stages. Its means differ from the .05 separated calculation by .000011 or less. At .04 the largest momentum defect is .002244, under .77% of resolved impulse. The largest linear residual across these runs is below 1e−12. The gate archive checksum starts with 7b51a8b0.
