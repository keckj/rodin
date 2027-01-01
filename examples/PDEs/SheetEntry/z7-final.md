|Steel case|Published exit, m/s|S3 return, m/s|Change needed, m/s|S3 tilt|Validated sharp braking coverage|
|:--|--:|--:|--:|--:|--:|
|W2|50.86|53.447|−2.587|45.23°|0%|
|W4|38.75|42.693|−3.943|61.43°|0%|

**(c) Undecided.** The fitted 3D solver passes both vertical checks. It cannot maintain an outgoing sheet around the rear of the sphere in prescribed oblique entry. No W2 or W4 path passed the prerequisites for a sharp comparison. The table gives the speed change needed to reach the published value. The change attributable to S2 water remains unknown.

**What worked.** With the overturned surface and exported jet included, the .05 mesh gives mean vertical loads .94081 and .92310 against .9381 and .9204. The resolved work errors are 1.38% or less. E1 is marginal. At pitch .035 the mean brake and lift are .08661 and 1.17692 N against the early disk estimates .10584 and 1.470 N. The lift clears the acceptance floor by .00092 N. Starting earlier changes lift by much more.

**Where it stops.** At depth .0296 R the base rear pressure goes negative inside a still-loaded strip. A second free face opens and reaches the cut near .058 R. At .0892 R the cut outruns the modelled sheet. Water would have to enter from a region already discarded. Other grids lose the turn, close the sheet or encounter recontact. All 14 final controls stop by .093 R, short of the .4 R target. The limitation is the assumed continuous ring of outgoing sheet. A solver must allow that ring to end and retain the rear surface where water can return.

**Energy.** On the same zero-gravity E1 motion from .005 to .028 R the fine sharp sheet carries 65.79 μJ away. Saved S2 loses 68.62 μJ to projection and mixing. The difference is comparable to the 2.34 μJ sharp balance error. For steel those numerical losses total .1833 J and .3377 J through return, 47.28% and 34.76% of work. S2 separately exports .1990 J and .6275 J through its ports. The share of the numerical losses that would leave in a resolved steel jet is unknown. The early energy match cannot explain the speed gaps.

[Force and sheet](z7-force.svg) · [Gate checks](z7-gates.md) · [Evidence and failed attempts](z7-details.md) · [Methods](z7-methods.md) · [Table](z7-table.csv) · [Plan](z7-plan.md) · [Log](z7-status.md)
