# Z7 progress on 1 January 2027

* Read the earlier studies and checked the worktree at df905cf6f. OAR reports 2137241 running on kraken-c10. Keep the reservation. Chose angularly coupled quadratic sections and froze the tests in [the plan](z7-plan.md).
* Created the z7 launcher without changing the release guard. Kraken allows CPUs 144–191 and memory nodes 6–7. The placement helper found 24 physical cores per domain. Staged data in local /tmp, including the verified Rodin element tensor.
* Built the swept mesh, two potential solves and sheet accounting. In the trial the shortcut for identical sections repeated the front horizontal quadrature around the cylinder. This gave a spurious brake. Restored quadrature at every angle. Discard all four trial runs. Direct assembly supplied the check.
* Tested φ = x in a cylinder with a wavy top. Relative nodal error falls from .00785 to .000120 on refinement from 3 to 24 intervals. Direct and cosine solves agree on the flat cylinder. Started crossed vertical runs and full matrix repeats.
* Gate 1 passes on both vertical paths with .06 and .05 pitches and both time settings. All eight force errors are below .0061. Saved the first gate before E1. Extra .04 and unreduced checks are in progress.
