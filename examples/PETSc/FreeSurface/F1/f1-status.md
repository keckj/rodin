# F1 log in UTC

1 January 2027. Read the operating rules, S2, S3 and the Z6 and Z7 findings. Checked oarstat -u. No available F1 allocation. Requested one node with 96 cores for 24 hours on hysop. Job 2137607 started on kraken-c12 with physical CPUs 0–95 in domains 0–3, 24 each. No other job used. Plan pushed first as 2cb78ffed. The new launcher uses only the fold worktree for uploads and /hoyt/keckj/splash-fold/f1 for storage. Built Rodin and CreaseCheck under /tmp/keckj-splash-fold-f1-2137607. Use the system Python environment without the stack library path for NumPy. Matplotlib unavailable, used SVG.

02:20. Inspected Fig. 1 and Movie 1. Copied the V2 traces, topology and metadata to scratch and verified 96 files against the S3 manifest. Both onset columns agree with S3 in every case. The saved files omit spatial labels. No shot launched.

The Rodin build and impulse checks ran on kraken-c12. A smoke check caught the reversed orientation of the independent triangle area formula. Corrected the alternating signs and checked against the Rodin gradients. The exploratory impulse batch included a remap on stationary geometry with prescribed bottom velocity. Discard its transport columns. The first batch separates this fixed-geometry pressure test from moving-wall transport.

The first nodal shear step overfilled by .8032 despite small global residuals. Retried with one nonnegative multiplier per face. The face method passed the shear cycles at both pitches and both shorter steps. Divider, thin piston and harmonic checks passed. The refine batch added a dry quarter-unit clearance. Its integrated piston impulse was close to one but part of the load arrived early. A dry neighbour can also violate the flux bound. Test a dry sliver and a second capacity solve before proceeding.

The dry batch demonstrated overfill of an initially empty layer. Tested a second solve on face transfers. It recovers the uniform plug outlet down to thickness 1e−9. In the impact batch a wall crosses the dry layer during one step. The new solve restores the outlet volume but transmits zero impulse. Splitting at known planar contact and starting with the wetted mesh gives the analytical impulse. Check what happens when the wet geometry must be recovered after transport.

The recoil batch solved pressure and the actual N4 material impulse together at fixed geometry. Three radial subdivisions gave matching energy and translation ledgers. This is the instantaneous constrained response, with no nonlinear trajectory. No shot launched.
