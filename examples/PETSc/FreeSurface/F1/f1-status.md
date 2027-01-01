# F1 log in UTC

1 January 2027. Read the operating rules, S2, S3 and the Z6 and Z7 findings. Checked oarstat -u. No available F1 allocation. Requested one node with 96 cores for 24 hours on hysop. Job 2137607 started on kraken-c12 with physical CPUs 0–95 in domains 0–3, 24 each. No other job used. Plan pushed first as 2cb78ffed. The new launcher uses only the fold worktree for uploads and /hoyt/keckj/splash-fold/f1 for storage. Built Rodin and CreaseCheck under /tmp/keckj-splash-fold-f1-2137607. Use the system Python environment without the stack library path for NumPy. Matplotlib unavailable, used SVG.

02:20. Inspected Fig. 1 and Movie 1. Copied the V2 traces, topology and metadata to scratch and verified 96 files against the S3 manifest. Both onset columns agree with S3 in every case. The saved files omit spatial labels. No shot launched.

The Rodin build and impulse checks ran on kraken-c12. A smoke check caught the reversed orientation of the independent triangle area formula. Corrected the alternating signs and checked against the Rodin gradients. The exploratory impulse batch included a remap on stationary geometry with prescribed bottom velocity. Discard its transport columns. The first batch separates this fixed-geometry pressure test from moving-wall transport.

The first nodal shear step overfilled by .8032 despite small global residuals. Retried with one nonnegative multiplier per face. The face method passed the shear cycles at both pitches and both shorter steps. Divider, thin piston and harmonic checks passed. The refine batch added a dry quarter-unit clearance. Its integrated piston impulse was close to one but part of the load arrived early. A dry neighbour can also violate the flux bound. Test a dry sliver and a second capacity solve before proceeding.

The dry batch demonstrated overfill of an initially empty layer. Tested a second solve on face transfers. It recovers the uniform plug outlet down to thickness 1e−9. In the impact batch a wall crosses the dry layer during one step. The new solve restores the outlet volume but transmits zero impulse. Splitting at known planar contact and starting with the wetted mesh gives the analytical impulse. Check what happens when the wet geometry must be recovered after transport.

The recoil batch solved pressure and the actual N4 material impulse together at fixed geometry. Three choices of radial spacing gave matching energy and translation ledgers. This is the instantaneous constrained response, with no nonlinear trajectory. No shot launched.

The layers test gave two equal bulk states with different exact impulses. Fitting every interface resolves this pair. For the actual crease the first pressure step opens at walls only. A shared linear trace cannot match all requested volumes at n = 2. Tried normal centroid motion, then a point on the line to the opposite vertex. The latter completed the first split. Replaced an early second-step flux estimate based on end areas (batch split) by exact moving triangle integrals (exact). Fitting each flux inverted cells. Pooling left local errors. Subdivision (children) reached the wall. Shortening the second step alone protected the new vertices.

The first rim diagnostic reused a variable during CSV output and failed (rims). Fixed in rim2. Added adjoining released triangles, excluded the triangle itself and repeated (contactedge). A midpoint check missed the sign change along the rim. The edge batch checked both eighth points. The constraint batch added direct edge impulses and support tested their dependence on pressure. Permitting an impulse without adjacent wall pressure removed the inward motion. With pressure support the edge still closed.

02:51. The final matrix uses a point strictly inside the liquid to check the predicted crossing. The first 239 records (verify, wet, sharp, front) included CPU samples from the binding command before Python started. Repeated all cases with a CPU mask before that command, explicit worker entry and exit checks and sampling after binding (controls, water, fitted, moving). Compare.py found identical numerical fields and auxiliary CSVs in every case, excluding throughput. Audit.py independently checked histories and recovered the solid crossings. CPU fractions include child processes. Dividing by Python time alone incorrectly counted launcher CPU against a shorter interval. Use full elapsed launch time. Both C++ files passed the repository formatter and style check on Kraken.

Final distribution on kraken-c12. All 239 workers had the expected single CPU at entry and exit. No sampled worker ran on another CPU in 948 observations. Page counts include repeats from the Python process. Rates are per worker including startup, children and polling.

|Domain|Cases|Samples|Local pages|Other pages|Median CPU fraction|Median cases/s|
|---:|---:|---:|---:|---:|---:|---:|
|0|61|231|2094153|14354|.704|.609|
|1|61|242|2158423|18142|.712|.579|
|2|59|262|2427403|19759|.710|.617|
|3|58|213|1840321|15724|.712|.609|

Decision at d9c27bf41. The second sharp step predicts immediate recontact. No validation or shot run. The report retains the failed controls and the 48 free triangle records for the crossing.

03:01. Sealed /hoyt/keckj/splash-fold/f1 from fc3ef369f. Compared all run folders and F1 sources with scratch, both C++ files with the formatted copies and all generated reports with the branch. All 10,333 files passed SHA-256 verification. The [manifest digest](f1-archive.sha256) and this log entry follow the archive snapshot.

All 95 other CPU locks were free. No scratch executable was active. Seal.sh returned zero. Released only the dedicated allocation 2137607 with oardel. OAR recorded its stop at 04:01:39 cluster time (03:01:39 UTC) with state Error after cancellation of the reservation sleep. The job is absent from the active list.
