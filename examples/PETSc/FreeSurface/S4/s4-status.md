# S4 log, UTC

31 Dec 2026, 22:37. Started from 02b2acfb0 on skipping-ball-soft. OAR 2137241 is Running on kraken-c10. Allowed CPUs 144–191, memory nodes 6–7, 369 GiB free in /tmp. Leave the reservation running. All prior archives are read only.

**The pressure argument is sound within its scope.** At ρ = 1000 kg/m³ the ratio 99 kPa / q is .061 at 57 m/s, .77–1.17 at 16–13 m/s. Even at 38.75 m/s it is .132. S3 nominal off → bound removed .214 of 2.607 m/s excess on W2 and .953 of 4.111 on W4. Unlimited tension is a diagnostic. At one atmosphere a steady deficit much above 99 kPa would pass vapour pressure. The cap alone bounds neither integrated impulse over unknown area and duration nor indirect changes to separation. On the softer shots a comparable pressure scale permits larger effects, without establishing their cause. E1's direct shear, spin and air estimates are conditional on the path and area.

Read [the sources](s4-sources.md) before any simulation. No free shot or film requested or scheduled.

Plan frozen after the source check. Unchanged S2 dynamics imply zero cavity number. The measured comparison is a small-positive-σ screen. Neither the solver nor the measurements can identify an exact zero-σ force by themselves.

22:41. Launched six Z2 cases in /tmp using copied Z2 source, tensor and Triangle wheel. Gravity set to zero for the same prescribed water as S2. Repeated the dipole, hydrostatic and wave checks. At the finest settings max Cp error .0001995, dipole drag 9.77e−10, wave frequency relative error 3.02e−7. Added a guarded --s4 route and a scratch-only observer for S2. No changes to the earlier solver files in Git.

22:42. Launched A and the two outside B depths. Build and sharp SSH clients returned 255 when a shared connection closed. Confirmed the linked executable and live sharp workers directly by PID. Disabled connection sharing for --s4. First Z2 runs exceed the frozen cumulative volume tolerance before full immersion. Added the spray controls in the plan.

22:44. B at .7 is running. B at 1 touches the original angular port under load. A has a dilute trace at the edge, with fill under .1 in the first coarse result. Extended the domain checks. Z2 alternate trim split the boundary at τ ≈ 5.29, after exceeding the balance limits.

22:45. The original sharp .032 solution split its boundary near τ = 5.91. Smaller time steps also exceed the volume limit. In the spray tests .05 late trim folded at 1.10. Started the extra angular controls and planned a steady version of the Z2 harmonic calculation.

22:48. The sharp batch parent lost its pipe after copying three cases. Two remaining workers continued on their assigned CPUs. Resume placement sampling by PID, mark three return codes unknown and use the histories and errors. The first steady pilot missed the moving top endpoint in the derivative and divided by an almost zero row sum on the axis. Replaced that quotient by a consistent boundary mass solve and included the end term. Reissued two pilots after fixing a shell working-directory error. At pitch .04 the corrected test gave about .308 and 59°.

The first refinement launcher read the previous batch file while transfer was in flight. No workers started. Relaunched after sync with an additional check of live sharp PIDs before slot selection.

22:53. All 56 original S2 cases completed. On the first 66 completed histories, force sums and work reconstruct to within 7e−13. Fixed an initial missing reducer directory and a column-order error before generating the tables. A at .06 gives .3680 for off and vent. The deepest tow on the larger chart gives .2666 drag and .0813 lift. Adding intermediate depths and checking the rear away from the wall. The independent steady harmonic calculation gave .3090 at .01. Two supplementary starts, one at 50° and one with σ = .04 and a short outlet, penetrated the sphere. Retain both as failures.

22:55. Started the rear-volume replays and a direct comparison with the unmodified PowerEntry executable. The smaller Z2 trim with finer surface grading keeps 2–4 usable on some controls. The .5 growth case eventually loses .096 R³. The archive retains all failures.

22:59. All 84 S2 histories and 13 Z2 entries have ended. The original executable gave identical coarse histories for off and vent. The two missing trace warnings came from the sampler before the first file was created. All three sharp grading refinements reached 10 but exceeded the conservation limits. Reducing the shell and load checks and retaining 18 separate steady calculations including pilots.

23:01. The first complete reduction gave 115 cases. All water ledgers passed. The larger probe finds a dilute core where the chart covers it. At .8 R the original edge carries a small load. Added twelve runs including controls and separate step and size checks for the two extra depths.

23:03. Two quarter-growth sharp runs retain enough history to check an earlier three-unit interval. Added two short controls for this interval only. The six sharp runs reaching 10 still fail the cumulative budgets there.

23:07. Z2 at .032 gives .3341 on 2.38–5.38. The S2 .06 mean on the same interval is .3795 and still drifting beyond the limit. Added an impulse reduction of the existing S3 plane crossings. Rechecked Shlien at source and excluded the paired coefficients fitted to paths. Staged the archived stack, launch copies, build flags, probe headers and version record.

23:11. The two short controls exited normally. Both crossed the momentum threshold before 5.38. The last valid times are 5.154 and 5.158. All 96 S2 rows pass the ledger and time span checks. The final table has 129 rows including 15 moving Z2 runs and 18 steady calculations. The original-driver histories match exactly. All four probe repeats also match both the original force histories and the ring files byte for byte.

Checked 877 batch, 198 steady, 10 replay and 11 reduced files against their node-local SHA-256 sums. A request to copy duplicate prefix and tow console logs found no scratch copies. Both complete logs are already in logs/batch-prefix and logs/batch-tow. Verified them and the final reduction script. No earlier archive was written.

23:13. Decision (a) by the pre-run test. Both S2 primaries are high, and the two independent calculations locate most of the excess on the nose. No matched horizontal pair was found. All 131 recorded worker PIDs are gone and no process remains in the node-local tree. Leave the supplied OAR allocation running. The archive root is `/hoyt/keckj/splash-soft/s4`. Its SHA256SUMS covers the regular files including the final report and the symlink inventory. The checksum of the manifest itself is returned separately.
