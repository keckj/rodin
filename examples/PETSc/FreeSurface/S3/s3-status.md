# S3 log in UTC

**Finished. The lead can use all of job 2137241 on kraken-c10. S3 no longer needs it. It was left running.** Dedicated job 2137485 was released after its workers finished. No S3 solver or batch monitor remains.

## Closeout

22:31 UTC, 31 December 2026. All 128 runs completed without a numerical stop or restart. The [final report](s3-final.md), [details](s3-details.md), [methods](s3-methods.md), [tables](s3-changes.csv) and [audit](s3-audit.txt) are on fork/skipping-ball-soft. The post-scoring comparison uses the nominal grid only. The missing aggregate W4 vent completion line is documented below.

Archived at `/hoyt/keckj/splash-soft/s3` from 0ac5cfaad. All 128 case folders matched node scratch. All 3,658 entries in MANIFEST.sha256 verified. Its SHA-256 is `87bd6ee1743fc2f2a6caeac8fb7bba3c079fc8a43c13c75cb2ff0b16314d614e`. The archive occupies 494 MiB by du. This handoff follows the sealed snapshot.

## Campaign history

31 December 2026. Branch skipping-ball-soft from e48296086. Read S1, S2 and Z4. Checked oarstat -u. On the lead's 2137241, kraken-c10, 48 physical cores on domains 6–7 (144–191). Keep this job. The base build began under /tmp/keckj-splash-soft-s3-2137241. The source copy and outputs go only to /hoyt/keckj/splash-soft/s3. Use explicit JOB and NODE with ./on.sh --s3.

13:11. The first request with -n was rejected before submission. With --name the full node request 2137485 started immediately on kraken-c48 for 12 h. 192 physical cores on domains 0–7, 384 allowed logical CPUs. Its initial stage extracted the stack then reached an undefined stage action. No solver ran. The load action will stage the finished binaries. Release only this reservation after its workers finish.

13:12. Pushed plan 8ec41a9dc before launching any shot. Building an accepted geometry check and the post-crossing steel output. Water equations, film laws and material unchanged.

13:15–13:17. Style and changed-line formatting passed. The first incremental build reused a soft object newer than the changed file. A binary string check caught the missing diagnostics before any soft shot. Forced the instrumented build and checked for both fields. Steel binary identical on repeat build. The steel refinement batch (16) and first soft batch (16) run on c10. On c48 main (16 steel), mesh (12 N6), fine (24 soft) and rest (32 soft) started. Batch logs list PIDs. The login limit rejected wide before it reached the node. Retry on the next available connection. No parameter change.

13:24. All 128 planned histories launched, including wide on c48 after a login became available. First complete A pair at 50 μs reported in s3-early.md. First snapshot had 29 complete runs, all passed ledger checks and independent event review. All eight .10 R V2 cases folded. Shell and energy checks continue.

13:27. Through 34 archived records, 34 ledger passes. B vent at 50 μs changed from 18.70 ms on .10 R to 20.15 ms on .0625 R. Still waiting for matched steps and independent checks. The recorded CPU agreed with the assignment in every sample in this snapshot. Added endpoint film, support and fold fields to the reduction.

13:31. All 16 first cases completed at 30 ms. Updated the early report for both steps. Among 45 archived cases the event audit agrees within 1.7e−12 m/s for velocity from impulse. The N6 ball mass is .069413 kg versus .067998 kg on N4 at the same density. Keep that discretization change in the interpretation. All 16 refined steel cases are advancing on c10. Its slowest observed rate is about .20 step/s on the large domain.

13:43. First, rest and mesh finished. All 12 N6 runs reached 30 ms. The four N6 V2 histories first folded at 3.450–4.175 ms. On N6 vent gives 18.775 ms for B. On N4 at .05 R and 50 μs vent gives .86349 and .67890 for A, 20.20 ms for B. The half-step cases at this pitch are still running. All 67 available attempts passed their ledger checks.

13:53. Wide completed. A vent has .88704 and .62346 on 8 R, a change of +.00819 and −.03229 relative to 4 R at .0625 and 25 μs. The four scored water settings span .01536 and .02316. The horizontal band edge lies inside the results. B vent spans 19.075–20.200 ms. The nominal W2 off history reproduced all 3,001 S2 steps exactly and continued under load. Audit passed for 95 available histories. Seven soft and 26 steel records still pending in this snapshot.

14:07. All 96 soft shots complete at 30 ms, no numerical stop. All 32 V2 histories folded. Off, bound and on never met the gap test on A or B. Vent gave all 16 A and B departures but neither shot met all requirements. The shot table is final. See s3-details.md. Both nominal W2 prefixes matched S2 byte for byte. Main and refine still running. All 105 archived attempts passed the interim audit.

15:29. All 16 nominal steel cases finished. W4 on reached the overall τ = 80 limit, still loaded after its crossing. The four nominal S2 histories were byte identical through the crossing. All 112 available records passed the checks. Compared all 96 c48 folders and their inputs to the archive. The first lock check included its own verifier CPU. Excluding that one lock left 83 free and no solver executable. Released only job 2137485 at 15:28 UTC. OAR lists Error after deletion and the job is absent from oarstat -u. No worker was stopped.

Job 2137241 still needed on c10. The only remaining batch is refine, 16 independent steel runs. The fine W4 time is τ ≈ 7.4 at 15:29. Use JOB=2137241 NODE=kraken-c10 ./on.sh --s3 'bash src/examples/PETSc/FreeSurface/S3/Run.sh progress live'. Leave this reservation to the lead.

18:01. W2 pitch alone, step alone and width finished for off and vent. The speed at the plane changed by about −.023, +.001 and −.042 to −.048 m/s respectively. All 118 archived cases passed the audit. Ten refinements remain on c10. The slowest in physical time is W4 at 1/30 and .005, near τ = 14.4.

20:02. 126 attempts complete. W2 off and vent settle on the tested pair. Joint refinement gives 53.447 m/s for both, about .020 m/s closer to 50.86. Both miss the speed band. W2 angles pass. W4 pitch alone lowers the speed by .176–.178 m/s. Only the two W4 runs at 1/30 and .005 remain. Both are rising near τ = 23. The c10 reservation is still needed.

20:52. Demeter rebooted at 20:46. The lead reported both W4 runs advancing near τ = 28.7 at 20:51. No restart. Interim final report uses the 126 completed histories. The nominal comparison of on with off and vent is an addition after scoring. The next check is at least 20 minutes after the lead's observation. Keep 2137241.

21:28. Both original W4 workers and the monitor were running on c10. Off at τ = 34.215, vent at 33.920. Both on assigned CPUs with over 99.99% local anonymous pages at this observation.

22:29. Both finished, off at τ = 57.960 and vent at 48.585. No run restarted. The batch log ends with the off line. Both individual result files record zero exit codes, and all 32 c10 folders match scratch including the two traces. No solver remained. All 128 attempts passed the final audit. Refined W4 gives 42.6931 and 42.6920 m/s against 38.75. Finishing the archive on c10.
