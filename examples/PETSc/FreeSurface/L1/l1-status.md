# L1 restart

Plan frozen and pushed at a6cd2321a. Reservation 2135579 split. Selected kraken-c1 (allowed 72–95, memory 3). Use NODE=kraken-c1 ./on.sh 'bash src/examples/PETSc/FreeSurface/L1/Run.sh ...'. Build started in /tmp/keckj-splash-levelset-2135579. Archive root /hoyt/keckj/splash-levelset/l1. No physical results yet.

P1a linked after adding missing iostream in driver. First still check (h=.12 R) missed speed, 1.363e−9 vs 1e−9. Volume passed. Tighten pressure iteration from 2e−10 to 1e−12 in fill fraction, repeat. No limits changed. Note mixed-cell inner coverage can be nonzero even at first touch. Report pressure support separately.

P1b restB passed with 7.03e−12 maximum speed and 3.27e−14 volume residual. motion passed the ledgers at .12 R / 40 steps. Donor max absolute errors (water, x, z, energy) 2.26e−13, 1.37e−17, 2.50e−15, 2.52e−14. Reconstructed flux 1 generated extra projection energy and asymmetry in the moving test, hold out of production. Oblique donor study launched.

P1b oblique returned four complete results, final passes. See l1-early.md. Next step steep. Group.py takes case/h/steps/radial-ratio/scheme/skin/outer-radius. Scheme 0 donor.

Vertical/Peak.py passes. Frozen scheme and shots in l1-verification.md. Use P1b. Next matrix W2 and W4.

P1b pair W2/4 and second W1/3 completed before deep W5–7. Deep includes a phase undershoot failure. Tangent control shows severe spurious loading. Exclude these donor shots from inference. The donor flux through a cut face at first touch depends on the donor cell fraction. Even with u=0, constant V and no vertical motion this need not preserve a flat surface. Change the horizontal term. Do not advance to new shots without rechecking.

Deep finished for P1b. Tangential 58 m/s reference at .10 R produced 2.807 N brake, 2.874 N lift, both spurious. P2 schemes 3 (linear) and 4 (retained) use clipped x projections of faces. restC peak speed 7.24e−12. motionC includes free descent with residuals below 3e−13 and both horizontal controls with zero computed mean forces. Fraction-weighted wall area .1652 R² in tangent at .10 is mixed water in wall supports, not actual measured area. ObliqueC running.

Revised early comparison passes at the final pitch for 3/0, 3/1 and 4/0. See l1-early.md and l1-extension.md. Use .10 and .06667 R and .02 and .01 U-scaled time after verticalC check.

P2 verticalC passed with 1.06123 averaged peak and .10236 steep impulse at the finest slip setting. P2area only added full area but all pairC runs stopped on phase undershoot. The tentative outflow limiter acts before the implicit frame flux, leaving no reserve against the latter in empty or drained cells. In P3 cap the implicit coverage by twice remaining fill at both ends, keeping unit response where half-full after outflow. Verify again. Same limits.

P3 verticalD, checkD passed prescribed checks (windowed CF 1.06124). pairD launched. Public Git data found while running, V4_rigid_R2223.csv. Late.py reports measured .26707 vs P3 .48782 over [.5,1]. This late failure disqualifies P3 for further shots even though the predeclared peak check passed. Preserve pairD. Investigate interior pressure and momentum transport on verification only.

P3 pairD completed but velocities in some histories exceed 10^100 times the incident speed, W4 energy residuals are unacceptable. Do not rely on apparently reasonable sphere endpoints. P4 reserves a tenth of each donor for pressure and recoil, in addition to the signed-pressure and higher-order momentum changes. checkE and earlyE passed for schemes 5 (interior signed), 6 (velocity slope) and 7 (both). lateE pending.

lateE/F reject schemes 5–9. P3 pairD has extreme water speeds and unacceptable W4 energy residuals recorded in the histories. Continue verification with a bounded film pressure and a sharper phase transport test only.

checkG/lateG rejects 10–13. Trials 12/13 still pass the tangent impulse threshold but lost exact still-plane transport, since their slope correction acts on the horizontal carrier. Trials 10 and 11 retain that equilibrium.

lateH 14–17 missed late drag despite smaller mixing. Test film projection per l1-extension.md.

P8 checkI completed except case 19 horizontal control. Case 19 did not clear the velocity correction of the preceding step before the donor predictor, invalidating its energy identity. Clear it explicitly before rechecking. Verify lateI cases 18,20,21 independently.

P8 lateI at .06667 R and .005 R/U gives .41391 for 18 and 21 and .40590 for 20. The fixed 19 passed the initial controls and oblique forces. lateJ tests it vertically and refines the pitch to .05 R.

lateJ/P9 corrected 19 finished. P10/lateK spreading allows net tension past 45°. Late CF .36389 at .06667/100 in trial 22 remains 36% high. Check spatial aspect ratio and step.

P10 .10 and .06667 R with radial spacing twice angular pitch, trial 23, finally meets the late mean and change limits but the 200-step peak changes from 1.279 to 1.023. Need another mesh. P11 checkL repeats simple tests and the .025 R early test.

P11 checkL had four input failures from an unexpanded 27..29 in the list. Repeated explicitly as checkL2. Early .025/80 with scheme 23 gives .113916 and 1.23392 N. LateL .05/200 fails late at .335907, 25.78% high, despite satisfying the peak. 27, 28, 29 and ITTC also miss late. No new shots. Style check passed on three formatted sources.

boundsM, 23 passes nominal .05 R at 400 steps with late .333178 but the larger 200-step domain gives .344536 (.350773 ITTC). Domain-dependent pass is weak. Rechecking on both pitches in the wide domain. P12/checkN rejects 30 and 32 for prescribed early lift 1.137 N. 31 clears the simple checks including the refined oblique. lateN running.

P12 lateN .05/200, 31 gives .334326 (outside .333834), and .342812 in the wider domain. 23 with 400 steps in 8 R gives .341703. P13 checkO rejects 34 at oblique. lateO rejects 33 at .35376. Releasing film at the equator (35) gives .326870, with the peak and both change checks passed. Check wide-domain and temporal robustness plus prescribed loads at feasible shot pitches.

checkO/lateO and finalV give oblique forces in range at .04 and .03333, zero net tangent on the coarser of those meshes. At .05 R the 400-step late pressure coefficient for 35 is .324224 in nominal 4 R. At 8 R, 200 gives .335484 and 400 is pending. ITTC in 4 R has .333578 at .05/200, barely inside the late tolerance, checking wide. Outputs audited through lateO. See l1-methods.md.

Nominal and wide-domain slip 35 passed the agreed final peak, late and change checks. Wide .05/400 gives .332736. See l1-verification.md for the two shot pitches. P13 pairFinal running on 72–81. ITTC finalSkinWide separately on 92–95. All processes launched in foreground through on.sh. The sampled pairFinal page map at 8.20 s counted 217362 anonymous pages on node 3 and one on node 0. Average CPU use was 9.65 of 10. For progress use COMPILE_OFFSET=13 with Run.sh python3 Progress.py pairFinal.

finalSkinStep and finalSkinWide finished. ITTC gives .330531 at .05/400 in 4 R but .339405 at the same resolution in 8 R, 27.1% high. Do not use for the new shot comparisons. In pairFinal a sample showed eight workers on one last-level cache and two on the next. Spread.py moved four of the ten workers to free cores in the same bound domain after checking the team process, executable, user and current affinity. See logs/spread-pairFinal. Anonymous pages remained local apart from one. The .03333 R short-step rate rose from about .5 to about 1 step per second. Allow for several hours. Use COMPILE_OFFSET=23 for diagnostics until this job group finishes.

At 1180 s pairFinal’s .04 R/.01 W2 trajectory has turned upward near .431 R. W4 on the same grid is descending past .797 R. All ten running. No phase failure so far. Session in foreground. Finish this batch before starting W1 and W3. Use P13 on the .04 R/.01 mesh as a minimum, then W5–7 in the next group. Check the sector force arrays against frozen E1 and D1 observables. Keep the .01 and .005 spread visible.

2362 s in pairFinal. .04 R/.01 W2 returned with last saved vx=52.749 m/s. W4 on this mesh approaches the turn at .965 R. Nine jobs still running. All maximum absolute energy errors below 8 × 10⁻¹¹ so far. The final comparison will interpolate the exact crossing.

At 4128 s the .04 R W2 pair and its 6 R variant all returned, with final horizontal components 52.75, 52.77 and 52.65 m/s respectively before crossing interpolation. The finer pair are rising. W4 on .04/.01 is rising from a depth near .97 R. No numerical failures in the new batch. All four W4 mesh/step trajectories still need to reach a stop.

6469 s in pairFinal. Five W2 returns including the large domain, plus the first W4 return. W2 last vx range 52.65–52.78, W4 .04/.01 last vx 39.60. All preliminary until interpolation. Four active workers were observed on 81,88,89,90. Rebalanced one busy worker onto a free core (76) inside the same domain using Spread.py active.

8900 s. Lead now says c1 and c2 only for L1. R1 is using other nodes. Do not release 2135579 until R1 has finished. Continuing on c1 only. W2 at .03333/.005 interpolated speed 52.8324, angle 2.47355°, vx 52.7832, vz 2.28015 m/s, depth .42209 R, duration 1.9773 ms. W4 .04/.01 has 39.7086, 4.20602°, 39.6017, 2.91235, .97104 and 3.6243 respectively. Its wider repeat gives 39.5984, 4.31873°, 39.4860, 2.98195, .96526 and 3.6061. Projection energy can be negative, check it and mixing independently. Three W4 runs pending.

11262 s. W4 .04/.005 returned with last vx 39.8153. Both finer trajectories rising. Subsequent launch plan recorded in the extension. Stay on kraken-c1, keep the same domain and launch treatment and use .04 and .03333 at fixed .01. The .005 refinements remain specific to W2/W4.

14780 s. Nine complete returns including W4 .03333/.01, vx 39.5127 before interpolation. W4 .03333/.005 has reached 38.66 R/U and is rising. The latest peak velocity in the fluid in this batch is 3.64 times the launch speed, maximum absolute energy residual < 8 × 10⁻¹⁰.

Latest on.sh instruction supersedes release. Job 2135579 is shared, leave it to expire. Use c1 and c2 only. The last W4 run has reached scaled time 53.79, rising, at depth .1623 R. Staged the archived P13 binary on kraken-c2 (cores 24–47, domain 1). Its replica of checkO rest, moving balance and .03333 oblique produces byte-identical histories. Use the same binary for the next two batches, one pitch per node. Collect the c2 batches to c1 via the archive before reduction.

pairFinal complete. All W2/W4 return. At the finer pitch and shorter step W4 vx=39.4506, vz=3.02592 m/s, speed=39.5665, angle 4.38608°, maximum depth .961037 R, duration 3.50982 ms. B=23.836, L=10.5303 mN s, vs E1 16.5895, 10.8969. Late water load at crossing .143/.116 N. W2 speed exceeds measured by 1.97241 m/s. W4 passes both planned exit bands. Detailed analysis pending all shots. W1 and W3 started as secondFinal on c1 and secondFine on c2. Collect secondFine onto c1 before reducing.

secondFinal complete on c1. W1 coarse speed 57.232, angle 1.0749°, duration 1.872 ms. W3 coarse 47.7364, 3.4358°, 2.585 ms. On c2 W1 also returned and W3 is rising at 31.18 scaled time. Wait for its result before deepFinal and deepFine.

W1 and W3 complete. Their finer-grid speeds are 57.181 and 47.777 m/s with angles 1.108° and 3.418°, both inside the allowances. deepFinal and deepFine launched in that order. Common.py independently integrated E1’s original contact cuts and L1 histories. Of the additional W4 brake 5.294 of 7.247 mN s was delivered after E1 returned to the plane. Need final deep collection then all reductions.

Both original local deep terminals returned 143 while the two remote solvers and their launchers continued normally. Confirmed increasing times and process identities. Monitoring kraken-c1 deepFinal launcher 1206324 solver 1206360 and kraken-c2 deepFine launcher 2513111 solver 2513135 via Finish.py. It checks final histories against the archive and copies them from scratch if the original launcher loses its terminal before copying.

Coarse W5–7 all reached the depth limit descending. The scratch archive for deepFinal was recovered and verified after the original terminal disconnected. Fine W7 also stopped at the limit. The finer W5/6 are still descending. A progress probe on c2 requested the occupied monitor slot and did not run, repeated on a spare slot. Read the S2 comparison and verdict as requested in on.sh. The original pressure operator is an energy source. Retain all scheme 35 results as diagnostic only. S2’s changed operator and release treatment give 53.47 and 42.86 m/s at nominal W2 and W4. No further campaign. Leave the shared job to expire.

All frozen histories complete. DeepFine archive recovered and verified too. An initial chained invocation after collecting deepFine looked for Reduce.py in the project root and stopped before running it. Reissued via Run.sh to use scratch. All 542 attempts, 76 shots, 178 vertical cases, 51 placement series and the two sets of 20 force histories are accounted for. The final 20 frozen trajectories give 14 returns and six depth stops. Both launchers and solvers are gone. No other work is scheduled. The shared OAR job is left to expire by instruction. Results in the work astra directory and /hoyt/keckj/splash-levelset/l1.
