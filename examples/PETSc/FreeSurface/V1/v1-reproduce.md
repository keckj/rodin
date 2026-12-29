# Replay and audit

Branch skipping-ball-audit, base ad1dac76b. Use the site wrapper in the audit work folder, a current OAR allocation and an assigned compute node. Never delete the shared allocation. The driver uses /tmp/$USER-splash-audit-$OAR_JOB_ID on that node and archives under /hoyt/keckj/splash-audit/v1. Preserve the existing archive. For a fresh campaign use a separate archive root and fresh batch names. All builds, controls, comparisons and reductions ran on compute nodes.

[The reference repository](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862) supplies V4_rigid_R2223.csv, V6_rigid_R2223.csv and shiffman_corrected_dmdx.csv in cluster/ alongside the site environment and e1-frozen.csv, e1-accuracy-zones.csv. The environment also uses the existing site third-party cache. The history index uses a read-only copy of L1's archived table. Use the preserved [history](v1-history.csv) for the selection audit because L1 may update its table.

Set L=src/examples/PETSc/FreeSurface/L1/Run.sh in the work shell. The commands below give the numerical inputs for an equivalent serial sequence of batches, with each batch internally parallel. Run build and rebuild on the first node, stage the archived binary on the second. Use the final instrumented Audit2, never Audit1. To repeat only the data reduction use the archived inputs and histories. The scripts use the group specification case/pitch/steps-or-increment/radial-ratio/scheme/skin/minimum-radius.

    ./on.sh "bash $L build"
    ./on.sh "bash $L rebuild Audit2"
    ./on.sh "bash $L group Audit2 check still/.12/100/2/35/0/4 balance/.12/40/2/35/0/4 early/.025/80/2/35/0/3"
    NODE=kraken-c11 ./on.sh "bash $L stage Audit2"
    NODE=kraken-c11 ./on.sh "bash $L python3 History.py"
    NODE=kraken-c11 ./on.sh "bash $L group Audit2 holdout {drop6,fixed6}/{.05/400,.05/200,.06667/400}/2/35/0/8 {drop6,fixed6}/.05/400/2/35/0/4 tangent/.04/3000/2/35/0/4 steep/.05/400/2/35/0/8"
    ./on.sh "bash $L group Audit2 walls {W4,W2}/.04/.01/2/{35/0/8,35/0/4,36/0/4,37/0/4,38/0/4,39/0/4,40/0/4,41/0/4,42/0/4,43/0/4}"
    NODE=kraken-c11 ./on.sh "bash $L group Audit2 alternatives {W4,W2}/.04/.01/2/{23/0,35/1,31/0,33/0,22/0,28/0}/4"
    ./on.sh "bash $L group Audit2 transfer miloh/{.05/400,.05/200,.06667/400}/2/35/0/8 miloh/.05/400/2/35/0/4 steep/.04/100/2/{35/0,23/0,31/0,35/1,36/0,39/0,40/0}/4 steep/.04/100/2/35/0/8"
    NODE=kraken-c11 ./on.sh "bash $L group Audit2 refine steep/.04/{200,400}/2/35/0/4 steep/.03333/{100,200,400}/2/35/0/4 steep/.04/400/2/35/0/8 earlyDt/{.04,.03333}/{.01,.005}/2/35/0/4"

Run the following two loops inside on.sh using the same L path in the remote shell, or use the exact corresponding archived inputs. In Group.py a shot step or earlyDt is Δt U/R. Other step fields are counts. early uses the short angular patch. The prescribed 60° run spans 2/√3 units of time. For an exact archived replay the first field of each inputs line is the output stem. The remaining fields in order are mode, radius, speed, angle, mass, pitch, radial pitch, minimum radius, duration, step, scheme and skin switch.

    for test in early/.025/80/2 early/.025/40/2 early/.03333/80/2 early/.04/80/2 steep/.05/400/2 steep/.06667/400/2 steep/.05/200/2; do case "$test" in early/.04*|steep*) box=4;; *) box=3;; esac; bash src/examples/PETSc/FreeSurface/L1/Run.sh group Audit2 "ref-${test//\//-}" "$test"/{35/0,36/0,37/0,38/0,39/0,40/0,41/0,42/0,43/0,23/0,35/1,31/0,33/0,22/0,28/0}/"$box" || exit; done
    for test in steep/.05/400/2 steep/.06667/400/2 steep/.05/200/2; do bash src/examples/PETSc/FreeSurface/L1/Run.sh group Audit2 "wide-${test//\//-}" "$test"/{35/0,23/0,31/0,35/1,38/0,43/0}/8 || exit; done

## Placement and postprocessing

In the actual concurrent run c10 had 24 physical cores in each of two accessible domains and c11 had one accessible domain of 24. Group.py reads placement.slots(), stripes by domain, then orders each domain's physical cores round-robin across caches. TEAM_OFFSET skips that many positions per domain. The ten workers per c10 domain for walls started at 0. The nominal trials started at 10 and finished before the wide trials at 10 and transfer at 13. The c11 alternatives took 12 slots and holdout then refine started at 12. One worker per case. The binding commands enforce CPU and memory placement before Kokkos. For a fresh mask recompute slots and size batches accordingly. Use separate free cores for active monitoring. Preview.py reads complete nominal cases, and Progress.py reads complete lines from live histories.

Once complete, replay the following from the work folder. Verify.py compares local files to the archive and independently replays the body update and step identities. Summary.py stages the archived batches locally before combining them. Audit1 smoke is retained in the table for provenance only. Do not mix the first header with the instrumented one.

    ./on.sh "bash $L python3 Verify.py walls"
    NODE=kraken-c11 ./on.sh "bash $L python3 Verify.py alternatives"
    ./on.sh "bash $L python3 Summary.py archive"
    ./on.sh "bash $L python3 Gates.py"
    ./on.sh "bash $L python3 Verify.py final"

[Full table](v1-table.csv) contains every attempt. [Shot rows](v1-shots.csv) use the same schema with reference-only columns omitted. For a failure all endpoint integrals refer to the saved prefix. A blank comparison means unscored. In [gates](v1-gates.csv), pass_3 is the short oblique test, pass_4 and pass_8 refer to the two vertical widths, all with pitch and time comparisons. levels_early_04 uses the original 80 short steps at shot pitch. levels_steep_04 uses shot pitch and step. See earlyDt for the short test at shot time increments. The suffixes dh and dt are signed final-minus-coarser changes. [Independent force](v1-force.csv) reports separate reference, error and refinement bands. Raw force columns are step impulses. Energy columns use the complete final step. [Equations](v1-equations.md) defines the diagnostics.

## Wall switches

|Switch|Difference from frozen 35|
|---|---|
|36|Both pressure and combined traction at wall ≥ ambient. Interior may sustain suction.|
|37|Same with nonnegative gauge pressure everywhere.|
|38|Allow 101325 Pa deficit instead of 99000 Pa, including interior.|
|39|Require full support after each transport.|
|40|Skip film projection entirely. Saturation pressure still acts.|
|41|Disallow negative film correction itself. Pressure stage may still pull.|
|42|No spread into neighbours. Previous attachment may persist.|
|43|Extend angular edges to at least 3.2 instead of 2.4.|

The historical switches 22, 23, 28, 31 and 33 retain their original definitions in the audit copy of P13. The shear variant is 35 with skin 1. See [selection](v1-selection.md) for the earlier binaries. The comparison with 40 measures changed trajectories as well as deleted impulses. Percentages direct_pct and brake_removed_pct have distinct meanings.

## Supplemental measured-velocity transfer

After wide and transfer finished, the following batch ran on c10 with TEAM_OFFSET=10. Run the second command after the combined reduction. Display.py prints the checks in the force report, and Display.py shots prints the dimensional shot rows.

    ./on.sh "bash $L group Audit2 refine6 drop6/{.04,.03333}/{100,200,400}/2/35/0/4 drop6/.04/{100,400}/2/35/0/8"
    ./on.sh "bash $L python3 Transfer.py"

## Interval diagnostics

After Summary.py archive, run the following to obtain [the split at deepest penetration and paired time comparisons](v1-phases.csv).

    ./on.sh "bash $L python3 Phases.py"

The down and up rows sum to the interpolated shot. The overlap row is an independent integration to the earlier return of the variant and nominal frozen result. Common and tail differences are variant minus frozen. For each of the two pressure minima, low_ms counts intervals at or below 2325 Pa absolute and suction_ms counts intervals below 101325 Pa. A 1e-5 Pa tolerance excludes floating point noise. Intervals use the same last-step proration as impulse. See [the ledger](v1-ledger.md).

[Placement](v1-placement.csv) retains startup and shutdown observations in the raw maxima. The team columns select records with the requested number of threads. Very short tests may have only startup data. Anonymous page counts are from /proc/PID/numa_maps. Peak CPU equivalents are the maximum observed cumulative CPU time divided by time since launch. Aggregate steps per second divide each group's step count by its longest case time. The [checks](v1-checks.csv) contain one row per instrumented trajectory. A batch name together with a run name identifies a row.

## Review of completed S2 work

With the V1 walls batch staged in the node's scratch runs directory, run the following. The check reads from the separate S2 archive, verifies its inputs and histories and integrates them in V1 scratch. This is postprocessing only.

    ./on.sh "bash $L python3 CheckS2.py"

[Derivation and findings](v1-s2.md) · [reintegrated steel results](v1-s2.csv).
