# Reproducing the sharp entry calculation

## Locations and inputs

Branch `skipping-ball-axis` of the Rodin fork, directory `examples/PDEs/SharpEntry`, starting from 85efbffff. The shared Z2 directory is `/hoyt/keckj/splash-axis/z2`. On kraken-c10 the transient directory is `/tmp/keckj-splash-axis-2137241/z2`. The workspace copies of the report and tables are under `~/Documents/rodin-splash-axis-work/astra`. The file names below are relative to the shared directory.

* `inputs/` holds the brief, launch wrapper, worker placement script, solver sources, compiler and link settings, executable, Rodin tensors, check output and original R1 CSVs. The CSVs used for scoring are V4_rigid_R2223, V6_rigid_R2223 and shiffman_corrected_dmdx. The data source is [WaterEntrySHO at revision 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/tree/2334a0effd2a035de13272a1c9b0b82a3102b862).
* `deps/` holds the Triangle wheel and formatting tools. The node used Python 3.13.5, NumPy 2.2.4, SciPy 1.15.3, Triangle 20250106 and GCC 14.2.0. The Python mesh generator and sparse solver work with quadratic element integrals supplied by Rodin. The stand-alone pressure and motion code is in Flow.py.
* `runs/PHASE/src/` freezes the source for each batch. Each sibling case directory stores its argument list, exit code, elapsed seconds, standard error, full-step CSV history, periodic curve checkpoints and a final checkpoint if successful. The history includes cumulative midpoint quadratures. Only accepted histories contribute to reported comparisons. Development CSVs, placement samples and audit results are in `logs/`. The available pilot snapshots are in `inputs/pilots/`.
* `out/` holds the reports, figures and tables. `SHA256SUMS` covers every regular file in the shared Z2 tree except the manifest itself. The wider Rodin checkout used to stage source is also recoverable from Git.

The job-specific on.sh switches `--z2-sync`, `--z2-code`, `--z2` and `--z2-get` stage source, refresh the example, run a command and retrieve outputs. Only the plain `--z2` command is needed to read the completed archive. The default Z1 path and the explicit release guard remain separate. From the work directory while the designated allocation is running, a read-only content check is

    ./on.sh --z2 'sha256sum --quiet -c SHA256SUMS'

## Execution environment

The wrapper checks OAR state, job and hostname, then runs the command through OAR_JOB_ID and oarsh. Run.sh checks the same allocation and sets Z2, Q1 and Q2. Its init and build cases used the existing node-local Rodin build and AxisEntry target flags. Element.cpp replaces the two Entry object files for linking. The generated Element.txt is the numerical input to Meridian.py. It matches the archived Reference.txt byte for byte. The original CMake flags and paths in inputs are machine-specific. Reusing the element file allows checking the simulations without relinking.

The serial worker pool is formed from the intersection of allowed memory domains and physical cores in the task affinity mask. One logical CPU per physical core is retained and slots alternate among domains. Two slots were left for checks and compilation. Each solver is bound to CPU and memory before importing the numerical libraries and allocating its own mesh. There are no concurrent arithmetic threads within a worker. For this job CPUs 144–167 were on node 6 and 168–191 on node 7. The placement logs give 2,206 and 1,816 samples with no observed CPU mismatches. Repeated counts of anonymous pages on the local domain versus elsewhere were 25,442,570 versus 178,402 and 20,916,849 versus 164,997. Median CPU utilization was .9991 and .9985, with median early rates 39.83 and 40.52 steps/s. The suffix rate recorded while running includes the prefix step offset. Audit.py subtracts that offset when reporting suffix throughput by phase.

## Reconstruction in a separate scratch copy

Use the approved compute allocation and a **fresh** bound scratch directory. Keep the sealed tree read-only. Below, archive denotes the shared directory, scratch a fresh working directory on the node. Run the following inside a single bound worker with Python and SciPy as above. The init and batch paths in Run.sh are tied to the original environment. These commands illustrate the independent replay path using its saved inputs.

    export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export Z2="$scratch" Q2="$scratch" Q1="$scratch" PYTHONPATH="$scratch"
    cd "$scratch"
    mkdir -p r1-ref out
    cp -a "$archive"/{runs,logs} .
    cp -a "$archive"/examples/PDEs/SharpEntry code
    cp "$archive"/inputs/*.csv r1-ref/
    cp "$archive"/inputs/{Element.txt,Reference.txt,placement.py} .
    python3 -m zipfile -e "$archive"/deps/triangle*.whl .
    python3 -B code/Check.py >unit-again.txt
    cmp logs/unit5.txt unit-again.txt
    for task in Reduce Score Diagnostics Audit Figures Published
    do
        python3 -B "code/$task.py" >"check-$task.txt" || exit 1
    done
    for table in out/z2-*.csv out/z2-*.svg
    do
        cmp "$table" "$archive/$table" || exit 1
    done

Checkpoints are Python pickles. Only use the verified run artifacts. For an individual complete trajectory, integrate a fresh prefix with the archived prefix arguments, then continue with the suffix arguments. For example, inside the bound scratch copy above

    a=runs/prefix/prefix-61-0.025
    b=runs/retryA/retryA-61-0.025-released
    SNAP="$PWD/new" python3 -B code/Flow.py $(cat "$a/args") >prefix.csv
    RESUME="$PWD/new-end" python3 -B code/Flow.py $(cat "$b/args") >suffix.csv
    cmp "$b/history.csv" suffix.csv

The early snapshots used fewer diagnostic columns. Trace.py starts from the first checkpoint of each accepted run, compares every originally stored field, and examines every midpoint and pressure solve. Launch `python3 -Bu code/Trace.py` from the allocation's full allowed mask in the scratch copy so that it can discover and bind workers. With the full check complete, compare out/z2-stages.csv to the archive. For a restart, TRACE_LOG may point to a prior trace log from the same data and code to reuse already completed rows. Verify.sh is the original job-specific check of the Rodin tensor, diagnostics, ordinary tables and three direct replays. Both checking scripts write output and belong in scratch when repeating the checks.

## Case names and exclusions

Motion codes 60, 61 and 41 denote prescribed 6, free 6 and free 4 m/s. Suffixes sphere and cylinder mean attached, released applies to both. The common prefix ends at τ=.2. A restart takes its initial state and integration counters from the matching prefix. Reduce.py checks continuity, removes the duplicated time and uses the full clock from initial contact.

|Phase|Arguments or tags|Use|
|:--|:--|:--|
|prefix|.04, .032, .025, time, wide, cut, start, small, tiny, half|Shared early trajectories|
|extra|fine, slow|Additional .020 pitch and .025 half displacement and cap|
|radiusA|0.04 0.032 0.025|Attached mesh series, original panel-only release excluded|
|radiusB|time wide cut|Attached controls at .025|
|retryA|0.04 0.032 0.025 time wide cut|Released mesh series and controls|
|radiusC|start small tiny half|Halved start at .025, starts .002 and .001 at .04, half displacement and cap at .04|
|radiusD|fine slow|Continuations from extra|
|radiusE|0.025|Late trim change only|
|radiusF, G, H|0.025|Transition depth .20, .30, .35|
|retryB|0.025|Three thickness release patch|
|retryC|0.04 0.032 0.025|Projection of the dry trace onto or outside the solid|

Each phase was launched with Run.sh batch, phase and tags as in Batch.py. Tags for prefix and extra are generated internally. The numerical settings in each args file and phase source take precedence over defaults in later versions. The common case uses h=.025, start .005, width 6, cap .002 and step multiplier .58. Time halves the cap only, wide sets radius and depth 9, cut changes both retained length and later trim limits. See the [chronological method choices](z2-plan.md).

Of 235 entries in [the table](z2-table.csv), 22 were exploratory pilot logs and 12 were early development cases. Nine original release attempts in radiusA used a superseded three-panel rule, with six lost faces. Exclude all nine even when the coarse trajectory completed. The extra coarse free 6 half-step sphere folded at τ=.990685. All three radiusF releases lost the inner face near .245. Their missing scores remain blank. This leaves 36 accepted common prefixes and 152 complete trajectories. No eligible completed trajectory failed the declared gates. For a rejected or superseded case inspect its status, log and source before interpreting any partial diagnostic.
