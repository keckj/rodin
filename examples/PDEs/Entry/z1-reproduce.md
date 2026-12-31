# Reproduction and data guide

The branch is skipping-ball-axis. Build the examples AxisEntry and AxisRemesh in examples/PDEs. All study work ran through on.sh using the existing splash-axis allocation. The job number in Run.sh is a guard for the original allocation. A replay on another job needs that job's own scratch root, resource discovery and guard. Do not write into the archived run directories.

The shared archive is /hoyt/keckj/splash-axis/z1. Each runs/<id> has arguments, standard output history, standard error log, return code and elapsed seconds. The executable named by the first part of the id is at archive root. Logs include the binding samples, MMG, both sets of unit checks and the audit. inputs contains the final example and Rodin sources, build settings, placement script, main executables, environment information and reference CSVs. The repository retains intermediate source revisions. SHA256SUMS covers the shared archive except the manifest itself.

Use the saved stage executables for exact replays. AxisEntry changed between stages. In particular the following revisions identify the operators used.

|Stages|Source or change|
|---|---|
|MMG, dipole|77d3fd5da|
|rest, earlyA|c07b39458|
|earlyB, radius, controls, fine, match|db1871538, roundoff outflow|
|diagnose, profile, wider, grade|3a79bb17f, pressure instrumentation|
|attached, signed variants, model, repair, grading|c2851b35d and acc1525f4, gas access and solver safeguards|
|wetcheck, wetbase, wetdiff|da65d18e2 and ddec4623b, superseded attempts|
|wetsurface|ae2bd67bd, wetted solve with a surface row|
|wetfine, wetwide, wetextra|17653d690, same solve with optional extended cylinder and transport control|

A label such as wetfine-611-640-8000-6-wetted-640-0.1 encodes stage, speed followed by free and cylinder flags, angular n, inverse step cap, nominal outer radius, mode, radial n and growth increment. The first radial distance is 1.6 divided by radial n. The ten positional arguments are n, first distance, outer radius, cylinder flag, growth, U, free flag, mode, time cap and end. Use ENTRY_TALL=1 only for tall. Set ENTRY_CONTACT to a fresh directory for contact diagnostics.

Run.sh init copies source, inputs and dependencies to local scratch, configures the native release build and checks the Poisson example. Run.sh make AxisRemesh and Run.sh make AxisEntry build the examples. Run.sh wetbuild uses the same flags and link dependencies for a second executable. The regular entry point with no arguments checks both added masses. The argument steady selects Bernoulli. The unit and wetunit commands also run rest. The campaign scheduler discovers available physical cores per NUMA domain and uses one pinned serial worker per assigned core. It leaves two physical cores for monitoring and reduction. The original phases overlapped only on separate available slots. Use separate clean output directories if launching new batches.

With Z1 pointing at the archive and Q1 at local scratch, Replay.py accepts one or more successful ids. Run it from a bound worker with the same libraries and one thread. It copies the stage binary and arguments to a new temporary directory and compares output byte for byte. For postprocessing, stage runs and r1-ref in scratch and work there with the supplied Python scripts. Run.sh tables executes Early.py, Reduce.py, Score.py and Contact.py. Run.sh verify executes Audit.py --complete, Compare.py, Report.py and CheckStep.py. Archive.py --verify checks every saved raw file against the original local copy and reads back the manifest. The archived tables and logs can be inspected without rebuilding.

## Reading the tables

* [z1-table.csv](z1-table.csv) gives every attempt, including stops. Filter on accepted=1. The narrower ledgerPass field alone can also be true on a prefix or a discarded method. Blank bins have incomplete coverage. Early runs end at .2. The table integrates impulse with the exact overlap of each step. The peak is the maximum average across any .05-wide window.
* [z1-scores.csv](z1-scores.csv) gives references, refinement histories at cap .00025, the finest values at .000125, point decisions and two uncertainty estimates. Signed resolution changes are finest minus neighbour. Grading is the .05 growth result minus .10 at n=320. Each comparator has its own row for each quantity.
* [z1-controls.csv](z1-controls.csv) gives changed minus base at n=320, cap .00025. The named angular and normal controls coarsen that coordinate alone. [z1-law.csv](z1-law.csv) has attached minus released in L1…L5 and wetted minus released in wettedL1…wettedL5. [z1-clock.csv](z1-clock.csv) contains separate reintegrations of the measurement.
* [z1-angles.csv](z1-angles.csv) collects the two late bins, with available angular and pressure measures. [z1-contact.csv](z1-contact.csv) gives the binding areas and ranges. Volume columns sum the empty capacity over active steps. Only for full supports does this measure repeated new openings. [z1-wall.csv](z1-wall.csv) gives 5° wall profiles. Raw individual profiles and time histories stay in the archive.
* [z1-work.csv](z1-work.csv) compares work inferred from the rigid records to computed work and numerical losses. Impulses labelled Ns are dimensional. Other budgets use the scales in [z1-methods.md](z1-methods.md).
