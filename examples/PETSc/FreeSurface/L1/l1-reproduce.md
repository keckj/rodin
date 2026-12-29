# Files and repeat procedure

The code branch is skipping-ball-levelset, based on d367373a8. The frozen plan is at a6cd2321a. The target PhaseEntry is under examples/PETSc/FreeSurface/L1, opt-in when Rodin::Kokkos is available. The archive is /hoyt/keckj/splash-levelset/l1. The input form is one independent problem per line, followed by a newline. Fields are output stem, mode, radius in m, incident speed in m/s, downward angle in degrees, mass in kg (zero prescribes velocity), angular pitch, first radial pitch, minimum outer radius, end time, time step, integer scheme and skin switch. Scale lengths by R, times by R/U. The still mode overrides speed and angle.

On Kraken use an allocated compute node with the project's env.sh, source, third-party dependencies and input files. Run from the work directory through on.sh with NODE set to that node and JOB to the allocation. The driver stages under /tmp/$USER-splash-levelset-$OAR_JOB_ID. A clean build uses Run.sh build followed by Run.sh rebuild with a fresh binary name. Use unique batch names. An example sequence in a new project directory is

    L=src/examples/PETSc/FreeSurface/L1/Run.sh
    ./on.sh "bash $L build"
    ./on.sh "bash $L rebuild New"
    ./on.sh "bash $L group New static still/.12/100/2/35/0/4"
    ./on.sh "bash $L group New moving balance/.12/40/2/35/0/4 tangent/.1/1500/2/35/0/4"
    ./on.sh "bash $L group New oblique early/.03333/80/2/35/0/3 early/.025/{40,80}/2/35/0/3"
    ./on.sh "bash $L group New vertical steep/{.06667,.05}/{100,200,400}/2/35/0/{4,8}"

A group specification is case/pitch/steps/radial-ratio/scheme/skin/outer-radius. For a shot use Δt U/R in the steps field. Group.py sets the physical input for that case. Use the actual archived inputs for exact replay. Every runs/<batch> contains inputs, program, one group file per active NUMA domain, placement samples, log, source snapshot and per-case .csv and .status. The binary named by program is in the archive root. Several numerical changes reused scheme numbers. Reproduce earlier work with its recorded binary or matching snapshot. A malformed scheme in checkL was a launcher error. The new launcher rejects it. For a complete table in the original environment run

    ./on.sh "bash $L python3 Reduce.py"
    ./on.sh "bash $L python3 Late.py"
    ./on.sh "bash $L audit"

The reducers read files in the local scratch directory and check them against the archive in STORE. To process a saved campaign on another compute node copy runs and the three input CSVs into scratch, use the archived Python scripts and set STORE to the archive. Run Audit.py directly with CHECK_AFFINITY unset when the original CPU mask is no longer available. Inputs are E1’s e1-frozen.csv, e1-accuracy-zones.csv and [V4_rigid_R2223.csv at 2334a0e](https://github.com/harrislab-brown/WaterEntrySHO/blob/2334a0effd2a035de13272a1c9b0b82a3102b862/V4_rigid_R2223.csv). The raw experimental record is used in place. The code branch contains derived comparisons.

The group launcher reads the allowed CPU and memory masks at runtime and takes one hardware thread per physical core. It groups by NUMA domain, binds memory and cores before initializing Kokkos, and gives each independent case a host worker. A single case remains serial. The batch monitor samples anonymous page locations and processor numbers from procfs, CPU time divided by elapsed time and CSV bytes per elapsed second. The last column of l1-placement.csv is saved time steps per second over the monitored interval, including startup and polling delays. Peak CPU use and peak page counts can occur at different times. Short batches have few samples. The placement check is for observed CPU locations and anonymous pages.


The later checks use two nodes. Run.sh stage P13 checkO on the second node copied the very same binary to its scratch space. After the replica controls and each completed second-node batch, Run.sh collect <batch> on the first node copied its archive before analysis. The final groups used

    group P13 pairFinal {W2,W4}/{.04,.03333}/{.01,.005}/2/35/0/4 {W2,W4}/.04/.01/2/35/0/6
    group P13 secondFinal {W1,W3}/.04/.01/2/35/0/4
    group P13 secondFine {W1,W3}/.03333/.01/2/35/0/4
    group P13 deepFinal {W5,W6,W7}/.04/.01/2/35/0/4
    group P13 deepFine {W5,W6,W7}/.03333/.01/2/35/0/4

For these comparisons also run the frozen action, then python3 Summary.py, python3 Common.py and python3 Figure.py after Reduce.py and Late.py, before audit. The frozen action takes the two CSV files history and cuts from each original E1 frozen run into scratch. Common.py integrates the pressure cuts independently, checks both impulse components and the area against E1, and intersects the valid time spans. Summary.py checks sector sums and decomposes impulse differences for like events. Figure.py draws the histories and the vertical comparison using the Python standard library. The source snapshot under runs describes the numerical build. Use the final reduction scripts for all tables.

The original domain in kraken-c1 had cores 72–95 in NUMA domain 3. Rebalancing the ten independent trajectories in pairFinal within that domain used the same memory binding and idle cores of other last-level caches (see logs/spread-pairFinal). Later batches spread independent workers across caches from the outset. The second allowed host, kraken-c2, exposed cores 24–47 in domain 1. Three repeated control histories there agreed byte for byte with their kraken-c1 counterparts. Only these two hosts were used for L1. The shared OAR allocation is left to expire in accordance with the final project instruction in on.sh.

The two terminal connections for deepFinal and deepFine ended with status 143. The monitored solver and launcher PIDs were still alive on both nodes, and the saved time counters continued to advance. Finish.py waited for their actual completion, then recovered each complete scratch directory and checked the archived files. All six solver status files report done. These are completed depth stops. The initial incomplete launcher sessions are not additional numerical attempts.

The primary CSV is l1-table.csv. Join auxiliary files on batch and run. Use l1-frozen.csv for the 20 comparisons of the fixed treatment. For like durations use l1-common.csv and l1-common-sectors.csv. Comparisons at each method’s own endpoint are in l1-comparison.csv and l1-sectors.csv. W7’s E1 stop is immersion. Its original summary had no sector rows, so use l1-common-sectors.csv for the independent integration of the cuts. l1-loads.csv also includes the non-shot sectors. l1-steep.csv gives the seven intervals per vertical trial. l1-refinement.csv records second minus first for each single change and l1-attribution.csv splits the impulse differences between duration and mean force. Empty cells mean unavailable or inapplicable.

The audit checks histories and solver status against the archive byte for byte. It checks consistency of saved steps, late means and sector counts. The common-time reduction also tests the original E1 force totals and reported loaded areas. The 51 placement histories include all five frozen groups. Their peak CPU use was within .01 core of the number of active workers at startup. The paired group peaked at 220018 anonymous pages with at most one observed off domain, and completed about 3.44 saved steps per second overall. On the final deep groups the rates were 2.71 and 1.23 saved steps/s on the two nodes. Those counts include different pitches and different trajectories.
