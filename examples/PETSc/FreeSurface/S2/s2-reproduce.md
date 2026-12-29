# Reproducing S2

The S2 branch is skipping-ball-soft. The base is afe813b1f. Use a fresh project reservation and scratch area, with the work wrapper on.sh pointing at a fresh project archive for a replay. Read its allocation notice. Set JOB and NODE to a running job and assigned node before using the following command from the work directory.

    ./on.sh 'bash src/examples/PETSc/FreeSurface/S2/Run.sh ACTION'

Replace ACTION with one line below. The initial build stages the tree and library dependencies under /tmp/$USER-splash-soft-s2-$OAR_JOB_ID. It uses the project CPU stack and the MMG dependency tree specified in Run.sh. Compiler launchers and independent case workers use D1/placement.py to enumerate physical cores in the intersection of allowed CPUs and memory domains. Batch.py groups slots by NUMA domain and reserves one core per entry. Strict memory binding precedes solver initialization. BLAS and OpenMP are serial per case. The placement files sample elapsed time, memory domain, requested and observed CPU, local and remote anonymous pages, CPU fraction and written CSV bytes per second. Totals count observations. Elapsed time in the table includes monitor polling. Case input, command, status, logs and step histories are copied back on exit. A batch name is used once per allocation.

## Original and corrected controls

    build
    rebuild E1
    batch A1 original E1
    batch A2 donor E1
    reduce A1 A2
    rebuild E3
    batch E3 energy E3
    batch T4 step E3
    batch B3 basic E3
    batch R3 release E3
    batch Eoff energy E3 off
    batch Event energy E3 vent
    batch Eon energy E3 on
    rebuild E4
    batch P4 prewet E4 off vent
    batch P4b prewet E4 on bound
    rebuild E5
    batch Q5 probe E5
    crease

The current source switches by method and reproduces the controls without separate compilations per label. E1 was built at b99eb7fbe before the corrected operator. E2 was the intermediate unchecked quotient. It is retained as a binary and by its six invalid diagnostics. Use archived E2 with batch E2 energy E2 to reproduce the rejection. E3 at 4781b2bc0 is the corrected operator. E4 adds stationary prewetting. E5 instruments the old quotient. Q5 checks that instrumentation against E3. On the original campaign f10 built the executables and f12 used stage E3. Use import BATCH on the build node for completed batches from other nodes.

## References and steel

Only proceed after the controlled tests. All release laws receive the same force comparisons. Woff and Wvent passed the energy and release comparisons. L35 is an original-operator replay of L1, scored separately. W2 and W4 resultants are interpolated at the first return of the bottom to the pool level. Energies include the full last step. No steel result enters the choice of release.

    batch Foff references E3 off
    batch Fvent references E3 vent
    batch Fbound references E3 bound
    batch Fon references E3 on
    batch Woff steel E3 off
    batch Wvent steel E3 vent
    batch L35 replay E1 bound

## Deformable balance control and checks

The solid build copies the N4 mesh from the S1 archive. The command field in each case records S2_LAW. The old S1 path is still available with that variable unset. These tests are vertical entries for 3.144 ms at 10 m/s. No Belden launch is implied by a successful control.

    solid S5
    batch S5 solid S5 off vent
    batch S7 paired S5 off vent
    style
    reduce all
    review
    audit final

S6 omitted S2_LAW from the process environment despite writing it in the command file. These four runs used the original solver. Their headers lack the S2 diagnostics and the table marks them invalid. S7 repeats all four settings with the corrected launcher, which derives the command record and the solver environment together.

The review uses the archived S1 S6 fine V2 trace for the overhang counts and requires the original E2 histories to compare the rejected diagnostic. The audit checks the predeclared tests and the exported loss identities. Reduce.py compares all files to the archive and integrates force on the native steps. In the case folders trace.csv uses R, U and ρ. The derived s2-history files use milliseconds from initialization, SI force and power and separate losses in joules. The projection_J column there is cumulative after the gravity split. The similarly named table entry is its endpoint. reported_projection_J records the original whole-step convention, which also omits relative wall work. The dimensionless graph and work fields in the table are signed sums. The gross columns are sums of absolute step terms. loadedAbs is the sum of magnitudes at wall supports. Negative pull sums tensile contributions of the combined traction.

The s2-criteria table gives each comparison and the independent changes when defined. The s2-steel-work table rescales each contribution by its own kinetic energy unit. Subtract the norm column in the pressure identity. The other signed terms add. The net loss fraction uses signed projection plus mixing divided by the work at both impulses including recoil. This uses all steps through the first return. The exit_brake_mNs and exit_lift_mNs fields instead include the interpolated fraction of the last step. The other impulse fields use the full step. Counts of gains use the same scaled 1e−9 allowance across the cases.

Use ./on.sh collect-s2 to retrieve the exported files into astra. After staging the final tables and histories in the source folder use the archive action. It checks case directories, inputs, binaries and exports, saves the affected source, then writes and checks MANIFEST.sha256 under /hoyt/keckj/splash-soft/s2. The archive is a snapshot before releasing the dedicated reservation. A later replay must preserve that snapshot.
