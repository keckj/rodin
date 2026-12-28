# Reproducing D1

The inputs and scoring rules are in the dated plan. The case numbers are Table 1 of [Lyu, Yun and Wei](https://html.rhhz.net/jmsa/html/20210410.htm). Dry observations come from [Hurd et al., Fig. 12b](https://arxiv.org/pdf/1704.01540#page=18). No paper is part of the code. The marker reader requires the public preprint PDF and PyMuPDF. Its quadrilateral and axis checks refer to that version.

## Resources and files

I used the D1 workspace launcher on Kraken. The example directory is `examples/PETSc/FreeSurface`. This campaign's `D1/Run.sh` recognizes the assigned host and job pairs and uses the workspace's `env.sh` and installed dependencies. I read the suction build recipe, copied the available third-party source tree from the read-only contact dependency tree and compiled in private node-local directories. CMake used g++ in Release mode with native instructions. Each serial trajectory and compiler starts under strict memory binding and CPU affinity. Available memory nodes, CPUs and physical thread siblings are detected at runtime. Slots rotate over the allowed domains. The shared job excludes physical cores pinned by other work. Per-core file locks remain open in child processes. Each run has its own output directory.

* Job 2134948 on kraken-c58 exposed CPUs 0–95 across four NUMA domains. The W1 mesh checks on kraken-c4 used 168–191, domain 7 of the same job.
* Shared job 2134940 on kraken-c1 exposed 24–191 across domains 1–7. The launcher excluded seven occupied cores when preparing the first build.
* Archives live in `/hoyt/keckj/splash-datasets/d1`. Build logs and binaries are under each hostname. In `runs/<run>`, use `command`, `host`, `history.csv`, `placement.jsonl`, `log` and `code`. The placement sampler records actual CPU, anonymous pages by domain, CPU time fraction and simulated seconds per wall second. Samples at different times can count the same page more than once. Some early custom monitors displayed step count as simulated seconds. Reduction uses the step duration for those rates. Trajectories always record physical time in seconds.
* A zero status indicates normal termination, including a domain limit. Status 1 denotes solver rejection. Status −15 denotes a deliberately retired prefix. For a few disconnected monitors the trajectory was recovered on the compute node using the recorded PID and working directory. The status `recovered` retains that distinction. Only complete histories are scored. A failed extra frame can preserve a measured numerical crossing. Check `complete_frame` and `observed_after_crossing_us` before using it.

Example commands for these allocations, from the datasets work directory, follow. A new allocation needs the corresponding host and job in the launcher and driver. Use a fresh archive to repeat a completed series. The driver skips an existing result with the same name. The complete grid series can be divided between nodes using `LYU_CASES`. Build on every node used. W1–4 have priority over the threshold cases. Each command runs on the compute node.

```bash
R="bash src/examples/PETSc/FreeSurface/D1/Run.sh"
./on.sh "$R build"
./on.sh "$R control"
./on.sh "$R compare control"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers LYU_CASES=1234 && $R survey"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers LYU_CASES=1234 && $R refine"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers && $R shear"
./on.sh "$R walls"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers LYU_CASES=567 && $R survey"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers LYU_CASES=567 && $R refine"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers LYU_CASES=567 && $R shear"
./on.sh "LYU_CASES=567 $R walls"
./on.sh "export LYU_MODE=layers LYU_SERIES=layers && $R quarter"
JOB=2134940 ./on.sh "$R build"
JOB=2134940 ./on.sh "$R dry"
./on.sh "$R report"
```

The `report` step uses `d1/fig12.csv`, generated on the node by `D1/Fig12.py <public-PDF> <output>`. The original command lines live with the individual histories, including the additional W1 pitches and deeper W7 checks. Parameter order for the Lyu executable is speed, angle, horizontal pitch, vertical pitch, fine layer thickness, downstream reach, boundary offset, step and end in µs, signed spin ratio, shear coefficient and mesh treatment. Lengths are in ball radii. Use the same physical arguments for any comparison. The unmodified dry calculation is described in the separate plate report.

The `custom` batch takes a name and a command separated by colons. These two examples repeat the additional W1 grid and the longest W7 descent. A rejected calculation returns a nonzero status after archiving its last accepted state.

```bash
./on.sh "$R custom W1-middle-t0:PETSc_Lyu:58.58:1.04:.075:.025:.125:240:3:1.5:50000:0:0:layers W1-middle-t1:PETSc_Lyu:58.58:1.04:.075:.025:.125:240:3:.75:50000:0:0:layers"
./on.sh "$R custom W7-wide-t2:PETSc_Lyu:56.78:10.23:.1875:.09375:.75:240:4.5:.75:50000:0:0:layers"
```

### Reading the report files

The report writes two observation tables. `d1-observations.csv` holds the steel inputs, measured exits and momentum changes inferred from those endpoints. `d1-fig12.csv` holds the dry square markers. `d1-width.csv` compares the first 50 ms of those widths to three dry meshes, with each clock aligned at maximum spread.

In `d1-table.csv`, use the exact form `W{shot}-m{mesh}-t{step}-s0-f0-b3-l240-layers` for the steel reference runs. Mesh 0 is coarse and 1 is fine. Step 0 is the larger step, 1 is half and 2 is a quarter. W5–7 alone have the quarter step. The remaining fields in the name give spin, shear cap, distance to the boundary, downstream reach and mesh treatment. Earlier solver trials and deliberate stops remain in the file. The event, process status and frame columns identify the usable exits. Some early interrupted trials lack a host or a placement sample. A blank numeric field means unavailable. All impulses are in N s in the files. A positive `vx_error_m_s` means too little braking.

`d1-refinement.csv` includes only groups of four exits followed for a full extra frame. The `planned` rows use the two original grids and time steps. The other rows distinguish the W1 intermediate grid and the smaller time steps on W5 and W6. `d1-prefixes.csv` compares solver versions only over their common time interval. `d1-reactions.csv` checks the integrated impulse up to the interpolated crossing for the Layers and fixed-wall exits. The two SVGs are drawn from the report tables.

## Water calculation

The sphere has uniform solid inertia, mass 1.397 g and radius 3.5 mm. The inherited reference density and shear modulus only set numerical units. The fitted P1 velocity and pressure mesh covers half the tank by reflection. It includes gravity, explicit viscosity and surface tension, pressure stabilization, a swept unilateral normal contact and donor transfer. Air, a wetting law and tensile contact forces are absent. Time zero is first touch. Contact checks sample four stations. The violating cut criterion is 10⁻⁴ h, the linearized projected gap limit 10⁻⁵ h, and the post-transport geometric gap limit 10⁻³ h. Pressure and mass-flux graph solves use relative tolerance 10⁻¹⁰. The nodal continuity check is 10⁻¹⁰ in scaled mass units. The mass and horizontal moment tolerance is 5 × 10⁻¹² in scaled units. The height constraint is off under contact. Crest rounding, the donor scheme and zero mesh jitter are retained.

The original full strips were 6 R from lateral boundaries, with a 10 R check attempted. The initial joint pressure iteration stalled in several launches. A local derivative on adjacent pressure nodes replaced it. Ring and later versions add a further graph ring and warm-start conjugate gradients. Projected coordinate descent uses up to 20,000 inner sweeps to half the gap allowance, then up to 72 corrections with the full-domain pressure response. A fresh global gap check gates acceptance. Short dense controls and stationary prefixes check this replacement and the early translating-box paths separately. These comparisons do not verify full-length stationary exits.

The moving grid travels by whole pitches, retaining the overlap and introducing still water ahead. The x half-width rounds up to whole pitches. The nominal transverse and floor distances are 3 R with a 4.5 R check. This is a much smaller computational region than the tank. The downstream limit is 239 R of centre travel. At the bottom the solver stops with one more radius of clearance below the sphere. The upper time limit is 50 ms. Water exported or introduced during shifts changes the enclosed mass and momentum. Each shift records those changes in `window.csv`. The control volume is open. Ball reaction closure alone cannot establish conservation of the whole water path.

### Mesh changes and failed attempts

* The initial translating grid (`Moving`) could lose its column numbering on an MMG change. The narrow W1 lateral band also failed the initial moment solve on the fine grid. `Wide` restored 1.2 R of uniform lateral mesh for W1. `Columns` keeps the column connectivity after local shape relaxation and backtracking. It logs the cells that would have triggered MMG. All new moving grids retain the determinant, intersection, mass and gap tests. The stationary solver keeps MMG.
* The original transfer attenuates displacement and velocity by the ratio of a quadratic envelope at successive column positions, from zero at the trailing wall to one 1.5 R in from that wall. Large vertex drift could bring this region into the contact footprint. `Guard` adds a signed-volume repair there. At most 64 sweeps act only inside the layer, outside the rear 1 + h clearance from the centre along x. Below 5% of the initial determinant, a gradient correction aims at 10%, limited to h/8 per correction. Every inversion still stops the calculation.
* `Ale` relaxed tangential drift toward the reference surface columns over one pitch of travel. `Outlet` adds the repair and a cubic envelope 3s² − 2s³, where s is the fractional distance out of the trailing layer. The surface change alone still let interior points drift. These cases are numerical diagnostics.
* `Layers` also initializes the six harmonic smoothing sweeps by relaxing interior displacement to the vertically rescaled column, with the floor fixed. The surface normal speed follows the water. This is the comparison series because the artificial trailing layer can then stay clear of contact. The choice was based on geometry. Clearance is recorded before each shift as the distance in x from the centre to the nearest point to be attenuated. Check the minimum, the wider box and both refinements. `PETSc_Lyu` on c4 used the same revision. The alternative `walls` fixes all velocity components on the outer lateral face and floor, including after momentum redistribution. The symmetry plane and x end conditions are unchanged. This tests an extreme boundary treatment at the truncated walls.
* The comparison series uses the predeclared h, vertical pitch and time steps. W1 has an additional intermediate 0.075 R horizontal and 0.025 R vertical pair at both steps. W5 and W6 have an additional 1.5 R fine vertical zone at both pitches and both original steps. After rejection of the larger step on the original fine W5 and W6 grids, I also ran W5–7 at 0.75 µs on both grids, retaining the original domain and tolerance tests. W7 also has 2.25 R of fine vertical layers at 4.5 R clearance and 3.75 R at 6 R for the smaller step. These extend resolution below the original 0.75 R fine region. I also kept the original W7 layer and moved the boundary to 4.5 R with 1.5 and 0.75 µs, and to 6 R with 1.5 µs. No material parameter was fitted.

### Scoring

The sphere boundary uses slip for the primary tests. In the shear series the pointwise tangential impulse after transfer is capped at 0.06 times the compressive impulse and at the amount that removes local slip without reversing it. The opposite impulse is passed to the water. Angular speed changes with torque about y. Positive spin denotes forward roll. This split step is a bound on a missing input. The launch ratios −1, 0, +1 are stress tests.

At the first upward crossing of the bottom through z = 0, linearly interpolate velocity, time and reactions. Run at least one further 0.10 ms frame where possible. Record positive brake m(vx,in − vx,out) and lift m(vz,out − vz,in + gt). The inferred experimental vertical change excludes gravity unless duration is available. To check the calculation, sum the logged normal reactions on each cut of each half-domain step, double them by reflection, include only the appropriate fraction of the crossing step and add shear. Compare the sum to momentum change. Form the refinement envelope from the four combinations of mesh and step. Report the largest grid change at fixed step and the largest step change at fixed grid. For the common braking test require the fine, smaller-step horizontal error to exceed the speed allowance plus the total horizontal spread over the four combinations.
