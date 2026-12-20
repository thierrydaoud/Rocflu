# Rocflu regression tests

Small cases (a few hundred cells, 1–40 particles) that run in seconds each. Every
case is compared against a stored golden, and most cases also have physics checks
that judge whether the result is correct, not just unchanged.

This suite tests the coupled code end to end: grid, pre-processing, the Rocflu solver
and ppiclF together, on 1, 2 and 4 MPI ranks. It replaces ppiclF's own unit tests
(`libpicl/unit_tests`, `short_tests` and the `#ifdef TEST` code), which were removed
in 3c41db2.

There are two kinds of test:
- **Golden comparison.** The final gas and particle state must match the one stored
  in `goldens/<case>/golden.json`. This catches any change in results, intended or not.
- **Physics checks.** Conservation, exact interpolation, restitution and so on, tested
  against the physics rather than against an older run. They stay meaningful when a fix
  changes every golden on purpose.

Particle fields are read by name (`vp_x`, `rho_g`, `dp`, ...; see
`libpicl/user_files/ppiclf_user_OutputFields.f`). The template input
`templates/rectshktb.inp` turns on `PARTICLE_WRT`, `GAS_WRT` and `GRADGAS_WRT`, because the
goldens and checks use the particle temperature, spin, density and volume and the gas
values at the particles; keep them on. Gas gradients are written only when a model that is
on needs them (`ppiclf_user_Layout`), so cases without pressure-gradient, added-mass,
viscous-unsteady or rotational-collision models have no `dpdx_g` and similar fields. A
field that is in a golden but no longer written fails the comparison.

The 76 cases fall into six groups: [shock tube](#shock-tube-cases) (force models,
one- and two-way coupling), [box](#box-cases) (conservation, interpolation, projection,
collisions, walls), [gas only](#gas-only-cases) (the flow solver without particles),
[2D](#2d-cases) (`DIMENS 2`), [sector](#sector-cases) (rotational periodicity) and
[stop](#stop-cases) (runs that must stop: particles outside the domain).
One [Unit test](#unit-test) runs with them.

## Running

### 1. build

Build the code in the tree you want to test: `./rocflu.sh build` (see
[Getting Started](../docs/GettingStarted.md)). The suite runs the executables `rflumap`,
`rflupart`, `rfluinit` and `rflump` from `build/bin` (the last configuration built), or
from the directory given with `--exe`. `./rocflu.sh test [options]` runs
`./run_tests.py run` with the modules loaded and passes the options on.

### 2. run

From this directory:

```bash
source ../rocflu.sh load                   # the machine's modules (see Machines)
./run_tests.py list                        # show cases
./run_tests.py run                         # all cases, compare to goldens (~40 s)
./run_tests.py run -o shocktube/two-way    # cases whose name contains a pattern
./run_tests.py run -o walls np1            # several patterns: any of them
./run_tests.py run --exe /path/to/tree     # test executables from another tree
./run_tests.py run -j 21                   # cases run at the same time (default 8)
./run_tests.py run --keep                  # keep run directories of passing cases
```

Load the modules in the same shell. Without them every case fails with a `GLIBCXX`
error.

Pre-processing (`rflumap`, `rflupart`, `rfluinit`) runs serially where you launch the
script. The solver runs through `srun`:
- From a login node, each case is its own short job (`-A bala1s -p hpg-dev`). Override
  with `--account`/`--partition` or `ROCPICL_TEST_ACCOUNT`/`ROCPICL_TEST_PARTITION`.
  `srun` uses `--mpi=pmix`; `--srun-mpi` or `ROCPICL_TEST_SRUN_MPI` changes it.
  `./rocflu.sh test` sets all three from the machine profile (on Dane: `-A ufl -p pdebug`,
  `--mpi=pmi2`; `./rocflu.sh test --machine M` uses another profile; see
  [Machines](../docs/GettingStarted.md#machines)). `./run_tests.py`
  run directly keeps the HiPerGator defaults above: on Dane add
  `--account ufl --partition pdebug --srun-mpi pmi2`, or use `./rocflu.sh test`.
  `-j 21` runs the whole suite in about 40 s when the partition is free.
- Inside an allocation (`salloc`), cases run as job steps.
- `--local-ranks N` runs cases with at most N ranks with `mpirun --bind-to none` where
  you launch the script (e.g. `-j 4 --local-ranks 4` on a login node, at most 16 cores;
  the whole suite takes ~5 min). Without `--bind-to none`, concurrent cases all pin
  to the first cores and run ~10x slower.

Each case's input file goes through the case validator
(`utilities/scripts/case_validator.py`, see docs/Running.md) before it runs; a case
it rejects fails with the validator's messages. The validator has its own tests,
which need no cluster: `python3 tests/test_case_validator.py`.

A case whose solver run fails is set up again and retried once; `srun` on a shared
partition can fail when the Slurm controller is unresponsive. The retry and any Slurm
messages are shown next to the case.

### 3. read the result

The script prints one line per case, a total (e.g. `43 PASS`) and a closing line
(`✔ All 43 cases passed in 29 s`, or `✗ 2 of 43 cases failed`). On a terminal the statuses
are coloured (PASS green, FAIL red, XFAIL yellow, XPASS cyan); `NO_COLOR=1` turns that off. See [Results](#results)
for what each status means.

Run directories go to `_work/runs/<case>` (git-ignored). They are deleted for cases
that pass, unless you pass `--keep`. A failed case keeps its directory, with the
input files and one log per step: `mesh.log`, `rflumap.log`, `rflupart.log`,
`rfluinit.log`, `rflump.log`. A golden mismatch names the worst particle or cell and
its value against the golden.

### 4. after changing the code

- **Results should not change** (a clean-up, a speed-up): run the suite. It must pass
  as it is.
- **Results change on purpose** (a fix): the goldens of the affected cases have to be
  rewritten. Do it from a clean build of a committed tree, so each golden records which
  commit produced it:
  1. Commit the fix.
  2. Do a clean build of that commit, ideally in a separate worktree, so the binaries
     cannot come from uncommitted edits.
  3. `./run_tests.py run --generate --exe <tree>`. A golden is written only if the
     case's physics checks pass. `--force` writes it anyway; use it only for a case
     marked `known_issue`.
  4. Run the comparison twice (`./run_tests.py run --exe <tree>`). Both must pass.
  5. Commit `goldens/` separately from the fix.

  Never regenerate goldens to make a failing physics check go away: the check is
  telling you the new result is wrong.

## Results

| Status | Meaning |
|---|---|
| `PASS` | Matches the golden, and the physics checks pass. A stop case: stopped with the expected messages |
| `FAIL` | The run failed, the result differs from the golden, or a physics check failed |
| `XFAIL` | The case has a `known_issue`. Its physics checks fail as expected, and it still matches its golden |
| `XPASS` | The physics checks of a `known_issue` case now pass. Remove the marker |

Tolerances:
- Gas fields are double precision: relative 1e-10 of each field's largest value over all regions (a vector's components share one scale).
- Particle files (`par*.vtu`) are single precision: relative 2e-6.

## What a case is

Cases are defined in `rocpicl_tests/cases.py`. Each one specifies:
- a box grid made with `mesh_generator`, or a sector of a cylinder made with
  `utilities/mesh/sector_mesh.py`;
- `templates/rectshktb.inp` with per-case overrides, written as `{("SECTION", "KEY"): value}`;
- a boundary layout:
  - `shocktube`: `templates/rectshktb.bc`, with inflow at x−, outflow at x+, and periodic y and z;
  - `periodic`: periodic on all six faces;
  - `closed`: slip walls on all six faces;
  - `partwall`: slip walls on all six faces that are also particle walls (`PARTWALL 1`);
  - `shocktube-2d`, `periodic-2d`, `closed-2d`, `partwall-2d`: the same in x and y, with
    `BC_VIRTUAL` z patches;
  - `sector`: the `.bc` of the sector tool: the two planes a rotational periodic pair, an
    outflow at the outer radius, and `BC_VIRTUAL` z patches (one layer) or a periodic pair
    (several layers);
- a particle list `(x, y, z, dp)` or `(x, y, z, dp, u, v, w)` (without a velocity the
  particle starts at rest), written to `points.dat` as `x y z vx vy vz dp`; density and
  specific heat come from `DENSITY` and `SPECIFICHEAT` in `# PICL`;
- a case name (`rectshktb` unless set: `cylds` gives the radial blast initial state);
- a rank count.

A case with `expect_stop` (a list of regular expressions) must stop instead of finishing:
rflump must not reach the end, and each expression must match a line of `rflump.log`. It
has no golden, post program or physics checks.

Particles never start on a cell face, so round-off can't decide which cell or rank owns
them. A case's id changes whenever its definition changes. A stale golden is reported
rather than silently compared.

Particles are matched by their line number in `points.dat`, which is recovered from the
ppiclF tags. That's what lets `same_as` compare a 2-rank run with a 1-rank run particle
by particle.

## Physics checks

| Check | What it requires |
|---|---|
| `particles_moved` | Something happened, so the other checks aren't vacuous |
| `mass`, `gas_energy` | Gas totals are conserved (closed or periodic box, no inflow) |
| `momentum`, `energy` | The gas loses what the particles gain (periodic box); energy includes particle kinetic and thermal energy |
| `particles_heat_exchange` | Particles at rest in gas at another temperature exchange heat |
| `quiescent` | Gas at rest stays at rest (fixed particles) |
| `inflow_fills` | Gas enters through an inflow: the largest gas density rises by 1% or more |
| `backflow_drains` | Gas leaves through an inflow whose total pressure is below the gas pressure: the smallest density falls by 5% or more and stays positive |
| `inflow_total_enthalpy` | An inflow hotter than the gas never lowers its total enthalpy: the lowest cell value stays at the initial one (0.1%) |
| `linear_interp` | Particles read a linear gas density exactly (`INITFLOW IVAL1 = 1`, density `RVAL2*(1 + RVAL7*x + RVAL8*y + RVAL9*z)` at rest) |
| `projection_shape` | One particle's volume fraction is centred on it (within 0.06 cell) and spread 0.35-0.50 cell lengths in each direction |
| `in_plane` | `DIMENS 2`: particles stay on the mid-plane with `vz` = 0 and spin only about z; the gas has no z velocity |
| `collision_pairs` | Overlapping pairs pushed apart by collisions alone conserve each pair's momentum, separate, and all move like the first pair, whether the partner is real, a ghost from another rank, or a periodic image |
| `binary_collisions` | Colliding pairs (ids 2k−1, 2k) conserve momentum (1e-5) and angular momentum about their centre of mass (0.5%), and separate; head-on pairs rebound with the input `EREST` (within 1%) |
| `fluctuations_active` | Every particle feels a nonzero quasi-steady force fluctuation at the end (`Ffluct_*`, written with `MODEL_WRT 1`), so the noise is really tested |
| `wall_collisions` | Every particle that reaches a wall of the box rebounds from it and ends inside the box, clear of the wall; one that hits a single wall rebounds with the input `EREST` (within 0.035) |
| `pg_impulse` | With the pressure-gradient force alone, each particle the shock has passed has `vp_x` = (p2 − p1)/(ρ_p V_s), V_s = ρ2 u2/(ρ2 − ρ1), within 2% |
| `particles_spin` | Some particle spins, so the torque and lift cases aren't vacuous |
| `spin_decay` | From the first dump after step 0 to the last, each particle's spin decays as exp(−60 μt/(ρ_p d²)), the Stokes torque (1e-6); its rotational Reynolds number must be below 1 |
| `magnus_lift` | Over the same interval, each particle's velocity change is that of the Magnus lift (Loth & Dorgan 2009) alone, integrated independently in Python (1e-5) |
| `axis_symmetry` | Three particles that start alike along x, y and z end with the same temperature and the same velocity, its components turned with the direction (1e-9) |
| `planar` | Gas density and energy vary by less than 2e-3 across y-z in each x-column (a plane shock between slip walls) |
| `cradle_twin` | The second half of the particles is the first half moved away from the periodic boundary (shifted, or rotated into the sector); every particle ends where its twin ends, moved back, to 1e-10 m and 1e-5 m/s |
| `ballistic_periodic` | Without forces, every particle ends on its straight path, brought back by the rotation of the planes and the z periodicity, to 1e-11 m |
| `quarter_of` | The gas at the particles and their volume fraction match the unrotated copy in the referenced full-cylinder case, to 1e-8 of each field's largest value |
| `same_as` | Particles match the referenced case, on a different number of ranks or with a different setting (all particle fields, or only those named by the case's `same_as_fields`) |

The state a case is judged by (goldens, physics checks) comes from its dumps in
`restart_data/` (`rocpicl_tests/state.py`), in the form of the old-style flow files: with
particles `rho_g, u, v, w, E` and `phi`, without the conserved state.

The template switches the old-style output off (`OLD_OUTPUT_WRT 0`, as for a user's run).
Five cases switch it on (`OLD_OUTPUT_CASES` in `cases.py`: 2 regions and 1, NSCBC outflow
with history, random streams, gas only); for them the harness also checks that each `SOL_*`
flow file matches the fluid dump of the same time (1e-12 relative), that each `par*.vtu`
matches the particle dump of the same time field by field (single precision), and that
rfluinit's step 0 dump exists.

**Post program**: every case also runs `rflupost -s all`; the cases with the old-style
output compare `post/` with it at every step: each fluid field of each region with `PARAVIEW_*` of the
same time (1e-12 relative to the field's largest value; the template turns every
`*_WRT` field on), each particle field and position with the `par*.vtu` of the same step
(single precision). Without particles the old `Velocity` and `Energy` are the momentum
and the energy per volume, and are compared as such.

**Restart test** (cases with `restart_test=True`): after the run, the harness copies the run
directory to `<case>_restart`, sets `START_STEP` to the first dump after step 0, runs rflump
again to the same end time and requires every final dump (fluid of each region, particles)
to be **byte-identical** to the uninterrupted run's. It runs on `box/momentum-exchange/np2`
(two-way coupling), `shocktube/two-way/viscous-unsteady/np2` (history of past steps, NSCBC
outflow), `box/qs-fluctuations/np2` (random streams) and `box/binary-collisions/np2`
(collisions).

## The test cases

Every case writes two solution dumps and is compared at the last one. "np*N*" in a name
is the number of MPI ranks. Where a case exists on several rank counts, the 2- and
4-rank versions also run `same_as` against the 1-rank one (except where noted), so
they test that the result does not depend on the decomposition.

### Shock tube cases

A 40 × 4 × 4 mm tube of 1 mm cells, periodic in y and z, with a Mach 1.27 shock starting at
x = −10 mm and running into particles at rest (100 µm, quasi-steady drag, Osnes).
They run to 20 µs.

| Case | Ranks | Setup | Checks | What it guards |
|---|---|---|---|---|
| `shocktube/one-way/1-particle` | 1, 2 | One particle, `FEEDBACK 0` | `particles_moved`, `same_as` | ppiclF bins around a single particle (this once gave a filter width of 0) |
| `shocktube/one-way/4-particles` | 1, 2 | Four particles, `FEEDBACK 0` | `particles_moved`, `same_as` | Interpolation and drag with several particles |
| `shocktube/one-way/pg-impulse` | 2 | Two particles, `FEEDBACK 0`, `QSFORCE 0`, `PGFORCE 1`, run to 40 µs | `pg_impulse` | The pressure-gradient force gets the whole pressure jump of the shock (the particle gradients are not smoothed) |
| `shocktube/two-way/4-particles` | 1, 2 | Four particles, `FEEDBACK 1` | `particles_moved`, `same_as` | Feedback to the gas, across a rank border |
| `shocktube/two-way/pressure-gradient` | 2 | + `PGFORCE 1` | `particles_moved` | Pressure-gradient force |
| `shocktube/two-way/viscous-unsteady` | 2 | + `VISCOUSUNSTEADY 1` | `particles_moved` | History force |
| `shocktube/two-way/added-mass-dense` | 2 | 288 particles of 0.4 mm in x = −5 to −3 mm (φ_p ≈ 0.3), + `PGFORCE 1`, `AMFORCE 1` | `particles_moved` | Added mass (Parmar) in a dense bed: the gas Du/Dt it reads has the undisturbed pressure part −∇p/ρ_g, not −∇p/(φ_g ρ_g) |
| `shocktube/two-way/added-mass-briney-dense` | 1, 2, 4 | The same slab, + `PGFORCE 1`, `AMFORCE 2` | `particles_moved`, `same_as`, restart | Briney added mass with about 100 neighbours per particle: the neighbours' Ẇ comes from ghosts across ranks and periodic faces, and must survive a restart |
| `shocktube/two-way/heat-transfer` | 2 | + `HEATTRANSFER 3` | `particles_moved` | Heat-transfer closure |
| `shocktube/two-way/qs-fluctuations` | 2 | + `QSFLUCT 1` | `particles_moved` | Quasi-steady force fluctuations run; the four particles have no neighbours, so the noise amplitude is 0 (see `box/qs-fluctuations`) |
| `shocktube/two-way/added-mass-briney` | 2 | + `AMFORCE 2` | `particles_moved` | Briney added mass for particles without neighbours: the far-field term only |
| `shocktube/two-way/torque-lift` | 1, 2, 4 | 200 particles of 0.2 mm, not overlapping, in a quarter of the section (the shock leaves vorticity behind it), + `PGFORCE 1`, `COLLISIONS 4` | `particles_moved`, `particles_spin`, `same_as`, restart | Hydrodynamic and undisturbed torque, Saffman and Magnus lift |
| `shocktube/two-way/all-forces` | 1, 2, 4 | The same slab, + `AMFORCE 2`, `QSFLUCT 1`, `VISCOUSUNSTEADY 4`, `VUSTEPS 10`, `HEATTRANSFER 5`, `DU HEATTRANSFER 1` | `particles_moved`, `particles_spin`, `same_as`, restart | All the models working together (the forces of case 10 of the closure paper) |
| `shocktube/two-way/all-forces-pt` | 1, 2 | + `PSEUDOTURB 2` | `particles_moved`, `particles_spin`, `same_as`, restart | All the models with pseudo-turbulence |
| `shocktube/two-way/qs-parmar` | 2 | `QSFORCE 2` | `particles_moved` | Parmar drag |
| `shocktube/two-way/qs-gidaspow` | 2 | `QSFORCE 1` | `particles_moved` | Gidaspow drag |

| `shocktube/slip-walls/creconst0` | 2 | Slip walls on y and z, 40 × 8 × 8 cells, two-way, `PGFORCE 1`, `CRECONSTC 0` | `particles_moved`, `planar` | Unconstrained cell gradients next to slip walls |
| `shocktube/slip-walls/creconst1` | 2 | Same with `CRECONSTC 1` | `particles_moved`, `planar`, `same_as` (`x`, `vp_x` of `creconst0`) | Constrained cell gradients keep the gradients of variables without a wall value (e7daa9b; they were zeroed: 5-21% in `vp_x`) |

The force-model cases have no physics check of the force itself. Their golden is
what guards them: any change in the model's result shows up as a golden mismatch.

### Box cases

An 8 mm cube of 1 mm cells (8 × 8 × 8), either periodic on all faces or closed by slip
walls. The gas is uniform (1.2 kg/m³, 101 325 Pa) unless stated otherwise.

| Case | Ranks | Setup | Checks | What it guards |
|---|---|---|---|---|
| `box/momentum-exchange` | 1, 2 | Periodic; gas at 50 m/s through 40 particles (20 µm) at rest, two-way | `mass`, `momentum`, `energy`, `same_as` | The gas loses exactly the momentum and energy the particles gain |
| `box/qs-fluctuations` | 1, 2 | Periodic; gas at 50 m/s through 40 particles (20 µm) with a ±1 m/s velocity spread, `QSFLUCT 1`, `MODEL_WRT 1`, `NEIGHBORWIDTH 3e-3` | `particles_moved`, `fluctuations_active`, `same_as` | Each particle draws from its own random stream: 1 and 2 ranks agree (96b28a4; one generator per rank failed this) |
| `box/quiescent-cloud` | 2, 4 | Periodic; 30 fixed particles (300 µm, uneven) in gas at rest, `VELOCITYMODEL 0`, `PGFORCE 1` | `quiescent`, `mass` | Stale virtual cells at rank borders set the gas moving (e3ed370) |
| `box/resting-heat-exchange` | 1 | Periodic; particles at rest at 296.4 K in gas at rest at 294.2 K, `HEATTRANSFER 2` | `particles_heat_exchange`, `mass`, `energy` | Heat transfer at zero slip used to be skipped (f0ae123) |
| `box/unsteady-heat-exchange` | 1 | Periodic; hot particles at rest in gas at rest, `HEATTRANSFER 2`, `VISCOUSUNSTEADY 4`, `VUSTEPS 10`, `DU HEATTRANSFER 1` | `particles_heat_exchange`, `mass`, `energy` | The gas gains all the heat the particles lose, the diffusive-unsteady part included |
| `box/sun-dilute` | 1 | Periodic; gas at 5 m/s through 40 particles (450 µm) at 394 K, two-way, `HEATTRANSFER 5`; cell ε_s up to 0.075 | `particles_heat_exchange`, `mass`, `momentum`, `energy` | Sun's model below ε_s = 0.1, blended into Ranz–Marshall (955ba8e) |
| `box/linear-interp` | 1, 2, 4 | Closed; gas at rest with density linear in x, y, z; 40 tracers (1 µm) | `linear_interp`, `linear_grad_rhog`, `mass` | Interpolation is exact for a linear field (89f9661); so is the cell gradient of ρ_g in every cell, walls included |
| `box/elongated-projection` | 1, 2 | Closed, 2:1:1 cells; one fixed particle | `projection_shape`, `mass` | The projection kernel spreads ~0.44 cell lengths in every direction (414ce7f, affad85) |
| `box/ghost-collisions` | 1, 2, 4 | Periodic; 9 overlapping pairs at rest, collisions as the only force | `collision_pairs`, `same_as` | Pairs across bin faces, rank borders, periodic faces, edges and corners all behave like a pair inside one bin (ghost particles) |
| `box/binary-collisions` | 1, 2, 4 | Periodic; 4 approaching pairs (equal and 8:1 mass, head-on and oblique, 1–10 m/s), `COLLISIONS 2` | `binary_collisions`, `same_as` | Momentum and angular momentum conserved, rebound with `EREST` (3afd23a) |
| `box/binary-collisions-rolling` | 2 | Periodic; 3 oblique 8:1 pairs at 1 m/s, `COLLISIONS 3` | `particles_spin`, `binary_collisions`, restart | Rolling torque (zero for equal pairs, which leave with equal spins) |
| `box/spin-decay` | 2 | Periodic, gas at rest; 3 oblique pairs (20 µm) collide and spin, `QSFORCE 0`, `COLLISIONS 3` | `particles_spin`, `spin_decay` | Hydrodynamic torque against the Stokes limit |
| `box/magnus-lift` | 2 | The same pairs in gas at 50 m/s, `COLLISIONS 4` | `particles_spin`, `spin_decay`, `magnus_lift` | Magnus lift: size and direction |
| `box/history-symmetry/vu1` to `vu4` | 2 | Periodic, gas at rest; hot particles moving at 50 m/s along x, y and z, `VISCOUSUNSTEADY 1` to `4`, `VUSTEPS 10`, `HEATTRANSFER 2`, `DU HEATTRANSFER 1` | `axis_symmetry`, `particles_heat_exchange` | Each history method treats x, y and z alike (e167845: method 4 used the x term in y and z) |
| `box/walls` | 1, 2, 4 | Closed, all walls `PARTWALL 1`; 7 particles hitting faces, a quad diagonal, an edge and a corner at 1–300 m/s | `wall_collisions`, `same_as` (particle state only) | Particle–wall contacts (2ff0cd8) |
| `box/cradle-linear` | 2 | Periodic; a Newton's cradle (5 resting particles, one at 10 m/s, elastic collisions only) across the face x = 0, and its twin shifted into the box | `particles_moved`, `cradle_twin` | Collisions through linear periodic faces |

All box cases with particles also check `particles_moved` where the particles are
meant to move.

### Gas-only cases

No particles (`USED 0`): a pressure and density jump at x = 4.3 mm in the box, to test
the flow solver's own conservation.

| Case | Ranks | Setup | Checks | What it guards |
|---|---|---|---|---|
| `box/pt-lattice/pt1`, `pt2` | 1, 2, 4 | Periodic; gas at 50 m/s through a fixed lattice of one particle per cell (726 µm), `PSEUDOTURB 1` or `2` | `uniform_gas_cells` | φ_p, R_sg and Q_sg are uniform, so their divergences are zero and the gas must stay uniform to round-off. Zeros in the virtual cells gave a 1.4–1.8% spread in u after 2 µs (314123a) |
| `box/pt-lattice/collisions2` | 2 | Same lattice with moving particles and `COLLISIONS 2`, `PSEUDOTURB 1` | `uniform_gas_cells` | Runs the torque path, whose gradient of the feedback force reads the same virtual cells |
| `box/pt-work` | 1, 2 | Periodic; gas at 50 m/s through 40 light particles (25 kg/m³), `PSEUDOTURB 1`, `AMFORCE 2`, `VISCOUSUNSTEADY 4`, no heat transfer | `particles_moved`, `mass`, `momentum`, `energy`, `same_as` | With the model on, the gas loses the kinetic energy the particles gain |
| `box/lattice-torque` | 1, 2, 4 | Periodic; gas at 50 m/s through a moving lattice of one particle per cell (726 µm), `COLLISIONS 2` | `uniform_gas_cells` | Runs the torque path, whose gradient of the feedback force reads the virtual cells; the gas must stay uniform to round-off |
| `box/gas-jump/closed` | 2 | Slip walls, two regions | `mass`, `gas_energy` | Conservation across a region border |
| `box/gas-jump/closed-creconst0` | 2 | Same with `CRECONSTC 0` | `mass`, `gas_energy` | The unconstrained cell-gradient path in a flow that pushes on the walls |
| `box/gas-jump/periodic` | 1, 2 | Periodic on all faces | `mass`, `gas_energy` | Conservative fluxes across periodic faces (11dc640) |
| `box/gas-jump/symmetry` | 1, 2 | Symmetry on all faces | `mass`, `gas_energy` | Conservative fluxes across symmetry faces (11dc640) |

### Unit test

`unit/bin-counts` compiles `bin_counts/bin_counts_test.f` with ppiclF's bin-count routine
(`libpicl/source/ppiclf_bincounts.f`) and runs it, without MPI. It checks a table of bin
boxes against the counts they must get (the wedge bed as it stretches, a cube, a slab, a
long bed, one rank) and that every layout over about 330 000 boxes and rank counts is
valid: no more bins than ranks, bins at least the minimum length. The cases run on at most
4 ranks with small boxes, so they never reach these layouts.

## Known issues in the suite

None at the moment. Fixed and now guarded:
- non-conservative periodic and symmetry patches (`box/gas-jump/periodic`,
  `box/gas-jump/symmetry`, 11dc640);
- stale gas state in virtual cells at region borders with particles, which set the gas
  moving around fixed particles (1e-4 m/s) and made the total gas energy of 2- and 4-rank
  runs differ from 1 rank by 5e-8
  (`box/quiescent-cloud/np2`, `np4`, and the `same_as` check of
  `box/momentum-exchange/np2`, e3ed370);
- resting particles skipping heat transfer (`box/resting-heat-exchange`, f0ae123);
- inverse-distance interpolation, which was not exact for a linear field (errors up to
  ~20% of the change across a cell, depending on where the particle sat), replaced by
  weighted linear least squares (`box/linear-interp/np1`, `np2`, `np4`, 89f9661);
- projection kernel sized by V^(1/3), which hardly spread particles along the long side
  of elongated cells (414ce7f), and cells just outside the bin domain left out of the
  stencil of particles at the edge of a cloud, so one particle projected onto 8 cells
  instead of 27 (affad85) (`box/elongated-projection/np1`, `np2`).

- collision stiffness from particle i's own mass, so unequal pairs did not conserve
  momentum (an 8:1 pair at 20 m/s ended with its momentum reversed) and equal pairs
  were twice as stiff as `KSP` intends (`box/binary-collisions/np1`, `np2`, `np4`,
  3afd23a). With the old stiffness the case fails momentum on both unequal pairs and
  restitution on three pairs.
- particle walls (`box/walls/np1`, `np2`, `np4`, 2ff0cd8): before, walls came only from
  `filein.vtk`, a particle over the edge between two wall triangles was pushed twice, a
  fast particle was pushed through the wall, and a particle whose centre was outside the
  domain was dropped or crashed the run. The old code crashes on this case (the 300 m/s
  particle leaves the domain). `same_as` compares only the particle state (`y`): the gas
  in this closed box differs slightly between decompositions, so the gas seen by the
  particles does too (see `docs/Improvements.md`, Still open).

Guards with no known bug behind them:
- ghost particles (`box/ghost-collisions/np1`, `np2`, `np4`). Ghosts must carry the
  partner's velocity, not only its position and properties: a build whose ghosts lose
  `y(4:LRS)` fails `collision_pairs` on every rank count (periodic pairs separate 10% too
  fast) and `same_as` on 2 and 4 ranks. ppiclF splits bins in z on 2 ranks and in y and z
  on 4 ranks; the x direction only uses periodic ghosts.

## Flow-file conventions

What the five arrays of `SOL_*/<case>.mixt.cva_*` hold depends on whether particles are
on (`RFLU_TimeStepping` converts real cells just before each dump):

- PICL off: conserved bulk state `rho, rho*u, rho*v, rho*w, rho*E`
- PICL on: gas-phase primitive state `rho_g, u, v, w, E`, with `rho_g = rho/(1-phi)`

The fluid dumps (`restart_data/fluid_<step>_<region>.dat`) hold the state as it is in memory:
`(1-phi)*rho, ...` with particles; rfluinit's step 0 dump the pure gas state. Layouts of both
dump files: `modflu/RFLU_ModRestartData.F90`; readers: `rocpicl_tests/outputs.py`.

Goldens store the arrays in the old-style form above (made from the dumps). Conservation
totals convert to bulk quantities with `phi` from the fluid dump (at step 0, the particle
volume projected at the start of the run over the cell volume).

### 2D cases

`DIMENS 2`: one cell thick in z, `BC_VIRTUAL` z patches, particles on the mid-plane. All
particle cases also run `in_plane`: z, `vz` and the x and y spin stay fixed, and the gas
has no z velocity.

| Case | Ranks | Setup | Checks | What it guards |
|---|---|---|---|---|
| `2d/shocktube/two-way` | 1, 2, 4 | Shock over four particles, feedback on | `particles_moved`, `same_as` | The whole coupling in 2D |
| `2d/momentum-exchange` | 1, 2 | Periodic in x and y; gas at 50 m/s through 40 particles at rest; restart test and old-style output on 2 ranks | `particles_moved`, `mass`, `momentum`, `energy`, `same_as` | Conservation in 2D; bins written as quads |
| `2d/linear-interp` | 1, 2 | Slip walls; density linear in x and y | `linear_interp`, `mass` | The fit drops z and stays exact |
| `2d/elongated-projection` | 1, 2 | One particle in 2:1 cells | `projection_shape`, `mass` | Volume fraction centred and spread in x and y |
| `2d/ghost-collisions` | 1, 2, 4 | Periodic in x and y; overlapping pairs across bin, rank and periodic faces | `particles_moved`, `collision_pairs`, `same_as` | Neighbour search and ghosts in 2D (its subbin grid once had no z layer, so collisions were silently off) |
| `2d/binary-collisions` | 1, 2, 4 | Approaching pairs, `COLLISIONS 2` | `particles_moved`, `binary_collisions`, `same_as` | Restitution, angular momentum, spin only about z |
| `2d/walls` | 1, 2, 4 | Particle walls on x and y: faces, a quad diagonal, a corner | `particles_moved`, `wall_collisions` | Particle walls in 2D |
| `2d/gas-jump/lz1mm` | 1, 2 | Gas only, slip walls | `mass`, `gas_energy` | Flow solver conservation in 2D |
| `2d/gas-jump/lz100um` | 1 | Same, 0.1 mm thick | `mass`, `gas_energy`, gas fields equal to `lz1mm` | The gas does not depend on the thickness: virtual patches set no time-step limit |
| `2d/sector-wedge-crossing` | 2 | 5° wedge (annulus, r = 20–30 mm); three particles without forces crossing the planes several times at up to 500 m/s | `particles_moved`, `ballistic_periodic`, `in_plane` | Crossing a rotational plane, and the rotation of the velocity |
| `2d/inflow-normal/theta0-0`, `2d/inflow-normal/theta0-3.7` | 2 | Quarter annulus, r = 2-12 mm, the second generated 3.7° rotated; gas at rest fed through the inner arc by `BC_INFLOW_TOTANG NORMAL 1` (PTOT 1.2 bar), Barth-Jespersen | `inflow_fills`, `inflow_total_enthalpy`; the rotated case `same_gas_rotated_as` the other | Inflow along the face normal: a fixed `BETAH` gives a different flow once rotated (3e-2), the normal gives the same to 1e-7 |
| `2d/inflow-normal-backflow` | 2 | The same quarter annulus with PTOT 0.8 bar, below the 1 atm gas | `backflow_drains` | Backflow through a total-pressure inflow: a subsonic outlet at PTOT (the inflow-only boundary piled the gas up at the face) |

### Sector cases

Sectors of a cylinder about z made with `utilities/mesh/sector_mesh.py` (`bc="sector"`),
the two planes a rotational periodic pair. Gas at rest and one-way coupling, except the
blast.

| Case | Ranks | Setup | Checks | What it guards |
|---|---|---|---|---|
| `sector/cradle` | 4 | 2D quarter cylinder; a Newton's cradle across the plane y = 0, and its twin rotated 45° into the sector; elastic collisions only | `particles_moved`, `cradle_twin`, `in_plane` | Collisions across a rotational plane (rotated ghost particles) |
| `sector/z-periodic-crossing` | 4 | 3D quarter cylinder, 1 mm deep in 4 layers, z periodic; three particles without forces crossing the planes, the z faces, and both planes near the axis | `particles_moved`, `ballistic_periodic` | Rotational and linear periodicity together; a particle is wrapped only in its periodic directions (3aa799c) |
| `sector/z-cluster-near-face` | 2 | 3D quarter cylinder, 1 mm deep in 8 layers, z periodic; three particles without forces at z = 0.90–0.95 mm, moving +z across the face z = 1 mm | `particles_moved`, `ballistic_periodic` | The bin box in a periodic direction is the whole period once one edge is near a face (it was cut at that face only: "BinMinLen() criteria violated") |
| `sector/quarter-vs-full/full` | 8 | Full cylinder of four copies of the quarter mesh; radial blast (`cylds`) over 96 frozen particles, four rotated copies of the quarter's | `in_plane` | Reference for the quarter case |
| `sector/quarter-vs-full/quarter` | 2 | Quarter cylinder, the same blast over 24 frozen particles | `in_plane`, `quarter_of` | Interpolation and projection across the planes and around the axis (rotated cell images) |
| `sector/quarter-vs-full-pt/full` | 8 | The full cylinder above with two-way pseudo-turbulence (`PSEUDOTURB 2`, `FEEDBACK 1`); the particles are at rest, so the model has no noise | `in_plane` | Reference for the quarter case |
| `sector/quarter-vs-full-pt/quarter` | 2 | Quarter cylinder, the same blast and model | `in_plane`, `quarter_of` | Stress and diffusivity tensors and the triple correlation deposited across the planes are rotated (1e-4 to 1e-3 off without) |
| `sector/stencil-bound` | 4 | 3D quarter cylinder, 1 mm deep in 4 layers, with a refinement ring (`max_cell` 0.4 mm); the blast over 3 frozen particles near 45° and the ring, whose stencils hold 144–152 cells | golden only | Interpolation stencils sized from the subbins: the fixed 125-cell limit stopped this case |

### Stop cases

Runs that must stop (`expect_stop`) because a particle's centre is outside the fluid
domain. Each requires the particle's line in `points.dat`, the patch it crossed and the
final error line in `rflump.log`. Gas at rest, no forces.

| Case | Ranks | Setup | Requires | What it guards |
|---|---|---|---|---|
| `stop/outside-at-start` | 2 | 2D quarter cylinder; particle 2 at r = 20.1 mm, outside the arc but inside the grid's box | particle 2, patch 3, t = 0 | The start-up check, where the validator's box check cannot see the particle |
| `stop/outflow-near-plane` | 4 | 2D quarter cylinder; particle 2 leaving radially at 400 m/s, 0.3° from the plane y = 0 | particle 2, patch 3 | The check during the run, on rotated cell images |
| `stop/wall-without-partwall` | 1 | Closed box (`closed`, no `PARTWALL`); particle 2 at 400 m/s towards z = 0 | particle 2, patch 5 | A wall that is not a particle wall |

## Adding a case

1. Add it to `rocpicl_tests/cases.py`.
2. Run `./run_tests.py run --generate -o <name>`. The golden is written only if the
   physics checks pass, or if the case has a `known_issue`.
3. Commit the new `goldens/<name>/` directory.
