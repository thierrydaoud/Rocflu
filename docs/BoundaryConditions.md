# Boundary conditions

Each grid patch gets its boundary condition from one section of `<case>.bc`, in the case
directory next to `<case>.inp`. [`./rocflu.sh validate`](InputFile.md#the-case-validator)
checks the file against the rules on this page.

## Contents

- [The file](#the-file)
- [Sections and their keys](#sections-and-their-keys)
- [Periodic patches](#periodic-patches)
- [Total-pressure inflow](#total-pressure-inflow)
- [Time-varying boundary values](#time-varying-boundary-values)
- [Removed sections and keys](#removed-sections-and-keys)

## The file

```inp
# BC_OUTFLOW
PATCH      1 3          ! first and last patch: always two numbers (PATCH 3 3 for one patch)
NAME       Outflow
TYPE       0
KIND       1
ORDER      1
#                       ! every section ends with a line '#'

# BC_SLIPW
PATCH      4 7
NAME       Walls
PARTWALL   1            ! new: the patch is a wall for particle-wall collisions
#

# END
```

How Rocflu reads the file (`modflu/RFLU_ModReadBcInputFile.F90`, `ReadPatchSection` in
`libfloflu/ReadInputUtil.F90`), and why each rule below exists:

- A header is the whole line `# NAME`, with one space. An unknown header is skipped
  silently, and its patches get no boundary condition.
- A section ends at the next line that starts with `#`, and Rocflu reads that line as
  part of the section. If the next header follows directly, it is used up as the end,
  and that whole section is skipped.
- `PATCH` is read as two whole numbers. With one number (`PATCH 3`, or `PATCH 3 ! comment`)
  Rocflu stops with `Fortran runtime error: End of file`. A comment after the two numbers
  is fine.
- A key is taken from a line that *starts with* it. A key the section does not know, or
  an indented one, is ignored; `PRESSURE` would be read as `PRESS`.
- Values out of range are replaced by defaults without a word (`KIND 5` becomes 0,
  `ORDER 3` becomes 1).

## Sections and their keys

A quarter cylinder about z and the section of each of its patches. The examples on
[periodic patches](#periodic-patches) and the [total-pressure inflow](#total-pressure-inflow)
below are for this case.

![Patches of a quarter cylinder](figures/bc_quarter.svg)

Every section takes `PATCH` and `NAME` (both required) and `DISTRIB` (0: the values below;
1: a value per face from the file that `rfluinit` writes, so the data values are not needed).

| Section | Keys (whole-number values) | Required |
|---|---|---|
| `BC_OUTFLOW` | `TYPE` (0 supersonic, 1 subsonic, 2 mixed), `PRESS`, `KIND` (0, 1), `REFLECT` (0, 1), `NSCBCK`, `ORDER` (1, 2), `THRUSTFLAG` (0, 1) | `TYPE`; `PRESS` unless `TYPE 0` |
| `BC_FARF` | `CORR` (0, 1), `MACH`, `ATTACK`, `SLIP`, `PRESS`, `TEMP`, `KIND`, `ORDER`, `THRUSTFLAG` | `CORR`, `MACH`, `ATTACK`, `SLIP`, `PRESS`, `TEMP` |
| `BC_INFLOW_TOTANG` | `TYPE` (0, 1, 2), `FIXED` (0, 1), `PTOT`, `TTOT`, `BETAH`, `BETAV`, `NORMAL` (0 angles, 1 along the inward face normal), `MACH`, `KIND`, `REFLECT`, `ORDER`, `THRUSTFLAG` | `TYPE`, `PTOT`, `TTOT`; `BETAH`, `BETAV` unless `NORMAL 1`; `MACH` unless `TYPE 1` |
| `BC_INFLOW_VELTEMP` | `TYPE` (0, 1, 2), `VELX`, `VELY`, `VELZ`, `TEMP`, `PRESS`, `KIND`, `REFLECT`, `ORDER`, `THRUSTFLAG` | `TYPE`, `VELX`, `VELY`, `VELZ`, `TEMP`; `PRESS` unless `TYPE 1` |
| `BC_INJECT` | `MFRATE`, `TEMP`, `CRECONST` (0, 1), `KIND`, `ORDER`, `THRUSTFLAG` | `MFRATE`, `TEMP` |
| `BC_NOSLIP_HFLUX` | `HFLUX`, `CRECONST`, `KIND`, `ORDER`, `THRUSTFLAG`, `PARTWALL` (0, 1) | `HFLUX` |
| `BC_NOSLIP_TEMP` | `TEMP`, `CRECONST`, `KIND`, `ORDER`, `THRUSTFLAG`, `PARTWALL` | `TEMP` |
| `BC_SLIPW` | `CRECONST`, `KIND`, `ORDER`, `THRUSTFLAG`, `PARTWALL` | |
| `BC_PERIODIC` | `RELPATCH`, `AXIS` (1, 2, 3), `ANGLE` | all three |
| `BC_SYMMETRY` | `PATCH`, `NAME` | `PATCH`, `NAME` |
| `BC_VIRTUAL` | `PATCH`, `NAME`. The two z patches of a `DIMENS 2` mesh: see [Running in 2D](Running.md#running-in-2d) | `PATCH`, `NAME` |

`KIND 1` is NSCBC (non-reflecting characteristic BC; 0 is the simple one). `ORDER` is the
order of the boundary reconstruction; without it the patch uses `ORDERBF` from
`# NUMERICS` (default 1). `PARTWALL 1` makes the patch a wall for the particles.
Without it, a particle that reaches the patch leaves the domain and the run stops,
naming the particle; so does a particle that leaves through an inflow or outflow.
`THRUSTFLAG` only matters with `# FORCES` on.

Rules across sections:

- every patch of the grid in exactly one section. Rocflu drops the grid patches that have
  no faces and renumbers the others, so the patch numbers are the ones after that;
- `BC_PERIODIC` takes one patch per section, its `RELPATCH` is a `BC_PERIODIC` patch
  that points back at it, the pair has the same `AXIS`, and the two `ANGLE`s add up to 0;
- boundary gradients exist only at first order (`RFLU_CreateWtsBF2C`). An NSCBC patch
  (`KIND 1`) needs them, and with `MODEL 1` (Navier-Stokes) every patch needs them, so
  those patches must have order 1 (`ORDER 1`, or `ORDERBF 1` when `ORDER` is not given).
  Otherwise `rflump` stops in `RFLU_CreateWtsBF2C` with "reached default statement".

## Periodic patches

A `BC_PERIODIC` pair is a translation when `ANGLE` is 0, else a rotation by `ANGLE`
degrees about the coordinate axis `AXIS` (1 x, 2 y, 3 z), through the origin. Angles
follow the right-hand rule, and `ANGLE` is the rotation that takes the related patch
(`RELPATCH`) onto the patch of the section. For a quarter cylinder about z with patch 3
at y = 0 and patch 4 at x = 0:

```inp
# BC_PERIODIC            # BC_PERIODIC
PATCH     3 3            PATCH     4 4
RELPATCH  4 4            RELPATCH  3 3
ANGLE     -90.0          ANGLE     90.0
AXIS      3              AXIS      3
```

With the signs the other way round, `rflupart` stops in `OCT_SEARCH` ("lies outside
convex hull") while matching the vertices of the two patches.

With particles on, the particles take their periodicity from these patches:

- a translation along x, y or z makes the particles periodic in that direction. The
  translation must be the length of the domain in that direction;
- a rotation is printed in the Setup box (e.g. `90 deg about z`). A particle that leaves
  through one plane re-enters through the other, rotated with every vector it carries
  (the `vec` slots of `ppiclf_slots.txt`). The gas interpolation and the particle
  projection reach across the planes: ppiclF also maps rotated images of the cells near
  them (the vector fields rotated), and rotated ghost particles for collisions;
- the two rotational patches must be flat, contain the axis, and bound a sector of at
  most 180 degrees; all rotational pairs must have the same axis and angle, and no
  translation may lie in the plane of the rotation. The run stops at start-up otherwise.

Any mesh works if the faces of the two planes match after the rotation. The regression
cases make their sectors with `utilities/mesh/sector_mesh.py`, which also writes a `.bc`
to start from; its meshes are a first version and have not been tuned for production
runs.

## Total-pressure inflow

The patch is a reservoir at total pressure `PTOT` (Pa) and total temperature `TTOT` (K)
behind the boundary: the flow rate follows from the state next to the patch, and it is
choked (sonic) when the reservoir is strong enough.

| Key | Values | Meaning |
|---|---|---|
| `TYPE` | 0, 1, 2 | 0 supersonic: the state from `PTOT`, `TTOT` and `MACH`. 1 subsonic: the speed from the outgoing Riemann invariant of the cell next to the patch. 2 mixed: subsonic while the gas next to the patch enters slower than sound, else supersonic at `MACH` |
| `PTOT`, `TTOT` | Pa, K | Reservoir total pressure and temperature |
| `NORMAL` | 0 (default), 1 | Inflow direction: 0 from `BETAH`/`BETAV`, 1 along the inward normal of each face (radial inflow through a cylinder) |
| `BETAH`, `BETAV` | degrees | Inflow direction (cos `BETAH` cos `BETAV`, sin `BETAH`, cos `BETAH` sin `BETAV`); not needed with `NORMAL 1` |
| `FIXED` | 0 (default), 1 | Flow angle in the subsonic solve: 0 from the velocity of the cell next to the patch, 1 along the inflow direction. Use 1 with `NORMAL 1` |
| `MACH` | | Inflow Mach number for `TYPE` 0 and 2 (1.0 for a choked opening) |

Where the gas next to the patch flows out (backflow), the patch is a subsonic outlet at
static pressure `PTOT` (`TYPE` 1 and 2): the reservoir takes gas back when its pressure
is below the pressure in the domain. The flux through the patch is the flux of the
boundary state.

Use `TYPE 2` with `MACH 1.0` when the inflow can choke: with `TYPE 1` the boundary state
is not defined once the gas next to the patch enters at the speed of sound. Not tested
with these options: `KIND 1` (NSCBC), `DISTRIB 1`, and the GL gas model.

A reservoir feeding a cylinder of radius 5 mm, choked, at 2.93 bar and 364 K:

```inp
# BC_INFLOW_TOTANG
PATCH   1 1
NAME    Reservoir
TYPE    2
FIXED   1
NORMAL  1
PTOT    2.931250E+05
TTOT    364.0
MACH    1.0
#
```

## Time-varying boundary values

A `# TBC_PIECEWISE` section multiplies one value of a boundary section by a piecewise
function of time f(t): the value used is (the value in the boundary section) × f(t).
For a reservoir pressure p0(t), set `PTOT` to a reference pressure (e.g. the peak) and
f(t) = p0(t)/`PTOT`.

```inp
# TBC_PIECEWISE
INFLOW_TOTANG PTOT       ! the boundary section and its value
PATCH     1 1
ORDER     1              ! 0 piecewise constant (default), 1 piecewise linear
NJUMPS    3              ! number of (FRAC, TIME) pairs
#
FRAC 0.346
TIME 0.0
FRAC 1.0
TIME 3.0E-04
FRAC 0.40
TIME 2.0E-03
#
```

- The first line names the section and the value: `INFLOW_TOTANG` (`PTOT`, `TTOT`,
  `BETAH`, `BETAV`, `MACH`), `INFLOW_VELTEMP` (`VELX`, `VELY`, `VELZ`, `TEMP`, `PRESS`),
  `OUTFLOW` (`PRESS`), `FARF` (`MACH`, `ATTACK`, `SLIP`, `PRESS`, `TEMP`), `INJECT`
  (`MFRATE`, `TEMP`) or `NOSLIP` (`TWALL`).
- `ORDER 1`: f is `FRAC` 1 before `TIME` 1, linear between pairs, and the last `FRAC`
  after the last `TIME`. `ORDER 0`: give `NJUMPS` pairs and one more `FRAC`; f is
  `FRAC` 1 before `TIME` 1, `FRAC` i+1 from `TIME` i to `TIME` i+1, and the last `FRAC`
  after the last `TIME`.
- Times must increase. The first word of each line is a label and is not checked: the
  values are read in order.
- `ONTIME` and `OFFTIME` (s, optional) bound the time the function acts: before `ONTIME`
  and after `OFFTIME` the boundary section's own value applies (f = 1).

## Removed sections and keys

| In `<case>.bc` | Instead |
|---|---|
| `# BC_INFLOW` | `# BC_INFLOW_TOTANG` (the same section) |
| `# BC_NOSLIP` | `# BC_NOSLIP_HFLUX` (the same section) |
| `MVPATCH`, `SMGRID` | nothing: no longer used |
| `COUPLED` | nothing: only for the GENX coupling, which is gone |
| `MOVEDIR` | nothing: only for moving grids |
| `STATS`, `BFLAG`, `FILE` | nothing: nothing reads them |
