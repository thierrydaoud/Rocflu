"""Golden comparison and physics checks.

Goldens say whether a result changed. Physics checks say whether it is
right, and stay meaningful when a change (e.g. a new interpolation scheme)
moves every golden on purpose.
"""

import glob
import math
import os
import re

from . import outputs, state
from .case import case_name
from .state import SPIN, VEL

# Gas fields are double precision; particle files are single precision
GAS_RTOL = 1e-10
PAR_RTOL = 2e-6


def _close(a, b, rtol, scale):
    return abs(a - b) <= rtol * max(abs(b), scale)


# Spin components are compared on the scale of the largest one, so a
# component that is only round-off (a head-on hit) is not judged on its own


def _field_group(name):
    """Fields compared on one scale: a vector's components, so one that is only
    round-off (flow along one axis) is not judged on its own."""
    for group in (SPIN, VEL, ("ug_x", "ug_y", "ug_z"), ("q2", "q3", "q4")):
        if name in group:
            return group
    return (name,)


def compare_states(new, ref, label="golden", fields=None):
    """Return a list of failure messages (empty if new matches ref).
    fields: only particle fields starting with one of these prefixes."""
    errors = []
    if not _close(new["time"], ref["time"], 1e-9, 0.0):
        errors.append("time %.10g != %s %.10g" % (new["time"], label, ref["time"]))

    if sorted(map(str, new["particles"])) != sorted(map(str, ref["particles"])):
        errors.append("particle ids differ from %s" % label)
    else:
        refp = {str(k): v for k, v in ref["particles"].items()}
        names = sorted({f for p in refp.values() for f in p})
        if fields:
            names = [f for f in names if f.startswith(tuple(fields))]
        for f in names:
            if any(f not in p for p in new["particles"].values()):
                errors.append("particle field %s is in %s but not written" % (f, label))
                continue
            group = _field_group(f)
            scale = max(abs(p.get(g, 0.0)) for p in refp.values() for g in group) or 1.0
            worst = None
            for pid, p in new["particles"].items():
                a, b = p[f], refp[str(pid)][f]
                err = abs(a - b) / scale
                if not _close(a, b, PAR_RTOL, scale) and (worst is None or err > worst[0]):
                    worst = (err, pid, a, b)
            if worst:
                errors.append("particle %s %s: %.9g vs %s %.9g (rel. to field max %.2e)"
                              % (worst[1], f, worst[2], label, worst[3], worst[0]))

    if set(map(str, new["gas"])) != set(map(str, ref["gas"])):
        errors.append("gas regions differ from %s" % label)
    else:
        refg = {str(k): v for k, v in ref["gas"].items()}
        # one scale per field group over all regions: a region the flow barely
        # reaches holds only round-off
        names = {n for r in refg.values() for n in r}
        scales = {n: max((abs(v) for r in refg.values() for f in _field_group(n)
                          for v in r.get(f, [])), default=0.0) or 1.0 for n in names}
        for region, g in sorted(new["gas"].items()):
            for name, arr in g.items():
                b_arr = refg[str(region)][name]
                if len(arr) != len(b_arr):
                    errors.append("region %s %s: %d cells vs %d" % (region, name, len(arr), len(b_arr)))
                    continue
                scale = scales[name]
                bad = [(abs(a - b) / scale, i, a, b) for i, (a, b) in enumerate(zip(arr, b_arr))
                       if not _close(a, b, GAS_RTOL, scale)]
                if bad:
                    e, i, a, b = max(bad)
                    errors.append("region %s %s: %d cells differ, worst cell %d: %.15g vs %.15g"
                                  % (region, name, len(bad), i + 1, a, b))
    return errors


def check_restart_data(rundir):
    """Each SOL_* dump must have a fluid dump (restart_data/) of the same time
    holding the same state, and rfluinit's step 0 dump must exist.

    The dump holds the state in memory; with particles that is volume-weighted
    ((1-phi)*rho, ...), while the SOL_* files hold rho_g = rho/(1-phi), u, v, w,
    E (see state.FLOW_NAMES). rfluinit's step 0 dump holds the pure gas state."""
    errors = []
    picl = state._picl_used(rundir)
    dumps = {}
    for (step, region), path in outputs.fluid_dumps(rundir).items():
        dumps.setdefault(region, []).append((step, path))
    if not dumps:
        return ["restart_data: no fluid dumps"]
    for region, items in sorted(dumps.items()):
        if 0 not in [step for step, _ in items]:
            errors.append("restart_data: no step 0 dump of region %d" % region)
        dumps[region] = [outputs.read_fluid_dump(path) for _, path in sorted(items)]

    for _, soldir in state._dumps(rundir):
        for path in glob.glob(os.path.join(soldir, "%s.mixt.cva_*" % case_name(rundir))):
            region = int(os.path.basename(path).split("_")[1])
            # The directory name has 6 digits; the file holds the full time
            time, sol = outputs.read_flow_ascii(path)
            match = [d for d in dumps.get(region, []) if _close(d["time"], time, 1e-12, 1e-30)]
            if not match:
                errors.append("restart_data: no dump of region %d at t = %.17g" % (region, time))
                continue
            d = match[-1]
            n = len(d["cv"][0])
            cv = d["cv"]
            if picl and d["form"] == outputs.FORM_VOLUME_WEIGHTED:
                expected = [[cv[0][i] / (1.0 - d["phi"][i]) for i in range(n)]]
            else:
                expected = [list(cv[0])]
            if picl:
                expected += [[cv[k][i] / cv[0][i] for i in range(n)] for k in range(1, len(cv))]
            else:
                expected += [list(cv[k]) for k in range(1, len(cv))]
            for k, (e, s) in enumerate(zip(expected, sol)):
                scale = max(abs(v) for v in e)
                bad = [i for i in range(n) if not _close(s[i], e[i], 1e-12, scale)]
                if bad:
                    i = bad[0]
                    errors.append("restart_data: step %d region %d var %d: %d cells differ "
                                  "from SOL_ (cell %d: %.17g vs %.17g)"
                                  % (d["step"], region, k + 1, len(bad), i + 1, e[i], s[i]))
    return errors


def check_particle_dump(rundir):
    """Each par*.vtu must have a particle dump (restart_data/) of the same time
    holding the same particles, in the same order (both are written in rank
    order), and the step 0 dump must exist. The vtu files are single precision."""
    dumps = [outputs.read_particle_dump(p)
             for _, p in sorted(outputs.particle_dumps(rundir).items())]
    if not dumps:
        return ["restart_data: no particle dumps"]
    errors = []
    if dumps[0]["step"] != 0:
        errors.append("restart_data: no step 0 particle dump")
    for path in sorted(glob.glob(os.path.join(rundir, "par[0-9]*.vtu"))):
        time, vtu = outputs.read_particle_vtu(path)
        # The vtu holds the time with 7 significant digits
        match = [d for d in dumps if _close(d["time"], time, 1e-6, 1e-30)]
        if len(match) != 1:
            errors.append("restart_data: %d particle dumps at t = %g (%s)"
                          % (len(match), time, os.path.basename(path)))
            continue
        d = match[0]
        n = len(d["y"])
        if any(len(v) != n for v in vtu.values()):
            errors.append("restart_data: step %d has %d particles, %s has %d"
                          % (d["step"], n, os.path.basename(path), len(vtu["x"])))
            continue
        columns = [("x", "y", 1), ("y", "y", 2), ("z", "y", 3)]
        source_name = {outputs.OUT_Y: "y", outputs.OUT_RPROP: "rprop", outputs.OUT_TAG: "iprop"}
        columns += [(name, source_name[source], slot) for source, slot, name in d["fields"]]
        for name, array, slot in columns:
            if name not in vtu:
                errors.append("restart_data: field %s of the dump is not in %s"
                              % (name, os.path.basename(path)))
                continue
            expected = [p[slot - 1] for p in d[array]]
            scale = max(abs(v) for v in expected) or 1.0
            bad = [i for i in range(n) if not _close(vtu[name][i], expected[i], PAR_RTOL, scale)]
            if bad:
                i = bad[0]
                errors.append("restart_data: step %d %s: %d particles differ from %s "
                              "(particle %d: %.9g vs %.9g)" % (d["step"], name, len(bad),
                              os.path.basename(path), i + 1, expected[i], vtu[name][i]))
    return errors


# Old-style fluid files hold doubles; rflupost divides in another order (1 ulp)
POST_FLUID_RTOL = 1e-12


def check_post(rundir):
    """post/ (rflupost) must hold what the old-style output holds, at every step:
    each fluid field of each region as in PARAVIEW_* of the same time (double
    precision), each particle field as in the par*.vtu of the same step (single
    precision). Without particles the old files' "Velocity" and "Energy" hold the
    momentum and the energy per volume, so those are compared as such."""
    errors = []
    pvd = os.path.join(rundir, "post", "collection.pvd")
    if not os.path.exists(pvd):
        return ["post: no post/collection.pvd"]
    with open(pvd) as f:
        entries = re.findall(r'timestep="\s*([-+.\dEe]+)" file="root/collection_(\d+).vtm"',
                             f.read())
    errors += _check_post_series(rundir, entries)
    dumps = state._dumps(rundir)
    if len(entries) != len(dumps):
        return ["post: %d steps in post/, %d old-style dumps" % (len(entries), len(dumps))]
    picl = state._picl_used(rundir)
    pars = sorted(glob.glob(os.path.join(rundir, "par[0-9]*.vtu")))
    for k, (time, step) in enumerate(entries):
        time = float(time)
        soldir = dumps[k][1]
        if not _close(dumps[k][0], time, 1e-5, 1e-30):
            errors.append("post: step %s at t = %g, old-style dump at t = %g" % (step, time, dumps[k][0]))
            continue
        olddir = os.path.join(rundir, "PARAVIEW_" + os.path.basename(soldir)[4:])
        for vtu in sorted(glob.glob(os.path.join(rundir, "post", "p[0-9]*", step + ".vtu"))):
            region = int(os.path.basename(os.path.dirname(vtu))[1:]) + 1
            old = glob.glob(os.path.join(olddir, "*_%05d.vtu" % region)) or \
                glob.glob(os.path.join(olddir, "*_%05d.vtu" % (region - 1)))
            _, _, _, fields = outputs.read_post_vtu(vtu)
            rho = fields.get("Gas Density")
            for name, new in fields.items():
                if new and isinstance(new[0], tuple):
                    flat = [v for t in new for v in t]
                    if not picl and name == "Velocity":
                        flat = [v * rho[i // 3] for i, v in enumerate(flat)]
                    new = flat
                elif not picl and name == "Energy":
                    new = [v * r for v, r in zip(new, rho)]
                ref = outputs.read_vtu_cell_field(old[0], name)
                scale = max(abs(v) for v in ref) or 1.0
                bad = [i for i in range(len(ref)) if not _close(new[i], ref[i], POST_FLUID_RTOL, scale)]
                if len(new) != len(ref) or bad:
                    errors.append("post: step %s region %d %s: %d values differ from %s"
                                  % (step, region, name, len(bad) or abs(len(new) - len(ref)),
                                     os.path.basename(old[0])))
        particles = os.path.join(rundir, "post", "particles", step + ".vtu")
        if os.path.exists(particles):
            _, _, points, fields = outputs.read_post_vtu(particles)
            _, ref = outputs.read_particle_vtu(pars[k])
            fields.update({c: [p[j] for p in points] for j, c in enumerate("xyz")})
            for name, new in fields.items():
                scale = max(abs(v) for v in ref[name]) or 1.0
                bad = [i for i in range(len(new)) if not _close(new[i], ref[name][i], PAR_RTOL, scale)]
                if len(new) != len(ref[name]) or bad:
                    errors.append("post: step %s particle %s: %d values differ from %s"
                                  % (step, name, len(bad), os.path.basename(pars[k])))
    return errors


def _check_post_series(rundir, entries):
    """fluid.pvd, particles.pvd and bins.pvd must list the steps and times of
    collection.pvd: fluid.pvd every region of each step, the other two each
    step with a particle file."""
    errors = []
    post = os.path.join(rundir, "post")
    nregions = len(glob.glob(os.path.join(post, "p[0-9]*")))

    def series(name):
        path = os.path.join(post, name)
        if not os.path.exists(path):
            return None
        with open(path) as f:
            return re.findall(r'timestep="\s*([-+.\dEe]+)"(?: part="(\d+)")? file="([^"]+)"',
                              f.read())

    fluid = series("fluid.pvd")
    expected = [(t, str(k) if nregions > 1 else "", "p%d/%s.vtu" % (k, s))
                for t, s in entries for k in range(nregions)]
    if fluid != expected:
        errors.append("post: fluid.pvd does not list the %d regions of the %d steps of "
                      "collection.pvd" % (nregions, len(entries)))
    with_particles = [(t, s) for t, s in entries
                      if os.path.exists(os.path.join(post, "particles", s + ".vtu"))]
    for kind in ("particles", "bins"):
        listed = series(kind + ".pvd")
        expected = [(t, "", "%s/%s.vtu" % (kind, s)) for t, s in with_particles]
        if (listed or []) != expected:
            errors.append("post: %s.pvd does not list the %d steps with particles"
                          % (kind, len(with_particles)))
    return errors


# Gas results of a 2D run must not depend on the mesh thickness
GAS_THICKNESS_RTOL = 1e-10


def compare_gas_fields(new, ref, label, rtol):
    """Final gas fields cell by cell, relative to each field's largest value."""
    errors = []
    for region, gas in new["gas"].items():
        for name in state.FLOW_NAMES:
            a, b = gas[name], ref["gas"][region][name]
            scale = max(abs(v) for v in b) or 1.0
            worst = max(abs(x - y) for x, y in zip(a, b)) / scale
            if worst > rtol:
                errors.append("%s region %s differs from %s by %.2e of its maximum"
                              % (name, region, label, worst))
    return errors


# Gas results on a rotated mesh, rotated back: limited by the mesh file's digits
GAS_FRAME_RTOL = 1e-7


def compare_gas_rotated(new, ref, label, degrees, rtol):
    """Final gas fields cell by cell against a run on the mesh rotated back by
    degrees about z; q2, q3 (x, y parts) of the reference are rotated."""
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    errors = []
    for region, gas in new["gas"].items():
        old = ref["gas"][region]
        expected = dict(old)
        expected["q2"] = [c * x - s * y for x, y in zip(old["q2"], old["q3"])]
        expected["q3"] = [s * x + c * y for x, y in zip(old["q2"], old["q3"])]
        speed = max(math.sqrt(x * x + y * y + z * z)
                    for x, y, z in zip(old["q2"], old["q3"], old["q4"])) or 1.0
        for name in state.FLOW_NAMES:
            a, b = gas[name], expected[name]
            scale = speed if name in ("q2", "q3", "q4") else (max(abs(v) for v in b) or 1.0)
            worst = max(abs(x - y) for x, y in zip(a, b)) / scale
            if worst > rtol:
                errors.append("%s region %s differs from %s rotated by %g deg: %.2e of its "
                              "maximum (allowed %.0e)" % (name, region, label, degrees, worst, rtol))
    return errors


def compare_particles_only(new, ref, label, fields=None):
    """Decomposition-independence: particles must agree, gas regions differ."""
    return compare_states(dict(new, gas={}), dict(ref, gas={}), label, fields)


# ---------------------------------------------------------------------------
# Physics checks: fn(initial_state, final_state, case) -> list of failures
# ---------------------------------------------------------------------------

def check_inflow_fills(init, final, case):
    """Gas enters through the inflow: the largest density rises by 1% or more."""
    before = max(max(g["q1"]) for g in init["gas"].values())
    after = max(max(g["q1"]) for g in final["gas"].values())
    return [] if after > 1.01 * before else [
        "largest gas density %.6g -> %.6g: no inflow" % (before, after)]


def check_backflow_drains(init, final, case):
    """Gas leaves through an inflow whose total pressure is below the gas
    pressure: the smallest density falls by 5% or more (the inflow-only
    boundary: 0.7%, the outlet: 17%), and stays positive."""
    before = min(min(g["q1"]) for g in init["gas"].values())
    after = min(min(g["q1"]) for g in final["gas"].values())
    return [] if 0.0 < after < 0.95 * before else [
        "smallest gas density %.6g -> %.6g: no backflow" % (before, after)]


def _lowest_total_enthalpy(snap, gamma=1.4):
    lowest = float("inf")
    for g in snap["gas"].values():
        for r, ru, rv, rw, re in zip(g["q1"], g["q2"], g["q3"], g["q4"], g["q5"]):
            p = (gamma - 1.0) * (re - 0.5 * (ru * ru + rv * rv + rw * rw) / r)
            lowest = min(lowest, (re + p) / r)
    return lowest


def check_inflow_total_enthalpy(init, final, case):
    """An inflow hotter than the gas never lowers its total enthalpy: the lowest
    cell value stays at the initial one (0.1%). An inflow flux that mixes in the
    cell's own state let it fall 9%."""
    before, after = _lowest_total_enthalpy(init), _lowest_total_enthalpy(final)
    return [] if after > 0.999 * before else [
        "lowest gas total enthalpy %.6g -> %.6g J/kg" % (before, after)]


def check_quiescent(init, final, case):
    """Gas at rest must stay at rest (max |u| below 1e-6 m/s)."""
    from .state import velocity
    picl = all("phi" in g for g in final["gas"].values())
    worst = 0.0
    for g in final["gas"].values():
        for i in range(len(g["q1"])):
            u, v, w = velocity(g, i, picl)
            worst = max(worst, math.sqrt(u * u + v * v + w * w))
    return [] if worst < 1e-6 else ["gas velocity %.3e m/s in a quiescent case" % worst]


def _conserved(init, final, keys, rtol, what):
    errors = []
    for k in keys:
        a, b = init["totals"][k], final["totals"][k]
        scale = max(abs(a), abs(b))
        if abs(b - a) > rtol * scale:
            errors.append("%s %s: %.12g -> %.12g (rel. change %.2e)"
                          % (what, k, a, b, abs(b - a) / scale))
    return errors


# Gas conservation tolerance. Round-off is ~1e-15 on one region; across
# region borders energy drifts ~5e-12 (box/gas-jump/closed/np2), small
# but above round-off. 1e-10 still flags the periodic-patch drift (~4e-5).
GAS_CONSERVATION_RTOL = 1e-10


def check_mass(init, final, case):
    return _conserved(init, final, ["gas_rho"], GAS_CONSERVATION_RTOL, "mass not conserved:")


# Exchange checks compare what the gas lost with what the particles gained.
# Particle data is single precision, so allow 0.1% of the exchanged amount.
EXCHANGE_RTOL = 1e-3


def _exchange(init, final, gas_key, par_key, what, scale=None):
    d_gas = final["totals"][gas_key] - init["totals"][gas_key]
    d_par = final["totals"][par_key] - init["totals"][par_key]
    scale = abs(d_par) if scale is None else scale
    if scale == 0.0:
        return []
    if abs(d_gas + d_par) > EXCHANGE_RTOL * scale:
        return ["%s not conserved: gas change %.6e, particle change %.6e (imbalance %.2e of exchange)"
                % (what, d_gas, d_par, abs(d_gas + d_par) / scale)]
    return []


def check_momentum(init, final, case):
    """Gas + particle momentum in a periodic box (no walls, no inflow).

    Each component is judged against the magnitude of the particle momentum
    change vector, so near-zero transverse components don't amplify noise.
    """
    d = [final["totals"]["par_mom" + c] - init["totals"]["par_mom" + c] for c in "xyz"]
    scale = math.sqrt(sum(v * v for v in d))
    errors = []
    for c, cv in zip("xyz", ("rhou", "rhov", "rhow")):
        errors += _exchange(init, final, "gas_" + cv, "par_mom" + c, "momentum " + c, scale)
    return errors


def check_energy(init, final, case):
    """Gas total energy + particle kinetic and thermal energy."""
    for st in (init, final):
        st["totals"]["par_energy"] = st["totals"]["par_ke"] + st["totals"].get("par_eth", 0.0)
    return _exchange(init, final, "gas_rhoE", "par_energy", "energy")


def check_gas_energy(init, final, case):
    """Gas total energy in a closed or periodic box without particles."""
    return _conserved(init, final, ["gas_rhoE"], GAS_CONSERVATION_RTOL, "energy not conserved:")


def check_particles_heat_exchange(init, final, case):
    """Particles at rest in gas at a different temperature exchange heat."""
    t0 = {k: p["Tp"] for k, p in init["particles"].items()}
    changed = any(abs(p["Tp"] - t0[k]) > 1e-6 * abs(t0[k]) for k, p in final["particles"].items())
    return [] if changed else ["particle temperatures never changed; resting particles exchange no heat"]


def check_particles_moved(init, final, case):
    """Guards conservation checks against a run where nothing happened."""
    moved = any(abs(p["vp_x"]) > 0 for p in final["particles"].values())
    return [] if moved else ["particles never moved; the case tests nothing"]


# Particle data is single precision (relative resolution ~6e-8).
LINEAR_INTERP_RTOL = 1e-6


def check_linear_interp(init, final, case):
    """Gas density linear in x, y, z (INITFLOW IVAL1 = 1) must be interpolated
    exactly at every particle: rhof = RVAL2*(1 + RVAL7*x + RVAL8*y + RVAL9*z)."""
    rho0 = float(case.inp[("INITFLOW", "RVAL2")])
    a, b, c = (float(case.inp[("INITFLOW", k)]) for k in ("RVAL7", "RVAL8", "RVAL9"))
    errors = []
    for pid, p in sorted(final["particles"].items()):
        exact = rho0 * (1.0 + a * p["x"] + b * p["y"] + c * p["z"])
        if abs(p["rho_g"] - exact) > LINEAR_INTERP_RTOL * exact:
            errors.append("particle %s at (%.4g, %.4g, %.4g): rhof %.9g, exact %.9g (rel. error %.2e)"
                          % (pid, p["x"], p["y"], p["z"], p["rho_g"], exact,
                             abs(p["rho_g"] - exact) / exact))
    return errors


def check_linear_grad_rhog(init, final, case):
    """The cell gradient of a linear gas density is exact: d(rho)/dx = RVAL2*RVAL7,
    and likewise in y and z. In cells with a slip-wall face the particle gradients
    mirror the stencil across the wall (dq/dn = 0 there, exact for a symmetry
    plane), so only the components along the wall are checked in those cells."""
    rho0 = float(case.inp[("INITFLOW", "RVAL2")])
    g = case.grid
    lo = (g.x0, g.y0, g.z0)
    size = (g.lx, g.ly, g.lz)
    h = (g.lx / g.nx, g.ly / g.ny, g.lz / g.nz)
    errors = []
    for iDir, key in enumerate(("RVAL7", "RVAL8", "RVAL9")):
        exact = rho0 * float(case.inp[("INITFLOW", key)])
        worst, nCells = 0.0, 0
        for region, grad in final["_grad_rhog"].items():
            for v, xc in zip(grad[iDir], final["_centroids"][region]):
                if min(xc[iDir] - lo[iDir], lo[iDir] + size[iDir] - xc[iDir]) < h[iDir]:
                    continue
                worst = max(worst, abs(v - exact))
                nCells += 1
        if nCells == 0:
            errors.append("grad rho_g[%d]: no cell away from the walls normal to it" % iDir)
        elif worst > 1.0e-9 * abs(exact):
            errors.append("grad rho_g[%d]: worst error %.3e, exact %.3e" % (iDir, worst, exact))
    return errors


# The particle gradients keep the whole jump across a shock (an LS+WENO gradient
# gave 58% of it at 0.25 mm cells)
PG_IMPULSE_RTOL = 0.02


def check_pg_impulse(init, final, case):
    """With the pressure-gradient force alone, a particle the shock has passed
    has gained V_p (p2 - p1), so vp_x = (p2 - p1)/(rho_p V_s) with the shock
    speed V_s = rho2 u2/(rho2 - rho1) from the initial states."""
    val = lambda sec, key: float(case.inp[(sec, key)])
    rho2, u2, p2, rho1, p1 = (val("INITFLOW", k) for k in ("RVAL2", "RVAL3", "RVAL4", "RVAL5", "RVAL6"))
    vs = rho2 * u2 / (rho2 - rho1)
    exact = (p2 - p1) / (val("PICL", "DENSITY") * vs)
    errors = []
    for pid, p in sorted(final["particles"].items()):
        if abs(p["vp_x"] - exact) > PG_IMPULSE_RTOL * exact:
            errors.append("particle %s: vp_x %.6g, exact %.6g (rel. error %.2e)"
                          % (pid, p["vp_x"], exact, abs(p["vp_x"] - exact) / exact))
    return errors


# Gaussian projection on hex cells (MFC kernel, exp(-2.305*sum (dx_l/L_l)^2)
# over the 3x3x3 neighbours): the deposit's centroid is within ~0.04 cell of
# the particle and its spread is ~0.41-0.46 cell in every direction. The old
# kernel, sized by V^(1/3), gave 0.08-0.17 along the long side of 2:1:1 cells
# and 0.57 across it.
PROJ_CENTROID_TOL = 0.06
PROJ_SPREAD_RANGE = (0.35, 0.50)


def check_projection_shape(init, final, case):
    """One particle's volume fraction, in cell lengths per direction: its
    centroid must sit on the particle and its spread match the cell size."""
    (_, p), = final["particles"].items()
    xp = (p["x"], p["y"], p["z"])
    g = case.grid
    cell = (g.lx / g.nx, g.ly / g.ny, g.lz / g.nz)
    w, xs = [], []
    for region, gas in final["gas"].items():
        for phi, xc in zip(gas["phi"], final["_centroids"][region]):
            w.append(phi)
            xs.append(xc)
    total = sum(w)
    errors = []
    for l, axis in enumerate("xyz"):
        if (g.nx, g.ny, g.nz)[l] == 1:  # one cell thick: nothing to spread over
            continue
        c = sum(wi * x[l] for wi, x in zip(w, xs)) / total
        s = math.sqrt(sum(wi * (x[l] - c) ** 2 for wi, x in zip(w, xs)) / total)
        err, spread = (c - xp[l]) / cell[l], s / cell[l]
        if abs(err) > PROJ_CENTROID_TOL:
            errors.append("%s: volume-fraction centroid off the particle by %.3f cells"
                          % (axis, err))
        if not PROJ_SPREAD_RANGE[0] <= spread <= PROJ_SPREAD_RANGE[1]:
            errors.append("%s: volume-fraction spread %.3f cells, expected %.2f-%.2f"
                          % ((axis, spread) + PROJ_SPREAD_RANGE))
    return errors


# Particle velocities are single precision; positions are ~4e-3 m in single
# precision (resolution ~5e-10 m), against a pair separation of ~1e-4 m.
PAIR_VEL_RTOL = 1e-5
PAIR_POS_ATOL = 2e-9


def check_collision_pairs(init, final, case):
    """Particles come in pairs (ids 2k-1, 2k) with the same offset, at rest and
    overlapping. Collisions alone must push every pair apart exactly like the
    first pair, conserving the pair's momentum, whether the partner is real,
    a ghost from another rank, or a periodic image."""
    g = case.grid
    length = (g.lx, g.ly, g.lz)
    p = {int(k): v for k, v in final["particles"].items()}
    pairs = []
    for k in range(1, len(p) // 2 + 1):
        a, b = p[2 * k - 1], p[2 * k]
        d = []
        for l, axis in enumerate("xyz"):  # separation, unwrapped across periodic faces
            dl = b[axis] - a[axis]
            d.append(dl - length[l] * round(dl / length[l]))
        va = [a[c] for c in VEL]
        vb = [b[c] for c in VEL]
        pairs.append((k, d, va, vb, a["dp"]))

    errors = []
    vscale = max(abs(v) for _, _, va, vb, _ in pairs for v in va + vb)
    if vscale == 0.0:
        return ["no pair moved; collisions never acted"]
    _, d1, va1, vb1, _ = pairs[0]
    for k, d, va, vb, dp in pairs:
        mom = max(abs(x + y) for x, y in zip(va, vb))
        if mom > PAIR_VEL_RTOL * vscale:
            errors.append("pair %d: momentum not conserved, |va + vb| = %.3e m/s (%.2e of max |v|)"
                          % (k, mom, mom / vscale))
        dist = math.sqrt(sum(x * x for x in d))
        if dist <= dp or sum(x * (y - z) for x, y, z in zip(d, vb, va)) <= 0.0:
            errors.append("pair %d: still in contact or approaching (distance %.4g dp)"
                          % (k, dist / dp))
        if k == 1:
            continue
        dv = max(abs(x - y) for x, y in zip(va + vb, va1 + vb1))
        dd = max(abs(x - y) for x, y in zip(d, d1))
        if dv > PAIR_VEL_RTOL * vscale or dd > PAIR_POS_ATOL:
            errors.append("pair %d moved differently from pair 1: velocity differs by %.2e of "
                          "max |v|, separation by %.3e m" % (k, dv / vscale, dd))
    return errors


# Binary collisions (pairs of ids 2k-1, 2k). Momentum is exact to single
# precision. Angular momentum about the pair's centre of mass changes by
# ~0.1% in an oblique contact: the friction torque acts at r_i from each
# centre, not at the overlapped contact point. Head-on pairs must rebound
# with the input restitution coefficient; with KSP = 10 steps per contact
# the measured e is within 0.5% (0.697 for EREST 0.7).
COLL_MOM_RTOL = 1e-5
COLL_ANGMOM_RTOL = 5e-3
COLL_E_RTOL = 1e-2
# Restitution set by # PICL MATERIAL (PICL_ReadPiclSection)
MATERIAL_EREST = {"glass": 0.97, "polystyrene": 0.95, "flour": 0.70}


def _min_image(d, length):
    return d - length * round(d / length)


def check_binary_collisions(init, final, case):
    """Each pair conserves momentum and angular momentum and separates; a
    head-on pair rebounds with the input coefficient of restitution."""
    g = case.grid
    length = (g.lx, g.ly, g.lz)
    erest = MATERIAL_EREST.get(case.inp.get(("PICL", "MATERIAL")),
                               float(case.inp.get(("PICL", "EREST")) or 0.7))
    p0 = {int(k): v for k, v in init["particles"].items()}
    p1 = {int(k): v for k, v in final["particles"].items()}
    errors = []
    for k in range(1, len(p0) // 2 + 1):
        a, b = 2 * k - 1, 2 * k
        m = {i: p0[i]["rhop"] * p0[i]["volp"] for i in (a, b)}
        inertia = {i: m[i] * p0[i]["dp"] ** 2 / 10.0 for i in (a, b)}

        def vel(p, i):
            return [p[i][c] for c in VEL]

        def sep(p):
            return [_min_image(p[b][ax] - p[a][ax], length[l]) for l, ax in enumerate("xyz")]

        def momentum(p):
            return [m[a] * va + m[b] * vb for va, vb in zip(vel(p, a), vel(p, b))]

        def ang_mom(p):
            # about the centre of mass: reduced-mass orbital term plus spins
            d = sep(p)
            dv = [vb - va for va, vb in zip(vel(p, a), vel(p, b))]
            mu = m[a] * m[b] / (m[a] + m[b])
            orb = [mu * (d[1] * dv[2] - d[2] * dv[1]), mu * (d[2] * dv[0] - d[0] * dv[2]),
                   mu * (d[0] * dv[1] - d[1] * dv[0])]
            return [o + sum(inertia[i] * p[i][SPIN[l]] for i in (a, b))
                    for l, o in enumerate(orb)]

        scale = sum(m[i] * sum(v * v for v in vel(p0, i)) ** 0.5 for i in (a, b))
        dmom = max(abs(x - y) for x, y in zip(momentum(p1), momentum(p0)))
        if dmom > COLL_MOM_RTOL * scale:
            errors.append("pair %d: momentum changed by %.2e of sum |m v|" % (k, dmom / scale))

        d0, d1 = sep(p0), sep(p1)
        dist0 = math.sqrt(sum(x * x for x in d0))
        n0 = [x / dist0 for x in d0]
        dv0 = [vb - va for va, vb in zip(vel(p0, a), vel(p0, b))]
        dv1 = [vb - va for va, vb in zip(vel(p1, a), vel(p1, b))]
        lscale = (m[a] * m[b] / (m[a] + m[b])) * dist0 * math.sqrt(sum(x * x for x in dv0))
        dl = max(abs(x - y) for x, y in zip(ang_mom(p1), ang_mom(p0)))
        if dl > COLL_ANGMOM_RTOL * lscale:
            errors.append("pair %d: angular momentum changed by %.2e of mu*d*|dv|" % (k, dl / lscale))

        dist1 = math.sqrt(sum(x * x for x in d1))
        dp_mean = 0.5 * (p0[a]["dp"] + p0[b]["dp"])
        vn1 = sum(x * y for x, y in zip(dv1, d1)) / dist1
        if dist1 <= dp_mean or vn1 <= 0.0:
            errors.append("pair %d: never collided or still in contact (distance %.3g dp, "
                          "normal speed %.3g m/s)" % (k, dist1 / dp_mean, vn1))
            continue
        vn0 = sum(x * y for x, y in zip(dv0, n0))
        head_on = math.sqrt(max(0.0, sum(x * x for x in dv0) - vn0 * vn0)) < 1e-6 * abs(vn0)
        if head_on:
            e = vn1 / -vn0
            if abs(e - erest) > COLL_E_RTOL * erest:
                errors.append("pair %d: restitution %.5f, input %.3f" % (k, e, erest))
    return errors


WALL_E_TOL = 0.035


def check_wall_collisions(init, final, case):
    """Every particle that reaches a wall of the box rebounds from it and ends
    inside the box, clear of the wall. A particle that hits a single wall
    rebounds with normal restitution within WALL_E_TOL of the input; at an
    edge or corner each wall's friction (COLLISIONS >= 2) also slows the
    motion towards the other walls, so only the rebound is checked there."""
    g = case.grid
    lo = (g.x0, g.y0, g.z0)
    hi = (g.x0 + g.lx, g.y0 + g.ly, g.z0 + g.lz)
    erest = float(case.inp.get(("PICL", "EREST"), 0.7))
    t_end = float(case.inp[("TIMESTEP", "MAXTIME")])
    p1 = final["particles"]
    errors = []
    for pid, p in sorted(init["particles"].items(), key=lambda kv: int(kv[0])):
        r = 0.5 * p["dp"]
        q = p1.get(pid)
        if q is None:
            errors.append("particle %s lost" % pid)
            continue
        hits = []
        for k, ax in enumerate("xyz"):
            v0 = p[VEL[k]]
            gap0 = (hi[k] - p[ax]) if v0 > 0 else (p[ax] - lo[k])
            if v0 != 0.0 and gap0 - r <= abs(v0) * t_end:
                hits.append(k)
        for k in hits:
            ax = "xyz"[k]
            v0 = p[VEL[k]]
            e = -q[VEL[k]] / v0
            if e <= 0.0 or (len(hits) == 1 and abs(e - erest) > WALL_E_TOL):
                errors.append("particle %s, %s wall: restitution %.4f, input %.3f"
                              % (pid, ax, e, erest))
            gap1 = (hi[k] - q[ax]) if v0 > 0 else (q[ax] - lo[k])
            if gap1 < (1.0 - 1e-3) * r:
                errors.append("particle %s ends %.3g radii from the %s wall (outside if < 0)"
                              % (pid, gap1 / r, ax))
    return errors


# A plane shock between slip walls stays uniform across y-z: the four particles'
# feedback gives 2e-4, zeroed gradients near the walls gave 2e-2 (e7daa9b).
PLANAR_RTOL = 2e-3


def check_planar(init, final, case):
    """Gas density and energy are uniform in each x-column of cells."""
    dx = case.grid.lx / case.grid.nx
    errors = []
    for name, label in (("q1", "density"), ("q5", "energy")):
        cols = {}
        for region, gas in final["gas"].items():
            for v, xc in zip(gas[name], final["_centroids"][region]):
                cols.setdefault(int(round((xc[0] - case.grid.x0) / dx - 0.5)), []).append(v)
        worst = max(((max(c) - min(c)) / max(abs(v) for v in c), i) for i, c in cols.items())
        if worst[0] > PLANAR_RTOL:
            errors.append("%s varies by %.2e across y-z in x-column %d" % ((label,) + worst))
    return errors


def check_uniform_gas_cells(init, final, case):
    """Density, velocity and energy each have one value across all cells."""
    values = {name: [v for g in final["gas"].values() for v in g[name]]
              for name in ("q1", "q2", "q3", "q4", "q5")}
    speed = max(abs(v) for name in ("q2", "q3", "q4") for v in values[name]) or 1.0
    scales = {"q1": max(values["q1"]), "q2": speed, "q3": speed, "q4": speed,
              "q5": max(values["q5"])}
    errors = []
    for name, vals in values.items():
        spread = (max(vals) - min(vals)) / scales[name]
        if spread > 1.0e-9:
            errors.append("%s varies across cells by %.2e of its scale" % (name, spread))
    return errors


# Gas z velocity in a 2D run: round-off only
IN_PLANE_GAS_W = 1e-12


def check_in_plane(init, final, case):
    """DIMENS 2: particles stay on the mid-plane with vz = 0 and spin only about
    z, and the gas has no z velocity."""
    g = case.grid
    zmid = g.z0 + 0.5 * g.lz
    errors = []
    for pid, p in sorted(final["particles"].items(), key=lambda kv: int(kv[0])):
        if abs(p["z"] - zmid) > 1e-6 * g.lz:
            errors.append("particle %s left the mid-plane: z = %.10g" % (pid, p["z"]))
        for name in ("vp_z", "omp_x", "omp_y"):
            if p.get(name, 0.0) != 0.0:
                errors.append("particle %s has %s = %.3e" % (pid, name, p[name]))
    wmax = max((abs(v) for gas in final["gas"].values() for v in gas["q4"]), default=0.0)
    if wmax > IN_PLANE_GAS_W:
        errors.append("gas z velocity %.3e m/s" % wmax)
    return errors


def check_fluctuations_active(init, final, case):
    """Every particle must feel a nonzero force fluctuation at the end; a zero
    noise amplitude (no neighbours, no velocity spread) would test nothing."""
    quiet = [pid for pid, p in final["particles"].items()
             if all(p.get("Ffluct_" + c, 0.0) == 0.0 for c in "xyz")]
    if quiet:
        return ["%d of %d particles have no force fluctuation (e.g. particle %s)"
                % (len(quiet), len(final["particles"]), quiet[0])]
    return []



def check_particles_spin(init, final, case):
    """Guards the torque and lift cases against a run where nothing spins."""
    spinning = any(p[c] != 0.0 for p in final["particles"].values() for c in SPIN)
    return [] if spinning else ["no particle spins; the case tests nothing"]


def _gas_viscosity(case):
    """Sutherland viscosity of the uniform gas (INITFLOW RVAL2, RVAL4); reference
    values and gas constant of the template deck."""
    temp = float(case.inp[("INITFLOW", "RVAL4")]) / (
        float(case.inp[("INITFLOW", "RVAL2")]) * 1004.64 * (1.0 - 1.0 / 1.4))
    return 1.716e-5 * (temp / 273.15) ** 1.5 * (273.15 + 110.4) / (temp + 110.4)


SPIN_DECAY_RTOL = 1e-6


def check_spin_decay(init, final, case):
    """Spin of a free particle from the first dump to the last against the Stokes torque
    pi mu d^3 omega: omega decays as exp(-60 mu t/(rho_p d^2))."""
    mu, rho = _gas_viscosity(case), float(case.inp[("INITFLOW", "RVAL2")])
    dt = final["time"] - final["_first"]["time"]
    errors = []
    for pid, p in sorted(final["particles"].items(), key=lambda kv: int(kv[0])):
        w0 = [final["_first"]["particles"][pid][c] for c in SPIN]
        mag = math.sqrt(sum(w * w for w in w0))
        re_rot = rho * p["dp"] ** 2 * mag / (4.0 * mu)
        if not 0.01 < re_rot < 1.0:
            errors.append("particle %s: rotational Re %.3g outside the Stokes range" % (pid, re_rot))
            continue
        decay = math.exp(-60.0 * mu * dt / (p["rhop"] * p["dp"] ** 2))
        err = max(abs(p[c] - decay * w) for c, w in zip(SPIN, w0)) / mag
        if err > SPIN_DECAY_RTOL:
            errors.append("particle %s: spin off the Stokes decay by %.2e" % (pid, err))
    return errors


MAGNUS_RTOL = 1e-5


def check_magnus_lift(init, final, case):
    """Velocity change of a free spinning particle from the first dump to the last against
    the Magnus lift C_L (pi/8) rho d^3 (slip x omega), Loth & Dorgan (2009), integrated
    here with the spin's Stokes decay."""
    mu, rho = _gas_viscosity(case), float(case.inp[("INITFLOW", "RVAL2")])
    u_gas = (float(case.inp[("INITFLOW", "RVAL3")]), 0.0, 0.0)
    dt = final["time"] - final["_first"]["time"]
    errors, largest = [], 0.0
    for pid, p in sorted(final["particles"].items(), key=lambda kv: int(kv[0])):
        before, dp = final["_first"]["particles"][pid], p["dp"]
        v0, w0 = [before[c] for c in VEL], [before[c] for c in SPIN]
        rate = 60.0 * mu / (p["rhop"] * dp ** 2)

        def accel(t, v):
            s = [a - b for a, b in zip(u_gas, v)]
            w = [c * math.exp(-rate * t) for c in w0]
            smag, wmag = (math.sqrt(sum(c * c for c in a)) for a in (s, w))
            cl = 1.0 - (0.675 + 0.15 * (1.0 + math.tanh(0.28 * (wmag * dp / smag - 2.0)))) \
                * math.tanh(0.18 * math.sqrt(rho * smag * dp / mu))
            k = cl * 0.75 * rho / p["rhop"]
            return [k * (s[1] * w[2] - s[2] * w[1]), k * (s[2] * w[0] - s[0] * w[2]),
                    k * (s[0] * w[1] - s[1] * w[0])]

        v, n = list(v0), 100
        h = dt / n
        for m in range(n):
            t = m * h
            k1 = accel(t, v)
            k2 = accel(t + h / 2, [a + h / 2 * b for a, b in zip(v, k1)])
            k3 = accel(t + h / 2, [a + h / 2 * b for a, b in zip(v, k2)])
            k4 = accel(t + h, [a + h * b for a, b in zip(v, k3)])
            v = [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(v, k1, k2, k3, k4)]
        gain = math.sqrt(sum((a - b) ** 2 for a, b in zip(v, v0)))
        largest = max(largest, gain)
        err = math.sqrt(sum((p[c] - a) ** 2 for c, a in zip(VEL, v)))
        if err > MAGNUS_RTOL * max(gain, 1e-3):
            errors.append("particle %s: velocity change off the Magnus lift by %.2e of %.3g m/s"
                          % (pid, err / max(gain, 1e-3), gain))
    if largest < 1e-3:
        errors.append("largest velocity change %.2e m/s; the case tests nothing" % largest)
    return errors


AXIS_RTOL = 1e-9


def check_axis_symmetry(init, final, case):
    """Particles 1, 2, 3 start alike along x, y, z: same temperature at the end and the
    same velocity, its components turned with the direction (x, y, z) -> (y, z, x)."""
    p = [final["particles"][k] for k in sorted(final["particles"], key=int)]
    speed = p[0][VEL[0]]
    errors = []
    for k in range(3):
        for l in range(3):
            same = p[0][VEL[(l - k) % 3]]
            if abs(p[k][VEL[l]] - same) > AXIS_RTOL * abs(speed):
                errors.append("particle along %s: %s = %.12g, from the one along x %.12g"
                              % ("xyz"[k], VEL[l], p[k][VEL[l]], same))
        if abs(p[k]["Tp"] - p[0]["Tp"]) > AXIS_RTOL * p[0]["Tp"]:
            errors.append("particle along %s: Tp %.12g, along x %.12g"
                          % ("xyz"[k], p[k]["Tp"], p[0]["Tp"]))
    return errors


def _rot_z(v, deg):
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    return (c * v[0] - s * v[1], s * v[0] + c * v[1], v[2])


def _pos_vel(p):
    return (p["x"], p["y"], p["z"]), (p["vp_x"], p["vp_y"], p["vp_z"])


def _dist(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


# points.dat holds 10 digits, so a twin starts ~1e-12 m from the exact copy;
# the contacts carry that to ~1e-7 m/s
TWIN_XTOL, TWIN_VTOL = 1.0e-10, 1.0e-5


def check_cradle_twin(init, final, case):
    """The second half of the particles is the first half moved away from the
    periodic boundary (case.twin); every particle must end where its twin ends,
    moved back (the first half through the boundary: any of its periodic
    images). Collisions only, so exact to round-off."""
    kind, move, period = case.twin
    parts = final["particles"]
    ids = sorted(parts)
    half = len(ids) // 2
    errors = []
    for a_id, b_id in zip(ids[:half], ids[half:]):
        xa, va = _pos_vel(parts[a_id])
        xb, vb = _pos_vel(parts[b_id])
        if kind == "rotate":
            xb, vb = _rot_z(xb, -move), _rot_z(vb, -move)
            images = [(_rot_z(xa, m * period), _rot_z(va, m * period)) for m in (-1, 0, 1)]
        else:
            xb = tuple(x - d for x, d in zip(xb, move))
            images = []
            for mx in (-1, 0, 1):
                for my in (-1, 0, 1):
                    for mz in (-1, 0, 1):
                        shift = (mx * period[0], my * period[1], mz * period[2])
                        images.append((tuple(x + s for x, s in zip(xa, shift)), va))
        x_img, v_img = min(images, key=lambda im: _dist(im[0], xb))
        dx, dv = _dist(x_img, xb), _dist(v_img, vb)
        if dx > TWIN_XTOL or dv > TWIN_VTOL:
            errors.append("particle %d vs its twin %d: |dx| %.2e m, |dv| %.2e m/s"
                          % (a_id, b_id, dx, dv))
    return errors


def check_ballistic_periodic(init, final, case):
    """No forces: every particle moves on a straight line, brought back into
    the sector by the rotational periodicity (a sector grid) and into
    z0 <= z < z1 by the linear one (sector grid with nz > 1, z periodic)."""
    g = case.grid
    t = final["time"] - init["time"]
    errors = []
    for pid, p0 in init["particles"].items():
        x0, v0 = _pos_vel(p0)
        x = [a + b * t for a, b in zip(x0, v0)]
        v = list(v0)
        if not g.full:
            theta = math.degrees(math.atan2(x[1], x[0])) - g.theta0
            k = math.floor(theta / g.angle)
            x, v = list(_rot_z(x, -k * g.angle)), list(_rot_z(v, -k * g.angle))
        if g.nz > 1:
            lz = g.z[1] - g.z[0]
            x[2] = g.z[0] + (x[2] - g.z[0]) % lz
        xf, vf = _pos_vel(final["particles"][pid])
        dx, dv = _dist(x, xf), _dist(v, vf)
        if dx > 1.0e-11 or dv > 1.0e-8:
            errors.append("particle %d: |x - straight path| %.2e m, |v - v0| %.2e m/s"
                          % (pid, dx, dv))
    return errors


def check_ballistic_box(init, final, case):
    """No forces: every particle moves on a straight line, brought back into
    the periodic box."""
    g = case.grid
    lo, length = (g.x0, g.y0, g.z0), (g.lx, g.ly, g.lz)
    t = final["time"] - init["time"]
    errors = []
    for pid, p0 in init["particles"].items():
        x0, v0 = _pos_vel(p0)
        x = [lo[i] + (x0[i] + v0[i] * t - lo[i]) % length[i] for i in range(3)]
        xf, vf = _pos_vel(final["particles"][pid])
        dx, dv = _dist(x, xf), _dist(v0, vf)
        if dx > 1.0e-11 or dv > 1.0e-8:
            errors.append("particle %d: |x - straight path| %.2e m, |v - v0| %.2e m/s"
                          % (pid, dx, dv))
    return errors


# Quarter against the full cylinder: equal to round-off on this mesh (measured
# 3e-15); larger meshes can differ by the rank-count dependence of the
# projection box (up to 3e-3 in phi), which this case does not have
QUARTER_GAS_RTOL, QUARTER_PHI_RTOL = 1.0e-8, 1.0e-8
QUARTER_FIELDS = {"x": 1e-12, "y": 1e-12, "rho_g": QUARTER_GAS_RTOL,
                  "c_g": QUARTER_GAS_RTOL, "ug_x": QUARTER_GAS_RTOL,
                  "ug_y": QUARTER_GAS_RTOL, "dpdx_g": QUARTER_GAS_RTOL,
                  "dpdy_g": QUARTER_GAS_RTOL, "phi_p": QUARTER_PHI_RTOL}


def compare_quarter_full(quarter, full, label):
    """Particle k of the quarter against particle 4k-3 of the full cylinder
    (its unrotated copy), relative to each field's largest value."""
    errors = []
    qp, fp = quarter["particles"], full["particles"]
    for name, rtol in QUARTER_FIELDS.items():
        values = [p[name] for p in fp.values() if name in p]
        if not values:
            continue
        scale = max(abs(v) for v in values) or 1.0
        if name in ("x", "y"):
            scale = 1.0
        worst = max(abs(p[name] - fp[4 * k - 3][name]) / scale
                    for k, p in qp.items() if name in p)
        if worst > rtol:
            errors.append("%s differs from %s by %.2e (relative to its largest value; "
                          "allowed %.0e)" % (name, label, worst, rtol))
    return errors

PHYSICS = {
    "cradle_twin": check_cradle_twin,
    "ballistic_periodic": check_ballistic_periodic,
    "in_plane": check_in_plane,
    "quiescent": check_quiescent,
    "inflow_fills": check_inflow_fills,
    "inflow_total_enthalpy": check_inflow_total_enthalpy,
    "backflow_drains": check_backflow_drains,
    "mass": check_mass,
    "momentum": check_momentum,
    "energy": check_energy,
    "gas_energy": check_gas_energy,
    "particles_moved": check_particles_moved,
    "ballistic_box": check_ballistic_box,
    "particles_heat_exchange": check_particles_heat_exchange,
    "linear_interp": check_linear_interp,
    "projection_shape": check_projection_shape,
    "collision_pairs": check_collision_pairs,
    "binary_collisions": check_binary_collisions,
    "wall_collisions": check_wall_collisions,
    "fluctuations_active": check_fluctuations_active,
    "planar": check_planar,
    "uniform_gas_cells": check_uniform_gas_cells,
    "linear_grad_rhog": check_linear_grad_rhog,
    "pg_impulse": check_pg_impulse,
    "particles_spin": check_particles_spin,
    "spin_decay": check_spin_decay,
    "magnus_lift": check_magnus_lift,
    "axis_symmetry": check_axis_symmetry,
}
