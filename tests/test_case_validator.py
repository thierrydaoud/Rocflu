#!/usr/bin/env python3
"""Tests of utilities/scripts/case_validator.py (no cluster needed).

    python3 tests/test_case_validator.py

Each test writes the template input (tests/templates/rectshktb.inp) with a
few changes and a points.dat into a temporary directory and checks the
errors the validator reports.
"""

import os
import re
import shutil
import sys
import tempfile
import unittest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TESTS_DIR)
sys.path.insert(0, os.path.join(TESTS_DIR, "..", "utilities", "scripts"))

import case_validator                          # noqa: E402
from rocpicl_tests.case import bc_text, edit_inp   # noqa: E402

with open(os.path.join(TESTS_DIR, "templates", "rectshktb.inp")) as f:
    TEMPLATE = f.read()
with open(os.path.join(TESTS_DIR, "templates", "rectshktb.bc")) as f:
    TEMPLATE_BC = f.read()

# Two particles (x y z vx vy vz dp), one with an initial velocity
POINTS = "! test\n2\n0.001 0.002 0.003 0 0 0 1e-4\n0.004 0.005 0.006 1.0 0.0 0.0 1e-4\n"


def write_box_grid(path, lo, hi, fmt="%16.9E"):
    """The vertex part of a CENTAUR ASCII grid: the 8 corners of a box,
    coordinates written with fmt."""
    corners = [(x, y, z) for x in (lo, hi) for y in (lo, hi) for z in (lo, hi)]
    with open(path, "w") as f:
        f.write("box\n%16d\n" % len(corners))
        for axis in range(3):
            values = [c[axis] for c in corners]
            for i in range(0, len(values), 5):
                f.write("".join(fmt % v for v in values[i:i + 5]) + "\n")


def write_patch_grid(path, faces):
    """A CENTAUR ASCII grid with no cells and len(faces) patches; faces[i] is
    the number of triangles of patch i + 1 (0: an empty patch)."""
    def block(values):
        return "".join("".join("%16d" % v for v in values[i:i + 10]) + "\n"
                       for i in range(0, len(values), 10))
    ends = [sum(faces[:i + 1]) for i in range(len(faces))]
    with open(path, "w") as f:
        f.write("patches\n%16d\n" % 1)
        f.write(("%16.9E\n" % 0.0) * 3 + block([0]))
        f.write(("%16d\n" % 0) * 4)
        f.write("%16d\n" % len(faces))
        f.write(block([1] * len(faces)) + block(ends) + block([0] * len(faces)))


def write_hex_grid(path, nz, lz=1.0):
    """A complete CENTAUR ASCII grid: one column of nz hexahedra, patches 1-6 are
    x-, x+, y-, y+, z-, z+."""
    def block(values):
        return "".join("".join("%16d" % v for v in values[i:i + 10]) + "\n"
                       for i in range(0, len(values), 10))

    def reals(values):
        return "".join("".join("%16.9E" % v for v in values[i:i + 5]) + "\n"
                       for i in range(0, len(values), 5))
    corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
    vid = lambda c, k: 4 * k + c + 1
    x = [float(corners[c][0]) for k in range(nz + 1) for c in range(4)]
    y = [float(corners[c][1]) for k in range(nz + 1) for c in range(4)]
    z = [lz * k / nz for k in range(nz + 1) for c in range(4)]
    hexes = [[vid(c, k) for c in range(4)] + [vid(c, k + 1) for c in range(4)]
             for k in range(nz)]
    side = lambda a, b: [[vid(a, k), vid(b, k), vid(b, k + 1), vid(a, k + 1)] for k in range(nz)]
    quads = (side(3, 0) + side(1, 2) + side(0, 1) + side(2, 3)
             + [[vid(c, 0) for c in range(4)]] + [[vid(c, nz) for c in range(4)]])
    ends = [nz, 2 * nz, 3 * nz, 4 * nz, 4 * nz + 1, 4 * nz + 2]
    with open(path, "w") as f:
        f.write("grid\n%16d\n" % len(x) + reals(x) + reals(y) + reals(z) + block([0] * len(x)))
        f.write("%16d\n" % 0)
        f.write("%16d\n" % nz)
        for corner in range(8):
            f.write(block([h[corner] for h in hexes]))
        f.write(block([0] * nz))
        f.write("%16d\n%16d\n" % (0, 0))
        f.write("%16d\n" % 6 + block([1] * 6) + block([0] * 6) + block(ends))
        f.write("".join("patch%d\n" % p for p in range(1, 7)))
        f.write("%16d\n" % 0)
        f.write("%16d\n" % len(quads))
        for corner in range(4):
            f.write(block([q[corner] for q in quads]))
        f.write(block([1] * len(quads)))


class CaseValidatorTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir)

    def errors(self, overrides=None, text=None, files=("points.dat",), points=POINTS,
               grid=None, grid_format="%16.9E", bc=TEMPLATE_BC, patches=None):
        """Errors for the template with {(SECTION, KEY): value} changes, or
        for the given input text, with the given files in the case directory
        (points.dat holds `points`; a grid file is written when grid is a
        (min, max) box, or with the patches of write_patch_grid; the .bc file
        holds `bc`, none when it is None)."""
        if text is None:
            text = edit_inp(TEMPLATE, overrides or {})
        inp = os.path.join(self.dir, "case.inp")
        with open(inp, "w") as f:
            f.write(text)
        if bc is not None:
            with open(os.path.join(self.dir, "case.bc"), "w") as f:
                f.write(bc)
        if patches:
            write_patch_grid(os.path.join(self.dir, "case.hyb.asc"), patches)
        for name in files:
            with open(os.path.join(self.dir, name), "w") as f:
                f.write(points if name == "points.dat" else "")
        if grid:
            write_box_grid(os.path.join(self.dir, "case.hyb.asc"), *grid, fmt=grid_format)
        return case_validator.validate(inp)

    def assertError(self, errors, *words):
        """One of the errors contains all the words."""
        self.assertTrue(any(all(w in e for w in words) for e in errors),
                        "no error with %s in:\n  %s" % (words, "\n  ".join(errors)))

    # -- accepted cases ----------------------------------------------------------

    def test_template_is_fine(self):
        self.assertEqual(self.errors(), [])

    def test_pseudo_turbulence_with_what_it_needs(self):
        for heattransfer in (0, 2):
            self.assertEqual(self.errors({("PICL", "PSEUDOTURB"): 1, ("PICL", "QSFLUCT"): 1,
                                          ("PICL", "HEATTRANSFER"): heattransfer}), [])
        self.assertEqual(self.errors({("PICL", "PSEUDOTURB"): 2, ("PICL", "QSFLUCT"): 1,
                                      ("PICL", "HEATTRANSFER"): 5}), [])

    def test_unused_parameters_left_in_the_file(self):
        # Collisions off: KSP and EREST are not read, any value is fine
        self.assertEqual(self.errors({("PICL", "KSP"): -5, ("PICL", "EREST"): 3,
                                      ("PICL", "QSFLUCTFILT"): 7}), [])

    def test_particles_off_skips_model_checks(self):
        self.assertEqual(self.errors({("PICL", "USED"): 0, ("PICL", "QSFORCE"): 0,
                                      ("PICL", "QSFLUCT"): 1}, files=()), [])

    # -- keys ----------------------------------------------------------------------

    def test_removed_keys(self):
        for key, words in (("FILTERWIDTH 0.002", ("FILTERWIDTH", "remove")),
                           ("STATIONARY 1", ("VELOCITYMODEL 0",)),
                           ("REACTIVE 0", ("burn-rate",)),
                           ("ANGULARPERIODIC 0", ("periodic patches", ".bc")),
                           ("PERIODICX 1", ("PERIODICX", "periodic patches")),
                           ("OUTGAS 1", ("GAS_WRT",))):
            text = TEMPLATE.replace("# PICL\n", "# PICL\n%s\n" % key)
            self.assertError(self.errors(text=text), *words)

    def test_unknown_key_with_hint(self):
        text = TEMPLATE.replace("# PICL\n", "# PICL\nQSFLUC 1\n")
        self.assertError(self.errors(text=text), "unknown key QSFLUC", "QSFLUCT")

    def test_key_after_a_space_is_ignored_by_rocflu(self):
        text = TEMPLATE.replace("\nPGFORCE", "\n  PGFORCE")
        self.assertError(self.errors(text=text), "PGFORCE starts with a space")

    def test_key_given_twice(self):
        text = TEMPLATE.replace("# PICL\n", "# PICL\nQSFORCE 1\n")
        self.assertError(self.errors(text=text), "QSFORCE is given twice")

    def test_key_order_is_free(self):
        # A key that starts with another key may come before it
        lines = TEMPLATE.split("\n")
        moved = next(line for line in lines if line.startswith("QSFLUCTFILT "))
        lines.remove(moved)
        text = "\n".join(lines).replace("# PICL\n", "# PICL\n%s\n" % moved)
        self.assertLess(text.index("QSFLUCTFILT "), text.index("QSFLUCT "))
        self.assertEqual(self.errors(text=text), [])

    # -- values --------------------------------------------------------------------

    def test_flag_out_of_range(self):
        self.assertError(self.errors({("PICL", "QSFORCE"): 7}), "QSFORCE 7", "from 0 to 3")
        self.assertError(self.errors({("PICL", "VELOCITYMODEL"): 2}), "VELOCITYMODEL 2")

    def test_flag_must_be_whole(self):
        self.assertError(self.errors({("PICL", "QSFORCE"): 2.5}), "whole number")

    def test_collision_parameters(self):
        self.assertError(self.errors({("PICL", "COLLISIONS"): 1, ("PICL", "EREST"): 0}),
                         "EREST")
        self.assertError(self.errors({("PICL", "COLLISIONS"): 1, ("PICL", "KSP"): 0}),
                         "KSP")
        text = edit_inp(TEMPLATE, {("PICL", "COLLISIONS"): 1}).replace("\nKSP ", "\n!KSP ")
        self.assertError(self.errors(text=text), "KSP must be given")

    def test_temperature_needed(self):
        self.assertError(self.errors({("PICL", "TEMP"): 0}), "TEMP")

    def test_particle_material_needed(self):
        self.assertError(self.errors({("PICL", "DENSITY"): 0}), "DENSITY 0")
        text = TEMPLATE.replace("\nSPECIFICHEAT", "\n!SPECIFICHEAT")
        self.assertError(self.errors(text=text), "SPECIFICHEAT 0", "replaced SPHT")

    # -- combinations ----------------------------------------------------------------

    def test_fluctuations_need_quasi_steady_force(self):
        self.assertError(self.errors({("PICL", "QSFORCE"): 0, ("PICL", "QSFLUCT"): 1}),
                         "QSFLUCT 1 needs a quasi-steady force")

    def test_pseudo_turbulence_needs(self):
        errors = self.errors({("PICL", "PSEUDOTURB"): 1, ("PICL", "QSFLUCT"): 0})
        self.assertError(errors, "PSEUDOTURB 1 needs QSFLUCT 1")
        for heattransfer in (0, 2):
            self.assertError(self.errors({("PICL", "PSEUDOTURB"): 2, ("PICL", "QSFLUCT"): 1,
                                          ("PICL", "HEATTRANSFER"): heattransfer}),
                             "PSEUDOTURB 2 needs HEATTRANSFER 5")
        for qsforce in (0, 1, 2):
            self.assertError(self.errors({("PICL", "PSEUDOTURB"): 1, ("PICL", "QSFLUCT"): 1,
                                          ("PICL", "HEATTRANSFER"): 2,
                                          ("PICL", "QSFORCE"): qsforce}),
                             "PSEUDOTURB 1 needs QSFORCE 3")

    def test_old_fluctuation_numbering(self):
        self.assertError(self.errors({("PICL", "QSFLUCT"): 2}),
                         "QSFLUCT 2 (Osnes) is now QSFLUCT 1")

    def test_unsteady_heat_transfer_needs_history(self):
        text = TEMPLATE.replace("# PICL\n", "# PICL\nDU HEATTRANSFER 1\n")
        self.assertError(self.errors(text=text), "DU HEATTRANSFER 1 needs VISCOUSUNSTEADY")

    def test_viscous_unsteady_steps(self):
        self.assertError(self.errors({("PICL", "VISCOUSUNSTEADY"): 1, ("PICL", "VUSTEPS"): 0}),
                         "VUSTEPS")

    def test_fixed_particles_cannot_collide(self):
        self.assertError(self.errors({("PICL", "VELOCITYMODEL"): 0, ("PICL", "COLLISIONS"): 1}),
                         "VELOCITYMODEL 0")

    def test_binary_added_mass_accepted(self):
        self.assertEqual(self.errors({("PICL", "AMFORCE"): 2}), [])

    def test_gaussian_fluctuation_filter_not_validated(self):
        self.assertError(self.errors({("PICL", "QSFLUCT"): 1, ("PICL", "QSFLUCTFILT"): 1}),
                         "QSFLUCTFILT 1", "not validated")
        self.assertEqual(self.errors({("PICL", "QSFLUCT"): 1, ("PICL", "QSFLUCTFILT"): 0}), [])

    # -- other sections and files -------------------------------------------------------

    def test_runge_kutta_scheme(self):
        self.assertError(self.errors({("TIMESTEP", "RKSCHEME"): 1}), "RKSCHEME 2", "now 1")
        text = TEMPLATE.replace("\nRKSCHEME", "\n!RKSCHEME")
        self.assertError(self.errors(text=text), "RKSCHEME 2", "not given")

    def test_viscosity_needed(self):
        text = TEMPLATE.replace("\nVISCOSITY", "\n!VISCOSITY")
        self.assertError(self.errors(text=text), "VISCOSITY")

    # -- points.dat ------------------------------------------------------------------

    def test_points_old_format_with_material(self):
        old = "2\nAL 0.001 0.002 0.003 1e-4\nAL 0.004 0.005 0.006 1e-4\n"
        self.assertError(self.errors(points=old), "points.dat:2", "material name was removed")
        short = "1\n0.001 0.002 0.003 1e-4\n"
        self.assertError(self.errors(points=short), "points.dat:2", "velocity now comes before dp")

    def test_points_count_and_lines(self):
        line = "0.001 0.002 0.003 0 0 0 1e-4\n"
        self.assertError(self.errors(points="3\n" + line), "3 particles announced", "only 1")
        self.assertError(self.errors(points="1\n" + line + line),
                         "1 line after the 1 particles")
        self.assertError(self.errors(points="1\n0.001 0.002 0.003 1.0 0 1e-4\n"),
                         "points.dat:2", "6 entries")
        self.assertError(self.errors(points="1\n0.001 0.002 0.003 0 0 0 0\n"), "diameter 0")
        self.assertError(self.errors(points="x\n"), "number of particles")

    def test_points_in_the_domain(self):
        self.assertEqual(self.errors(grid=(0.0, 0.01)), [])
        self.assertError(self.errors(grid=(0.0, 0.005)), "points.dat:4",
                         "outside the fluid domain")

    def test_grid_field_width(self):
        # E16.9 (negative values fill the field) and full-precision E24.16
        for fmt in ("%16.9E", "%24.16E"):
            self.assertEqual(self.errors(grid=(-0.01, 0.01), grid_format=fmt), [])
            self.assertError(self.errors(grid=(-0.01, 0.005), grid_format=fmt),
                             "points.dat:4", "outside the fluid domain")
        self.assertError(self.errors(grid=(-0.01, 0.01), grid_format="%20.12E"),
                         "case.hyb.asc", "16 or 24 characters", "has 100 characters")

    def test_species_and_mixtures_disabled(self):
        self.assertError(self.errors({("SPECIES", "USED"): 1}), "species transport is disabled")
        self.assertError(self.errors({("MIXTURE", "GASMODEL"): 7}), "GASMODEL 7")
        self.assertError(self.errors({("PICL", "USED"): 0, ("MIXTURE", "GASMODEL"): 3},
                                     files=()), "GASMODEL 3")

    def test_material_section_rejected(self):
        material = "# MATERIAL\nNAME AL\nPHASE S\nDENS 2520.0\nMOLW 1\nSPHT 840.0\n#\n\n"
        text = TEMPLATE.replace("# PICL\n", material + "# PICL\n", 1)
        line = text[:text.index("# MATERIAL")].count("\n") + 1
        errors = self.errors(text=text)
        self.assertEqual(len(errors), 1, errors)
        self.assertError(errors, "case.inp:%d" % line, "# MATERIAL", "DENSITY", "SPECIFICHEAT")

    def test_files_in_case_directory(self):
        self.assertError(self.errors(files=()), "no points.dat")
        self.assertError(self.errors(files=("points.dat", "filein.vtk")), "filein.vtk")

    def test_files_of_an_earlier_run(self):
        # They do not matter: a new run removes them
        self.assertEqual(self.errors(files=("points.dat", "par00002.vtu")), [])

    def test_post_field_keys(self):
        text = TEMPLATE.replace("# POST", "# POST\nTEMPERATURE_WRT 1\nPT_WRT 2", 1)
        errors = self.errors(text=text)
        self.assertError(errors, "PT_WRT", "0 or 1")
        self.assertFalse(any("TEMPERATURE_WRT" in e for e in errors))

    def test_end_of_run_and_start_step(self):
        text = TEMPLATE.replace("# TIMESTEP", "# TIMESTEP\nPRNTENDTIME 2", 1)
        self.assertError(self.errors(text=text), "PRNTENDTIME", "removed")
        text = TEMPLATE.replace("# TIMESTEP", "# TIMESTEP\nSTARTTIME 0.0", 1)
        self.assertError(self.errors(text=text), "STARTTIME", "removed")
        for key in ("WALLTIME", "SAFEWRTIME", "RUNTIME"):
            text = TEMPLATE.replace("# TIMESTEP", "# TIMESTEP\n%s 3600" % key, 1)
            self.assertError(self.errors(text=text), key, "removed")
        text = TEMPLATE.replace("# TIMESTEP", "# TIMESTEP\nFOMWRITIME 1.0E-05", 1)
        self.assertError(self.errors(text=text), "FOMWRITIME", "not used")
        for key in ("MAXTIME", "WRITIME"):
            text = re.sub(r"(?m)^%s .*\n" % key, "", TEMPLATE)
            self.assertError(self.errors(text=text), key, "must be given")

    def test_venkatakrishnan_disabled(self):
        text = re.sub(r"(?m)^RECONST .*$", "RECONST 11", TEMPLATE)
        self.assertError(self.errors(text=text), "RECONST 11", "disabled")
        text = re.sub(r"(?m)^RECONST .*$", "RECONST 10", TEMPLATE)
        self.assertFalse(any("RECONST" in e for e in self.errors(text=text)))

    def test_forces_and_moving_frame_disabled(self):
        # the template has # FORCES with FLAG commented out, and no # MVFRAME
        for flag in (1, 0):
            forces = TEMPLATE.replace("!FLAG       0", "FLAG %d" % flag, 1)
            frame = TEMPLATE + "\n# MVFRAME\nFLAG %d\n#\n" % flag
            for section, text in (("FORCES", forces), ("MVFRAME", frame)):
                errors = self.errors(text=text)
                if flag:
                    self.assertError(errors, "# %s FLAG 1" % section, "disabled")
                else:
                    self.assertFalse(any(section in e for e in errors))
        self.assertEqual(self.errors({("TIMESTEP", "START_STEP"): 0}), [])
        self.assertEqual(self.errors({("TIMESTEP", "START_STEP"): -1}), [])
        self.assertError(self.errors({("TIMESTEP", "START_STEP"): -2}), "START_STEP")
        self.assertError(self.errors({("TIMESTEP", "START_STEP"): 1.5}), "START_STEP")

    # -- the .bc file ----------------------------------------------------------------

    def bc_errors(self, old, new, **kwargs):
        """Errors of the template .bc with `old` replaced by `new`."""
        self.assertIn(old, TEMPLATE_BC)
        return [e for e in self.errors(bc=TEMPLATE_BC.replace(old, new, 1), **kwargs)
                if "case.bc" in e]

    def test_bc_template_and_suite_files_are_fine(self):
        for kind in ("shocktube", "periodic", "closed", "partwall"):
            errors = self.errors(bc=bc_text(kind), patches=[1] * 6)
            self.assertEqual([e for e in errors if "case.bc" in e], [], kind)

    def test_bc_file_missing(self):
        self.assertError(self.errors(bc=None), "no case.bc")

    def test_patch_needs_two_values(self):
        self.assertEqual(self.bc_errors("PATCH      2 2", "PATCH      2 2 ! outflow"), [])
        for line in ("PATCH      2", "PATCH      2 ! outflow"):
            self.assertError(self.bc_errors("PATCH      2 2", line), "PATCH needs two",
                             "PATCH 3 3")
        self.assertError(self.bc_errors("PATCH      2 2", "PATCH      2 1"), "first <= last")

    def test_dimens(self):
        d2 = {("NUMERICS", "DIMENS"): 2}
        virtual = TEMPLATE_BC[:TEMPLATE_BC.index("# BC_PERIODIC\nPATCH    5 5")] + (
            "# BC_VIRTUAL\nPATCH      5 6\nNAME       Z\n#\n\n# END\n")
        # The patch grid is empty, so only the .bc side is checked here
        self.assertEqual([e for e in self.errors(d2, bc=virtual, patches=[1] * 6)
                          if "points.dat" not in e], [])
        self.assertError(self.errors(d2, patches=[1] * 6), "DIMENS 2", "2 # BC_VIRTUAL")
        self.assertError(self.errors({("NUMERICS", "DIMENS"): 3}, bc=virtual, patches=[1] * 6),
                         "DIMENS 3", "0 # BC_VIRTUAL")
        self.assertError(self.errors({("NUMERICS", "DIMENS"): 1}), "particles need DIMENS")
        # Particles on the mid-plane, at rest in z
        def points_errors(line):
            errors = self.errors(d2, bc=virtual, points="! test\n1\n%s\n" % line, grid=(0.0, 1.0))
            return [e for e in errors if "points.dat" in e]
        self.assertEqual(points_errors("0.5 0.5 0.5 1.0 2.0 0 1e-4"), [])
        self.assertEqual(points_errors("0.5 0.5 0.5000001 0 0 0 1e-4"), [])
        self.assertError(points_errors("0.5 0.5 0.3 0 0 0 1e-4"), "DIMENS 2", "mid-plane z = 0.5")
        self.assertError(points_errors("0.5 0.5 0.5 0 0 1.0 1e-4"), "DIMENS 2", "vz 1")

    def dimens_errors(self, dimens, nz, bc):
        """Errors about the dimension of a real one-column grid."""
        write = lambda: write_hex_grid(os.path.join(self.dir, "case.hyb.asc"), nz)
        overrides = {}
        if dimens is not None:
            overrides[("NUMERICS", "DIMENS")] = dimens
        text = edit_inp(TEMPLATE, overrides)
        if dimens is None:
            text = "\n".join(l for l in text.split("\n") if not l.startswith("DIMENS"))
        inp = os.path.join(self.dir, "case.inp")
        with open(inp, "w") as f:
            f.write(text)
        with open(os.path.join(self.dir, "case.bc"), "w") as f:
            f.write(bc)
        with open(os.path.join(self.dir, "points.dat"), "w") as f:
            f.write("! test\n1\n0.5 0.5 0.5 0 0 0 1e-4\n")
        write()
        return case_validator.validate(inp)

    def test_dimens_against_the_grid(self):
        virtual_z = ("# BC_SLIPW\nPATCH      1 4\nNAME       S\n#\n\n"
                     "# BC_VIRTUAL\nPATCH      5 6\nNAME       V\n#\n\n# END\n")
        virtual_y = ("# BC_SLIPW\nPATCH      1 2\nNAME       S\n#\n\n"
                     "# BC_VIRTUAL\nPATCH      3 4\nNAME       V\n#\n\n"
                     "# BC_SLIPW\nPATCH      5 6\nNAME       T\n#\n\n# END\n")
        slip = "# BC_SLIPW\nPATCH      1 6\nNAME       S\n#\n\n# END\n"
        about = lambda e: [m for m in e if "DIMENS" in m or "one cell thick" in m]
        self.assertEqual(about(self.dimens_errors(2, 1, virtual_z)), [])
        self.assertEqual(about(self.dimens_errors(3, 4, slip)), [])
        self.assertEqual(about(self.dimens_errors(None, 4, slip)), [])
        self.assertError(self.dimens_errors(2, 1, virtual_y), "patch 3", "the z faces")
        self.assertError(self.dimens_errors(2, 3, virtual_z), "DIMENS 2", "one cell thick")
        self.assertError(self.dimens_errors(3, 1, slip), "one cell thick", "set DIMENS 2")
        self.assertError(self.dimens_errors(None, 1, slip), "one cell thick", "set DIMENS 2")
        self.assertError(self.dimens_errors(None, 1, virtual_z), "DIMENS 3", "0 # BC_VIRTUAL")

    def test_bc_keys(self):
        self.assertError(self.bc_errors("NSCBCK     0.0", "PRESSURE 1e5"),
                         "unknown key PRESSURE", "PRESS")
        self.assertError(self.bc_errors("NSCBCK     0.0", "MVPATCH 0"), "MVPATCH", "remove")
        self.assertError(self.bc_errors("NSCBCK     0.0", "COUPLED 2"), "COUPLED", "GENX")
        self.assertError(self.bc_errors("NSCBCK     0.0", "  NSCBCK 0.0"), "starts with a space")
        self.assertError(self.bc_errors("NSCBCK     0.0", "NSCBCK 0.0\nNSCBCK 0.1"),
                         "NSCBCK is given twice")
        self.assertError(self.bc_errors("NSCBCK     0.0", "NSCBCK"), "NSCBCK has no number")
        # A key of another section
        self.assertError(self.bc_errors("NSCBCK     0.0", "PARTWALL 1"),
                         "unknown key PARTWALL in # BC_OUTFLOW")

    def test_bc_values(self):
        self.assertError(self.bc_errors("KIND       1", "KIND       2"), "KIND 2", "0 or 1")
        self.assertError(self.bc_errors("REFLECT    0\nTHRUST", "REFLECT    3\nTHRUST"), "REFLECT 3")
        self.assertError(self.bc_errors("TYPE       0", "TYPE       4"), "TYPE 4", "0 or 1 or 2")
        self.assertError(self.bc_errors("ORDER      1", "ORDER      3"), "ORDER 3")

    def test_bc_required_keys(self):
        self.assertError(self.bc_errors("NAME       Absorbing_Wall\n", ""), "needs NAME")
        # Subsonic outflow needs the pressure
        self.assertError(self.bc_errors("TYPE       0", "TYPE       1"), "BC_OUTFLOW needs PRESS")
        self.assertError(self.bc_errors("TEMP            348", "!TEMP            348"),
                         "BC_INFLOW_VELTEMP needs TEMP")
        # ... unless the values come from a file
        self.assertEqual(self.bc_errors("TEMP            348", "DISTRIB 1\n!TEMP 348"), [])

    def test_bc_inflow_normal(self):
        veltemp = TEMPLATE_BC[:TEMPLATE_BC.index("ORDER       2")]
        totang = "# BC_INFLOW_TOTANG\nPATCH 1 1\nNAME Inflow\nTYPE 1\nFIXED 1\nPTOT 2.0E5\nTTOT 364.0\n"
        self.assertError(self.bc_errors(veltemp, totang), "BC_INFLOW_TOTANG needs BETAH")
        # Inflow along the face normal needs no angles
        self.assertEqual(self.bc_errors(veltemp, totang + "NORMAL 1\n"), [])
        self.assertError(self.bc_errors(veltemp, totang + "NORMAL 2\n"), "NORMAL 2")

    def test_bc_sections(self):
        self.assertError(self.bc_errors("# BC_OUTFLOW", "# BC_OUTFLO"),
                         "unknown section # BC_OUTFLO", "BC_OUTFLOW")
        self.assertError(self.bc_errors("# BC_OUTFLOW", "#BC_OUTFLOW"), "one space")
        self.assertError(self.bc_errors("# BC_OUTFLOW", "# BC_INFLOW"), "old name",
                         "BC_INFLOW_TOTANG")
        self.assertError(self.bc_errors("# END", ""), "no '# END'")
        self.assertError(self.bc_errors("# BC_OUTFLOW", "PATCH 2 2\n# BC_OUTFLOW"),
                         "outside any section")

    def test_bc_tbc_piecewise(self):
        tbc = ("# TBC_PIECEWISE\nINFLOW_TOTANG PTOT\nPATCH 1 1\nORDER 1\nNJUMPS 2\n#\n"
               "FRAC 0.5\nTIME 0.0\nFRAC 1.0\nTIME 1.0E-03\n#\n# END")
        self.assertEqual(self.bc_errors("# END", tbc), [])

    def test_section_not_closed(self):
        # The header of the next section closes the one above, which is skipped
        errors = self.bc_errors("REFLECT     0\n#\n", "REFLECT     0\n")
        self.assertError(errors, "# BC_OUTFLOW", "ends the section # BC_INFLOW_VELTEMP")

    def test_patches_covered_once(self):
        self.assertError(self.bc_errors("PATCH      2 2", "PATCH      1 2"),
                         "patch 1 is also in the section")
        self.assertError(self.bc_errors("PATCH      2 2", "PATCH      7 7"),
                         "no boundary condition for patch 2")
        # Patch numbers from the grid
        self.assertEqual(self.bc_errors("PATCH      2 2", "PATCH      2 2", patches=[1] * 6), [])
        self.assertError(self.bc_errors("PATCH      2 2", "PATCH      2 2", patches=[1] * 7),
                         "no boundary condition for patch 7")
        self.assertError(self.bc_errors("PATCH      2 2", "PATCH      2 2",
                                        patches=[1, 1, 0, 1, 1, 1]),
                         "only 5 patches", "removes the 1 without faces")

    def test_periodic_pairs(self):
        self.assertError(self.bc_errors("RELPATCH 4 4", "RELPATCH 5 5"),
                         "patch 5 must point back at patch 3")
        self.assertError(self.bc_errors("RELPATCH 4 4\nAXIS     2", "RELPATCH 4 4\nAXIS     3"),
                         "same axis")
        self.assertError(self.bc_errors("RELPATCH 4 4\nAXIS     2\nANGLE    0.0",
                                        "RELPATCH 4 4\nAXIS     2\nANGLE    5.0"), "add up to 0")
        self.assertError(self.bc_errors("RELPATCH 4 4", "RELPATCH 2 2"),
                         "RELPATCH 2", "not a # BC_PERIODIC patch")

    def test_boundary_gradients_only_at_first_order(self):
        # NSCBC outflow (KIND 1): ORDER 2, or ORDERBF 2 without ORDER, crashes Rocflu
        self.assertError(self.bc_errors("ORDER      1", "ORDER      2"), "ORDER 2", "KIND 1")
        numerics = TEMPLATE.replace("# NUMERICS", "# NUMERICS\nORDERBF 2", 1)
        self.assertError(self.bc_errors("ORDER      1\n", "", text=numerics),
                         "# BC_OUTFLOW", "ORDERBF 2")
        self.assertEqual(self.bc_errors("ORDER      1", "ORDER      1", text=numerics), [])
        # ... unless boundary stencils are 1D
        sdim = numerics.replace("ORDERBF 2", "ORDERBF 2\nSDIMENSBF 1")
        self.assertEqual(self.bc_errors("ORDER      1", "ORDER      2", text=sdim), [])
        # Navier-Stokes needs them everywhere: the inflow's ORDER 2 too
        self.assertError(self.errors({("FLOWMODEL", "MODEL"): 1}), "ORDER 2", "Navier-Stokes")


if __name__ == "__main__":
    unittest.main(verbosity=1)
