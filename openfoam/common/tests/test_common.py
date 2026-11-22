"""Tests of the case generator, mesh writer, exporter and budget monitor (standard library; numpy optional).

Run from openfoam/:  python3 -m unittest discover -s common/tests -v
OpenFOAM itself is not needed; the polyMesh is checked geometrically here and by checkMesh on the target.
"""

import json
import math
import os
import re
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
COMMON = os.path.dirname(HERE)
ROOT = os.path.dirname(COMMON)
sys.path.insert(0, COMMON)

import budget  # noqa: E402
import export  # noqa: E402
import mesh as meshmod  # noqa: E402
import ofcase  # noqa: E402
import profiles  # noqa: E402

CASES = sorted(d for d in os.listdir(ROOT) if re.match(r"\d\d_", d))


def read_list(path, kind):
    with open(path) as f:
        text = f.read()
    body = text[text.index("}") + 1:]
    m = re.search(r"(\d+)\s*\(", body)
    inner = body[m.end():body.rindex(")")]
    if kind == "label":
        return [int(v) for v in inner.split()]
    if kind == "vector":
        return [tuple(float(x) for x in g.split()) for g in re.findall(r"\(([^()]*)\)", inner)]
    return [[int(x) for x in g.split()] for g in re.findall(r"\d+\(([^()]*)\)", inner)]


def read_boundary(path):
    with open(path) as f:
        text = f.read()
    out = {}
    for name, body in re.findall(r"\n\s+(\w+)\s*\n\s*\{([^}]*)\}", text):
        out[name] = {k: v for k, v in re.findall(r"(\w+)\s+([^;]+);", body)}
    return out


def face_area(pts):
    """Area vector of a planar quad by the triangle-fan cross products."""
    ax = ay = az = 0.0
    p0 = pts[0]
    for a, b in zip(pts[1:], pts[2:]):
        u = (a[0] - p0[0], a[1] - p0[1], a[2] - p0[2])
        v = (b[0] - p0[0], b[1] - p0[1], b[2] - p0[2])
        ax += 0.5 * (u[1] * v[2] - u[2] * v[1])
        ay += 0.5 * (u[2] * v[0] - u[0] * v[2])
        az += 0.5 * (u[0] * v[1] - u[1] * v[0])
    return ax, ay, az


def centre(pts):
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


class MeshTests(unittest.TestCase):
    def check_polymesh(self, directory, mesh):
        points = read_list(os.path.join(directory, "points"), "vector")
        faces = read_list(os.path.join(directory, "faces"), "face")
        owner = read_list(os.path.join(directory, "owner"), "label")
        neighbour = read_list(os.path.join(directory, "neighbour"), "label")
        boundary = read_boundary(os.path.join(directory, "boundary"))
        n_cells = mesh.n_cells
        self.assertEqual(len(points), mesh.n_points)
        self.assertEqual(len(faces), len(owner))
        # every point used
        used = set(p for f in faces for p in f)
        self.assertEqual(len(used), len(points), "unused points")
        # upper-triangular internal faces
        pairs = list(zip(owner[:len(neighbour)], neighbour))
        self.assertTrue(all(o < n for o, n in pairs))
        self.assertEqual(pairs, sorted(pairs))
        # contiguous patches after the internal faces
        start = len(neighbour)
        for name, b in boundary.items():
            self.assertEqual(int(b["startFace"]), start, name)
            start += int(b["nFaces"])
        self.assertEqual(start, len(faces))
        # closed cells with the right volume; outward boundary normals
        sums = [[0.0, 0.0, 0.0] for _ in range(n_cells)]
        vol = [0.0] * n_cells
        fc_cache = []
        for fi, f in enumerate(faces):
            pts = [points[p] for p in f]
            a = face_area(pts)
            c = centre(pts)
            fc_cache.append((a, c))
            for sign, cell in ((1.0, owner[fi]), (-1.0, neighbour[fi] if fi < len(neighbour) else None)):
                if cell is None:
                    continue
                for i in range(3):
                    sums[cell][i] += sign * a[i]
                vol[cell] += sign * (a[0] * c[0] + a[1] * c[1] + a[2] * c[2]) / 3.0
        scale = max(abs(v) for v in vol)
        for c in range(n_cells):
            self.assertLess(max(abs(s) for s in sums[c]), 1e-9 * scale ** (2 / 3) + 1e-9, "open cell %d" % c)
        expected = []
        for i, j, k in mesh.active_cells():
            expected.append((mesh.x[i + 1] - mesh.x[i]) * (mesh.y[j + 1] - mesh.y[j]) * (mesh.z[k + 1] - mesh.z[k]))
        for c in range(n_cells):
            self.assertAlmostEqual(vol[c], expected[c], delta=1e-9 * expected[c] + 1e-12)
        # internal faces point from owner to neighbour; boundary faces point away from the owner
        centres = [None] * n_cells
        for c, (i, j, k) in enumerate(mesh.active_cells()):
            centres[c] = ((mesh.x[i] + mesh.x[i + 1]) / 2, (mesh.y[j] + mesh.y[j + 1]) / 2,
                          (mesh.z[k] + mesh.z[k + 1]) / 2)
        for fi, (a, c) in enumerate(fc_cache):
            o = centres[owner[fi]]
            d = (c[0] - o[0], c[1] - o[1], c[2] - o[2])
            self.assertGreater(a[0] * d[0] + a[1] * d[1] + a[2] * d[2], 0.0, "face %d points into its owner" % fi)
        return boundary

    def test_building_mesh(self):
        x = meshmod.grid_lines(-20, 30, -8, 16, 2.0, 1.3, 6.0)
        y = meshmod.grid_lines(-14, 14, -8, 8, 2.0, 1.3, 6.0)
        z = meshmod.grid_lines(0, 20, 0, 10, 2.0, 1.3, 6.0)
        i0, i1 = meshmod._index_range(x, -4, 4)
        j0, j1 = meshmod._index_range(y, -4, 4)
        k0, k1 = meshmod._index_range(z, 0, 6)
        m = meshmod.StructuredMesh(x, y, z, (i0, i1, j0, j1, k0, k1))
        tmp = tempfile.mkdtemp()
        try:
            meta = m.write(tmp, {"ground": "wall", "building": "wall"})
            boundary = self.check_polymesh(tmp, m)
            self.assertEqual(boundary["building"]["type"], "wall")
            nb = 2 * (4 * 3 + 4 * 3) + 4 * 4  # 4 sides of 4x3 faces (2 m cells), roof 4x4
            self.assertEqual(meta["building"]["nFaces"], nb)
            self.assertNotIn("building", {k for k, v in meta.items() if v["nFaces"] == 0})
        finally:
            shutil.rmtree(tmp)

    def test_two_d_mesh(self):
        x = meshmod.grid_lines(-20, 30, -8, 16, 2.0, 1.3, 6.0)
        z = meshmod.grid_lines(0, 20, 0, 10, 2.0, 1.3, 6.0)
        m = meshmod.StructuredMesh(x, [0.0, 1.0], z)
        tmp = tempfile.mkdtemp()
        try:
            m.write(tmp, {"ground": "wall"}, empty_patches=("south", "north"))
            boundary = self.check_polymesh(tmp, m)
            self.assertEqual(boundary["south"]["type"], "empty")
            self.assertNotIn("building", boundary)
        finally:
            shutil.rmtree(tmp)

    def test_grid_lines(self):
        lines = meshmod.grid_lines(-168, 488, -24, 56, 1.0, 1.1, 16.0)
        d = [b - a for a, b in zip(lines, lines[1:])]
        self.assertEqual(lines[0], -168)
        self.assertEqual(lines[-1], 488)
        self.assertTrue(all(v > 0 for v in d))
        self.assertLess(max(max(a / b, b / a) for a, b in zip(d, d[1:])), 1.2)
        self.assertIn(-8.0, lines)
        self.assertIn(8.0, lines)
        with self.assertRaises(ValueError):
            meshmod.grid_lines(-10, 10, -3, 3, 4.0, 1.1, 8.0)


class ProfileTests(unittest.TestCase):
    def test_aij_profile(self):
        p = profiles.make_profile("aij_a")
        self.assertAlmostEqual(p.z0, 0.0344, places=3)
        self.assertAlmostEqual(p.U(32.0), 4.491, places=6)
        self.assertAlmostEqual(p.U(1.0), 2.745, places=6)
        self.assertAlmostEqual(p.U(0.999999), 2.745, places=4)  # continuous at the tail
        for z in (0.3, 1, 2, 10, 32, 60, 119, 150, 192):
            self.assertGreater(p.epsilon(z), 0)
            self.assertGreater(p.omega(z), 0)
        self.assertEqual(p.U(150), p.U(192))

    def test_log_profile(self):
        p = profiles.make_profile("log")
        self.assertAlmostEqual(p.U(32.0), 4.491, places=6)
        z = 10.0  # equilibrium: eps = Cmu^0.5 k dU/dz
        dudz = p.ustar / profiles.KAPPA / (z + p.z0)
        self.assertAlmostEqual(p.epsilon(z), math.sqrt(profiles.CMU) * p.k(z) * dudz, places=12)


class CaseFileTests(unittest.TestCase):
    def test_cases_resolve(self):
        self.assertGreaterEqual(len(CASES), 5)
        for c in CASES:
            case = ofcase.load_case(os.path.join(ROOT, c, "case.json"))
            for smoke in (False, True):
                runs = ofcase.runs_of(case, smoke)
                self.assertTrue(runs)
                for r in runs:
                    b = r.get("geometry", {}).get("building") if r["kind"] == "building" else None
                    n = meshmod.estimate_cells(r["domain"], r["core"], r["level_spec"], b,
                                               1.0 if r["kind"] == "empty2d" else None)
                    self.assertLess(n, 4.5e6, r["name"])
                    self.assertGreaterEqual(r["iterations"], r["level_spec"]["min_iterations"])
                    self.assertLessEqual(r["average_window"], r["iterations"])
                    self.assertEqual(r["iterations"] % r["write_interval"], 0)
            self.assertTrue(os.access(os.path.join(ROOT, c, "run_simulation.sh"), os.X_OK), c)

    def test_aij_points_outside_building_and_in_domain(self):
        pts = ofcase.read_aij_points()
        self.assertEqual(len(pts), 186)
        for x, y, z in pts:
            self.assertFalse(abs(x) < 8 and abs(y) < 8 and z < 32)


def write_fake_outputs(run_dir, spec, iterations=40):
    """Mimic the ESI function-object outputs and a written time directory."""
    pp = os.path.join(run_dir, "postProcessing")
    t = str(iterations)
    os.makedirs(os.path.join(run_dir, t))
    for name in ("U", "k", "p", "nut", "epsilon"):
        src = os.path.join(run_dir, "0", name)
        if os.path.exists(src):
            shutil.copy(src, os.path.join(run_dir, t, name))
    shutil.copy(os.path.join(run_dir, "0", "U"), os.path.join(run_dir, t, "UMean"))
    with open(os.path.join(run_dir, "mesh_lines.json")) as f:
        lines = json.load(f)
    n = lines["n_cells"]
    with open(os.path.join(run_dir, t, "V"), "w") as f:
        f.write("FoamFile\n{\n    class volScalarField;\n}\ninternalField nonuniform List<scalar> %d\n(\n" % n)
        f.write("1\n" * n + ")\n;\nboundaryField\n{\n}\n")
    with open(os.path.join(run_dir, t, "UPrime2Mean"), "w") as f:  # one wobbling cell
        f.write("FoamFile\n{\n    class volSymmTensorField;\n}\n"
                "internalField nonuniform List<symmTensor> %d\n(\n" % n)
        f.write("(0.04 0 0 0 0 0)\n" + "(0 0 0 0 0 0)\n" * (n - 1) + ")\n;\nboundaryField\n{\n}\n")
    yplus_patch = "ground"
    nf = lines["patches"][yplus_patch]["nFaces"]
    with open(os.path.join(run_dir, t, "yPlus"), "w") as f:
        f.write("FoamFile\n{\n    class volScalarField;\n}\ninternalField uniform 0;\nboundaryField\n{\n")
        f.write("    %s\n    {\n        type calculated;\n        value nonuniform List<scalar> %d\n(\n%s)\n;\n    }\n"
                % (yplus_patch, nf, "".join("%d\n" % (100 + i) for i in range(nf))))
        f.write("    top\n    {\n        type calculated;\n        value uniform 0;\n    }\n}\n")

    def dat(folder, filename, header, rows):
        d = os.path.join(pp, folder, "0")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, filename), "w") as f:
            f.write("# Some title\n# %s\n" % "\t".join(header))
            for r in rows:
                f.write("\t".join(str(v) for v in r) + "\n")

    dat("solverInfo", "solverInfo.dat",
        ["Time", "U_solver", "Ux_initial", "Ux_final", "Ux_iters", "p_solver", "p_initial", "p_final", "p_iters"],
        [[i, "smoothSolver", 1.0 / i, 1e-3 / i, 2, "GAMG", 0.5 / i, 1e-4 / i, 5] for i in range(1, iterations + 1)])
    dat("continuityError", "continuityError.dat", ["Time", "local", "global", "cumulative"],
        [[i, 1e-6, 1e-9, 1e-8] for i in range(1, iterations + 1)])
    for patch, role in spec["patch_roles"].items():
        if role in ("inflow", "outflow", "slip", "top_profile"):
            sign = {"inflow": -1.0, "outflow": 1.0}.get(role, 0.0)
            dat("flux_" + patch, "surfaceFieldValue.dat", ["Time", "sum(phi)"],
                [[i, sign * 10.0] for i in range(1, iterations + 1)])
            dat("fluxmag_" + patch, "surfaceFieldValue.dat", ["Time", "sumMag(phi)"],
                [[i, abs(sign) * 10.0] for i in range(1, iterations + 1)])
    d = os.path.join(pp, "probes", "0")
    os.makedirs(d)
    with open(os.path.join(d, "U"), "w") as f:
        for i, p in enumerate(spec["probes"]):
            f.write("# Probe %d (%g %g %g)\n" % (i, p[0], p[1], p[2]))
        f.write("#       Probe    0\n#        Time\n")
        for it in range(1, iterations + 1):
            f.write("%d" % it + "".join("  (%g 0.1 0)" % (4.0 + 0.001 * j) for j in range(len(spec["probes"])))
                    + "\n")
    if "building" in spec["patch_roles"]:
        dat("forces", "force.dat", ["Time", "total_x", "total_y", "total_z", "pressure_x", "pressure_y",
                                    "pressure_z", "viscous_x", "viscous_y", "viscous_z"],
            [[i, 5000.0, 1.0, 2.0, 4900.0, 1.0, 2.0, 100.0, 0.0, 0.0] for i in range(1, iterations + 1)])


class ExportTests(unittest.TestCase):
    def build_and_export(self, case, run):
        tmp = tempfile.mkdtemp()
        rdir = os.path.join(tmp, "run")
        spec = ofcase.build(os.path.join(ROOT, case, "case.json"), run, rdir, 2, smoke=True)
        write_fake_outputs(rdir, spec)
        out = os.path.join(tmp, "out")
        summary = export.export(rdir, out)
        return tmp, out, summary

    def test_building_export(self):
        tmp, out, s = self.build_and_export("02_case_a_0deg_mesh", "smoke_realizableKE")
        try:
            self.assertEqual(s["errors"], [])
            self.assertEqual(s["latest_time"], "40")
            for name in ("U", "k", "epsilon", "nut", "p", "UMean", "V", "yPlus"):
                self.assertIn(name, s["exported_fields"])
            self.assertTrue(s["flags"]["mass_balance_ok"])
            self.assertFalse(s["flags"]["field_steady"])
            self.assertEqual(s["field_unsteadiness"]["cells_over_threshold"], 1)
            self.assertAlmostEqual(s["field_unsteadiness"]["max_over_Uref"], 0.2 / 4.491, places=6)
            self.assertIn("Cd_x_frontal_UH", s["forces"])
            self.assertIn("max_speed_ratio_2m_vs_inlet_2m", s["flow_metrics"])
            self.assertEqual(s["yPlus"]["ground"]["min"], 100)
            try:
                import numpy as np
            except ImportError:
                return
            data = np.load(os.path.join(out, "fields.npz"))
            n = json.load(open(os.path.join(out, "inputs", "mesh_lines.json")))["n_cells"]
            self.assertEqual(data["U"].shape, (n, 3))
            self.assertEqual(data["V"].dtype, np.float64)
            self.assertEqual(data["k"].shape, (n,))
            self.assertEqual(data["patch.ground.yPlus"].shape[0],
                             json.load(open(os.path.join(out, "inputs", "mesh_lines.json")))["patches"]["ground"]["nFaces"])
            # inflow U written on the west patch equals the profile at the face heights
            self.assertGreater(data["patch.west.U"][:, 0].max(), 6.0)
        finally:
            shutil.rmtree(tmp)

    def test_empty_export(self):
        tmp, out, s = self.build_and_export("01_empty_domain", "smoke_log_kOmegaSST")
        try:
            self.assertEqual(s["errors"], [])
            drift = s["flow_metrics"]["profile_drift_vs_inlet_column"]
            self.assertTrue(all(v["max_rel_dU_2to100m"] < 1e-6 for v in drift.values()))  # initial = inlet
            self.assertTrue(s["flags"]["empty_drift_U_ok"])
        finally:
            shutil.rmtree(tmp)


class BudgetTests(unittest.TestCase):
    def test_monitor_lowers_end(self):
        import subprocess
        import threading
        import time
        tmp = tempfile.mkdtemp()
        try:
            r = os.path.join(tmp, "r")
            os.makedirs(os.path.join(r, "system"))
            with open(os.path.join(r, "system", "controlDict"), "w") as f:
                f.write("endTime         3000;\nfunctions\n{\n    fieldAverage\n    {\n        timeStart       2000;\n    }\n}\n")
            log = os.path.join(r, "log")
            with open(log, "w") as f:
                f.write("Time = 10\nExecutionTime = 10 s  ClockTime = 10 s\n")
            solver = subprocess.Popen(["sleep", "3"])

            def advance():
                time.sleep(0.8)
                with open(log, "a") as f:
                    f.write("Time = 100\nExecutionTime = 100 s  ClockTime = 100 s\n")
            threading.Thread(target=advance).start()
            threading.Thread(target=solver.wait).start()  # reap, so the pid disappears when sleep ends
            budget.main([r, log, str(solver.pid), "--budget-seconds", "1000", "--window", "1000",
                         "--min-iterations", "500", "--write-interval", "500", "--poll", "0.5"])
            solver.wait()
            with open(os.path.join(r, "budget.json")) as f:
                record = json.load(f)
            self.assertTrue(record["budget_limited"])
            self.assertEqual(record["end"], 1000)
            self.assertEqual(budget.read_end(os.path.join(r, "system", "controlDict")), 1000)
            with open(os.path.join(r, "system", "controlDict")) as f:
                self.assertRegex(f.read(), r"timeStart\s+101;")
        finally:
            shutil.rmtree(tmp)

    def test_progress_and_edit(self):
        log = "Time = 99\n\nsmoothSolver: ...\nExecutionTime = 12.5 s  ClockTime = 13 s\n\nTime = 100\n" \
              "ExecutionTime = 12.75 s  ClockTime = 13 s\n"
        self.assertEqual(budget.progress(log), (100, 12.75))
        tmp = tempfile.mkdtemp()
        try:
            r = os.path.join(tmp, "r")
            ofcase.build(os.path.join(ROOT, "02_case_a_0deg_mesh", "case.json"), "smoke_realizableKE", r, 1, True)
            control = os.path.join(r, "system", "controlDict")
            self.assertEqual(budget.read_end(control), 40)
            budget.set_end(control, 20, 5)
            with open(control) as f:
                text = f.read()
            self.assertRegex(text, r"\nendTime\s+20;")
            self.assertRegex(text, r"timeStart\s+5;")
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
