#!/usr/bin/env python3
"""Export one finished OpenFOAM run into a compact, self-describing results folder.

Usage:
    python3 export.py RUN_DIR OUT_DIR

Writes into OUT_DIR:
    fields.npz        cell fields of the latest time (float32; C and V float64) in the mesh cell order, plus
                      boundary values per patch ("patch.<name>.<field>": face centres Cf, phi, U, k, p, nut,
                      yPlus, wallShearStress where written). Readable with numpy.load; written without numpy.
    summary.json      convergence, mass balance, wall resolution, forces and headline flow numbers, with
                      indicative pass/fail flags (thresholds are listed next to each flag).
    postProcessing/   every function-object output (residuals, probes, fluxes, forces, sets, surfaces).
    inputs/           run_spec.json, mesh_lines.json, inflow_profile.csv and the generated dictionaries.
    logs/             copied by run_simulation.sh.

The exporter never raises on a missing or malformed file: what it cannot read is listed under "errors" in
summary.json, so a partial run still produces something to send back.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import struct
import sys
import traceback
import zipfile
from array import array

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mesh as meshmod  # noqa: E402

SCHEMA = "dtcc-qes-openfoam-results-v1"
NCOMP = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9, "sphericalTensor": 1}
VOL_FIELDS = ["U", "p", "k", "epsilon", "omega", "nut", "UMean", "UPrime2Mean", "pMean", "kMean", "nutMean",
              "epsilonMean", "omegaMean", "C", "V", "yPlus", "wallShearStress"]
INTERNAL_SKIP = {"yPlus", "wallShearStress"}  # only meaningful on walls
DOUBLE = {"C", "V"}

# Indicative thresholds for the flags in summary.json (all relative to the reference speed U_ref).
THRESHOLDS = {
    "probe_drift_over_Uref": 0.005,       # |mean(last quarter window) - mean(previous quarter)| / U_ref
    "probe_oscillation_over_Uref": 0.01,  # std over the averaging window / U_ref
    "net_flux_over_inflow": 1e-4,         # |sum of boundary fluxes| / inflow
    "empty_profile_drift_U": 0.05,        # max relative U change from the inlet, 2 m <= z <= 100 m
    "empty_profile_drift_k": 0.20,        # max relative k change from the inlet, 2 m <= z <= 100 m
    "field_unsteadiness_over_Uref": 0.02,  # max over cells of sqrt(tr UPrime2Mean) / U_ref (iterative wobble)
}


# ------------------------------------------------------------------------------------------- npz writer
class NpzWriter:
    def __init__(self, path):
        self.zf = zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True)
        self.names = []

    def add(self, name, data: array, shape: tuple):
        descr = {"f": "<f4", "d": "<f8", "l": "<i8" if data.itemsize == 8 else "<i4", "i": "<i4"}[data.typecode]
        if sys.byteorder != "little":
            data = array(data.typecode, data)
            data.byteswap()
        shape_txt = "(%d,)" % shape[0] if len(shape) == 1 else "(%s)" % ", ".join(str(s) for s in shape)
        header = "{'descr': '%s', 'fortran_order': False, 'shape': %s, }" % (descr, shape_txt)
        magic = b"\x93NUMPY\x01\x00"
        pad = (64 - (len(magic) + 2 + len(header) + 1) % 64) % 64
        header = (header + " " * pad + "\n").encode("latin1")
        with self.zf.open(name + ".npy", "w", force_zip64=True) as w:
            w.write(magic + struct.pack("<H", len(header)) + header)
            w.write(data.tobytes())
        self.names.append(name)

    def close(self):
        self.zf.close()


# ------------------------------------------------------------------------------------------- field parser
def _parse_numbers(text, start, end, typecode):
    """Floats between start and end, ignoring parentheses; chunked to bound memory."""
    out = array(typecode)
    pos = start
    step = 1 << 23
    while pos < end:
        stop = min(end, pos + step)
        if stop < end:
            nl = text.find("\n", stop, end)
            stop = end if nl < 0 else nl
        chunk = text[pos:stop].replace("(", " ").replace(")", " ")
        out.extend(float(t) for t in chunk.split())
        pos = stop
    return out


def _parse_value(text, pos, typecode):
    """Parse 'uniform X;' or 'nonuniform List<T> N (...);' starting at pos. Returns (ncomp, array|None, uniform)."""
    m = re.compile(r"\s*(uniform|nonuniform)\s*").match(text, pos)
    if not m:
        return None
    pos = m.end()
    if m.group(1) == "uniform":
        semi = text.find(";", pos)
        vals = [float(t) for t in text[pos:semi].replace("(", " ").replace(")", " ").split()]
        return len(vals), None, vals
    m2 = re.compile(r"List<(\w+)>\s*(\d+)?\s*").match(text, pos)
    if not m2:
        return None
    kind = m2.group(1)
    count = int(m2.group(2)) if m2.group(2) else 0
    ncomp = NCOMP.get(kind, 1)
    open_paren = text.find("(", m2.end() - 1)
    semi = text.find(";", open_paren)
    close = text.rfind(")", open_paren, semi)
    data = _parse_numbers(text, open_paren + 1, close, typecode)
    if count and len(data) != count * ncomp:
        raise ValueError("expected %d x %d values, found %d" % (count, ncomp, len(data)))
    return ncomp, data, None


def read_field(path, patches, typecode="f"):
    """{'internal': (ncomp, array|None, uniform|None), 'boundary': {patch: (...)}} for an ASCII OpenFOAM field."""
    with open(path) as f:
        text = f.read()
    if "format      binary" in text[:600] or re.search(r"format\s+binary", text[:600]):
        raise ValueError("binary field files are not supported; run with writeFormat ascii")
    out = {"internal": None, "boundary": {}}
    i = text.find("internalField")
    if i >= 0:
        out["internal"] = _parse_value(text, i + len("internalField"), typecode)
    b = text.find("boundaryField", max(i, 0))
    if b < 0:
        return out
    for p in patches:
        m = re.compile(r"\n\s*%s\s*\n\s*\{" % re.escape(p)).search(text, b)
        if not m:
            continue
        depth, j = 1, m.end()
        # scan to the end of the patch block (value lists contain no braces)
        while depth and j < len(text):
            nxt_open, nxt_close = text.find("{", j), text.find("}", j)
            if nxt_close < 0:
                break
            if 0 <= nxt_open < nxt_close:
                depth += 1
                j = nxt_open + 1
            else:
                depth -= 1
                j = nxt_close + 1
        block_start, block_end = m.end(), j
        v = re.compile(r"\bvalue\b").search(text, block_start, block_end)
        if v:
            try:
                out["boundary"][p] = _parse_value(text, v.end(), typecode)
            except ValueError:
                pass
    return out


def latest_time(run_dir):
    best = None
    for name in os.listdir(run_dir):
        try:
            t = float(name)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(run_dir, name)) and (best is None or t > best[0]):
            best = (t, name)
    return best[1] if best else None


# ------------------------------------------------------------------------------------------- dat parsers
def read_table(path):
    """(header names, rows) of an OpenFOAM .dat file; parentheses are flattened."""
    header, rows = [], []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                names = s[1:].split()
                if names and names[0] == "Time":
                    header = names
                continue
            vals = s.replace("(", " ").replace(")", " ").split()
            rows.append([_number_or_text(v) for v in vals])
    return header, rows


def _number_or_text(v):
    try:
        return float(v)
    except ValueError:
        return float("nan") if v == "N/A" else v


def read_probes(path):
    """(locations, times, values[time][probe] tuple)."""
    locs, times, values = [], [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                m = re.match(r"#\s*Probe\s+\d+\s*\(([^)]*)\)", line)
                if m:
                    locs.append(tuple(float(v) for v in m.group(1).split()))
                continue
            s = line.strip()
            if not s:
                continue
            first, rest = s.split(None, 1) if " " in s or "\t" in s else (s, "")
            if "(" in rest:
                vals = [tuple(float(x) for x in g.split()) for g in re.findall(r"\(([^)]*)\)", rest)]
            else:
                vals = [(float(x),) for x in rest.split()]
            times.append(float(first))
            values.append(vals)
    return locs, times, values


def mean_std(xs):
    xs = [x for x in xs if x == x]
    if not xs:
        return float("nan"), float("nan")
    m = sum(xs) / len(xs)
    return m, math.sqrt(sum((x - m) ** 2 for x in xs) / len(xs))


# ------------------------------------------------------------------------------------------- summary
def summarise(run_dir, spec, lines, fields, errors):
    s = {"schema": SCHEMA, "run": spec.get("run"), "case": spec.get("case_id"), "thresholds": THRESHOLDS,
         "flags": {}}
    u_ref = spec.get("inflow_profile", {}).get("reference_speed_ms", 1.0)
    s["U_ref_ms"] = u_ref
    s["U_ref_height_m"] = spec.get("inflow_profile", {}).get("reference_height_m")
    window = spec.get("average_window", 1000)
    pp = os.path.join(run_dir, "postProcessing")

    def guarded(name, fn):
        try:
            fn()
        except Exception as exc:  # noqa: BLE001 - recorded, never fatal
            errors.append("%s: %s" % (name, exc))

    def residuals():
        path = _first(pp, "solverInfo", "solverInfo.dat")
        header, rows = read_table(path)
        rows = [r for r in rows if isinstance(r[0], float)]
        last = rows[-1]
        out = {"iterations": int(last[0])}
        for i, h in enumerate(header):
            if h.endswith("_initial") and i < len(last):
                col = [r[i] for r in rows[-window:] if i < len(r) and isinstance(r[i], float)]
                out[h] = {"final": last[i], "max_last_window": max(col), "min_run": min(
                    r[i] for r in rows if i < len(r) and isinstance(r[i], float))}
        s["residuals"] = out

    def continuity():
        header, rows = read_table(_first(pp, "continuityError", "continuityError.dat"))
        last = rows[-1]
        s["continuity_error"] = dict(zip(header, last))

    def fluxes():
        out, total_in, net = {}, 0.0, 0.0
        for name in sorted(os.listdir(pp)):
            if not name.startswith("flux_"):
                continue
            patch = name[len("flux_"):]
            _, rows = read_table(_first(pp, name, "surfaceFieldValue.dat"))
            _, rows_mag = read_table(_first(pp, "fluxmag_" + patch, "surfaceFieldValue.dat"))
            f_net, f_mag = rows[-1][1], rows_mag[-1][1]
            inflow = 0.5 * (f_mag - f_net)
            out[patch] = {"net_m3s": f_net, "gross_m3s": f_mag, "inflow_m3s": inflow, "outflow_m3s": f_mag - inflow}
            total_in += inflow
            net += f_net
        s["boundary_fluxes"] = out
        s["net_flux_m3s"] = net
        s["total_inflow_m3s"] = total_in
        s["flags"]["mass_balance_ok"] = abs(net) / total_in < THRESHOLDS["net_flux_over_inflow"] if total_in else None

    def probes():
        d = _first_dir(pp, "probes")
        out = {}
        worst_drift, worst_osc = 0.0, 0.0
        for field in ("U", "k", "p"):
            path = os.path.join(d, field)
            if not os.path.exists(path):
                continue
            locs, times, values = read_probes(path)
            per = []
            for i, loc in enumerate(locs):
                series = [v[i] for v in values if i < len(v)]
                if field == "U":
                    mag = [math.sqrt(sum(c * c for c in v)) for v in series]
                    comps = list(zip(*series))
                else:
                    mag = [v[0] for v in series]
                    comps = [mag]
                last = mag[-window:]
                q = max(len(last) // 4, 1)
                m_last, _ = mean_std(last[-q:])
                m_prev, _ = mean_std(last[-2 * q:-q] if len(last) >= 2 * q else last[:q])
                m_win, sd_win = mean_std(last)
                entry = {"location": loc, "final": series[-1] if series else None, "mean_window": m_win,
                         "std_window": sd_win, "drift_last_quarters": m_last - m_prev}
                if field == "U":
                    entry["component_mean_window"] = [mean_std(c[-window:])[0] for c in comps]
                    entry["component_std_window"] = [mean_std(c[-window:])[1] for c in comps]
                    worst_drift = max(worst_drift, abs(m_last - m_prev) / u_ref)
                    worst_osc = max(worst_osc, max(entry["component_std_window"]) / u_ref)
                per.append(entry)
            out[field] = per
        s["probes"] = out
        s["probe_worst_drift_over_Uref"] = worst_drift
        s["probe_worst_oscillation_over_Uref"] = worst_osc
        s["flags"]["probes_converged"] = worst_drift < THRESHOLDS["probe_drift_over_Uref"]
        s["flags"]["probes_steady"] = worst_osc < THRESHOLDS["probe_oscillation_over_Uref"]

    def forces():
        path = _first(pp, "forces", "force.dat")
        header, rows = read_table(path)
        rows = [r for r in rows if all(isinstance(v, float) for v in r)]
        last = rows[-window:]
        cols = list(zip(*last))
        names = header if len(header) == len(rows[-1]) else ["Time"] + ["c%d" % i for i in range(1, len(rows[-1]))]
        out = {}
        for i, n in enumerate(names[1:], 1):
            m, sd = mean_std(cols[i])
            out[n] = {"mean_window": m, "std_window": sd, "final": rows[-1][i]}
        b = spec.get("geometry", {}).get("building", {})
        if b:
            width = b["y"][1] - b["y"][0]
            area = width * b["height"]
            fx = out.get("total_x", out.get("c1", {})).get("mean_window")
            if fx is not None:
                out["Cd_x_frontal_UH"] = fx / (0.5 * u_ref ** 2 * area)
                out["Cd_note"] = "F_x / (0.5 U_H^2 b H) with rho = 1 and the face-normal frontal area b H"
        s["forces"] = out

    def yplus():
        out = {}
        for p, arr in fields.get("boundary_yPlus", {}).items():
            vals = list(arr)
            if vals:
                vals.sort()
                out[p] = {"min": vals[0], "p05": vals[len(vals) // 20], "median": vals[len(vals) // 2],
                          "p95": vals[(19 * len(vals)) // 20], "max": vals[-1], "n_faces": len(vals)}
        s["yPlus"] = out

    def field_unsteadiness():
        """Iterative unsteadiness over the whole field: probes can miss a small oscillating region."""
        up = fields.get("UPrime2Mean")
        uref = spec.get("inflow_profile", {}).get("reference_speed_ms")
        if up is None or not uref:
            return
        limit = THRESHOLDS["field_unsteadiness_over_Uref"]
        worst, count = 0.0, 0
        for i in range(0, len(up) // 6):
            tr = up[6 * i] + up[6 * i + 3] + up[6 * i + 5]
            a = math.sqrt(tr) / uref if tr > 0 else 0.0
            if a > worst:
                worst = a
            if a > limit:
                count += 1
        s["field_unsteadiness"] = {"max_over_Uref": worst, "cells_over_threshold": count,
                                   "n_cells": len(up) // 6}
        s["flags"]["field_steady"] = count == 0

    def first_cell_heights():
        z = lines["z"]
        if lines.get("terrain") and spec.get("mesh", {}).get("terrain_mesh", {}).get("first_cell_height_min_m"):
            tm = spec["mesh"]["terrain_mesh"]
            z0 = spec.get("inflow_profile", {}).get("ground_z0_m", float("nan"))
            s["first_cell"] = {"ground_cell_height_min_m": tm["first_cell_height_min_m"],
                               "ground_cell_height_max_m": tm["first_cell_height_max_m"], "z0_m": z0,
                               "centre_over_z0_min": 0.5 * tm["first_cell_height_min_m"] / z0}
            return
        s["first_cell"] = {"ground_cell_height_m": z[1] - z[0], "ground_cell_centre_m": 0.5 * (z[1] - z[0]),
                           "z0_m": spec.get("inflow_profile", {}).get("ground_z0_m"),
                           "centre_over_z0": 0.5 * (z[1] - z[0]) / spec.get("inflow_profile", {}).get(
                               "ground_z0_m", float("nan"))}

    for name, fn in (("residuals", residuals), ("continuity", continuity), ("fluxes", fluxes),
                     ("probes", probes), ("yPlus", yplus), ("field_unsteadiness", field_unsteadiness),
                     ("first_cell", first_cell_heights)):
        guarded(name, fn)
    if "building" in spec.get("patch_roles", {}):
        guarded("forces", forces)
    guarded("flow_metrics", lambda: flow_metrics(s, spec, lines, fields))
    guarded("log", lambda: log_summary(s, run_dir))
    return s


def _first(pp, name, filename):
    return os.path.join(_first_dir(pp, name), filename)


def _first_dir(pp, name):
    base = os.path.join(pp, name)
    times = sorted((d for d in os.listdir(base) if _is_number(d)), key=float)
    # Restarted runs write into later time folders; the newest holds the latest values.
    return os.path.join(base, times[-1]) if times else base


def _is_number(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def log_summary(s, run_dir):
    logs = os.path.join(run_dir, "logs")
    out = {}
    path = os.path.join(logs, "log.simpleFoam")
    if os.path.exists(path):
        text = open(path, errors="replace").read()
        out["finished_with_End"] = bool(re.search(r"^End\s*$", text, re.M))
        out["bounding_messages"] = len(re.findall(r"^bounding ", text, re.M))
        out["fatal_error"] = "FOAM FATAL" in text
        m = re.findall(r"ExecutionTime = ([0-9.eE+-]+) s", text)
        out["execution_time_s"] = float(m[-1]) if m else None
        m = re.findall(r"time step continuity errors : sum local = (\S+), global = (\S+), cumulative = (\S+)", text)
        if m:
            out["last_continuity"] = {"sum_local": float(m[-1][0]), "global": float(m[-1][1]),
                                      "cumulative": float(m[-1][2])}
    path = os.path.join(logs, "log.checkMesh")
    if os.path.exists(path):
        text = open(path, errors="replace").read()
        out["checkMesh_ok"] = "Mesh OK." in text
        m = re.search(r"Max aspect ratio = (\S+)", text)
        out["checkMesh_max_aspect_ratio"] = float(m.group(1)) if m else None
        m = re.search(r"Mesh non-orthogonality Max: (\S+)", text)
        out["checkMesh_max_non_orthogonality"] = float(m.group(1)) if m else None
    s["log"] = out


def _column_cells(m, i, j):
    """Cell ids of column (i, j) bottom to top, None inside the hole."""
    out = []
    for k in range(m.nz):
        c = m.cid[(k * m.ny + j) * m.nx + i]
        out.append(c if c >= 0 else None)
    return out


def _interp_z(zc, vals, z):
    for k in range(len(zc) - 1):
        if zc[k] <= z <= zc[k + 1] and vals[k] is not None and vals[k + 1] is not None:
            w = (z - zc[k]) / (zc[k + 1] - zc[k])
            return vals[k] + w * (vals[k + 1] - vals[k])
    return None


def flow_metrics_terrain(s, spec, lines, fields):
    """Headline numbers for terrain runs (case 06), at heights above the local ground.

    Flow is along +x or -x; ``s`` below is the flow-aligned distance from the building centre (or x = 0).
    """
    ter = meshmod.Terrain(lines["terrain"], lines["z_top_physical"])
    m = meshmod.StructuredMesh(lines["x"], lines["y"], lines["z"], tuple(lines["hole"]) if lines["hole"] else None,
                               ter)
    U = fields.get("UMean") or fields.get("U")
    kf = fields.get("kMean") or fields.get("k")
    if U is None:
        return
    angle = spec.get("flow_angle_deg", 0.0)
    sign = 1.0 if math.cos(math.radians(angle)) > 0 else -1.0
    xc = [(a + b) / 2 for a, b in zip(m.x, m.x[1:])]
    out = {"velocity_source": "UMean" if fields.get("UMean") else "U", "heights": "metres above the local ground",
           "s_note": "s = flow-aligned distance from x = 0 (the building centre); s < 0 is upstream"}
    two_d = spec.get("kind") == "empty2d"
    if two_d:
        js = (0,)
    else:
        yr = [round(v, 9) for v in m.y]
        if 0.0 not in yr:
            return
        j0 = yr.index(0.0)
        js = (j0 - 1, j0)

    def ux(c):
        return sign * U[3 * c]

    def speed(c):
        return math.sqrt(U[3 * c] ** 2 + U[3 * c + 1] ** 2 + U[3 * c + 2] ** 2)

    def column_at(i, h, fn):
        """fn of the centreline column i interpolated to height h above the ground; None if not in fluid."""
        hs, vals = [], []
        for kk in range(m.nz):
            cells = [m.cid[(kk * m.ny + j) * m.nx + i] for j in js]
            if any(c < 0 for c in cells):
                hs.append(m.cell_height_above_ground(i, kk))
                vals.append(None)
                continue
            hs.append(m.cell_height_above_ground(i, kk))
            vals.append(sum(fn(c) for c in cells) / len(cells))
        return _interp_z(hs, vals, h)

    inlet_i = 0 if sign > 0 else m.nx - 1
    heights = (1.5, 5.0, 10.0)
    inlet = {h: column_at(inlet_i, h, speed) for h in heights}
    out["inlet_speed_at"] = {"%g" % h: v for h, v in inlet.items()}
    series = {}
    for h in heights:
        rows = []
        for i in range(m.nx):
            u, sp = column_at(i, h, ux), column_at(i, h, speed)
            if u is not None:
                rows.append((sign * xc[i], u, sp))
        rows.sort()
        series[h] = rows
    out["centreline_at_1p5m"] = [(round(a, 3), u, sp) for a, u, sp in series[1.5] if -250 <= a <= 250]
    slope = float(lines["terrain"].get("slope", 0.0))
    if two_d:
        # Speed along the slope relative to the inlet, and its range in the interior of the ramp.
        lo_x = lines["terrain"]["x_start"] + 3 * lines["terrain"]["knee_half_length"]
        hi_x = lines["terrain"]["x_end"] - 3 * lines["terrain"]["knee_half_length"]
        ranges = {}
        for h in heights:
            vals = [sp for a, _, sp in series[h] if lo_x <= sign * a <= hi_x]
            if vals and inlet[h]:
                ranges["%g" % h] = {"min_over_inlet": min(vals) / inlet[h], "max_over_inlet": max(vals) / inlet[h],
                                    "max_over_min": max(vals) / min(vals)}
        out["ramp_interior_window_x"] = [lo_x, hi_x]
        out["ramp_interior_speed_range"] = ranges
        if slope == 0.0 and ranges:
            # Flat ground: the same numbers are the homogeneity (profile drift) check of the approach flow.
            drift = max(abs(v["max_over_inlet"] - 1.0) for v in ranges.values())
            drift = max(drift, max(abs(v["min_over_inlet"] - 1.0) for v in ranges.values()))
            out["flat_speed_drift_max_rel"] = drift
            s["flags"]["empty_drift_U_ok"] = drift < THRESHOLDS["empty_profile_drift_U"]
        s["flow_metrics"] = out
        return
    b = spec.get("geometry", {}).get("building")
    if b:
        lee = sign * (b["x"][1] if sign > 0 else b["x"][0])        # flow-aligned position of the lee face
        front = sign * (b["x"][0] if sign > 0 else b["x"][1])      # and of the windward face
        height = b["height"]
        for label, h in (("1p5m", 1.5), ("half_H", 0.5 * height)):
            rows = series.get(h)
            if rows is None:
                rows = []
                for i in range(m.nx):
                    u = column_at(i, h, ux)
                    if u is not None:
                        rows.append((sign * xc[i], u, None))
                rows.sort()
            behind = [(a, u) for a, u, _ in rows if a > lee]
            reattach = None
            for (a0, u0), (a1, u1) in zip(behind, behind[1:]):
                if u0 < 0 <= u1:
                    reattach = a0 + (a1 - a0) * (-u0) / (u1 - u0)
            out["recirculation_length_%s_m" % label] = (reattach - lee) if reattach is not None else None
            out["recirculation_length_%s_over_H" % label] = (reattach - lee) / height if reattach is not None else None
        ahead = [(a, u) for a, u, _ in series[1.5] if a < front]
        reverse = [a for a, u in ahead if u < 0]
        out["front_reverse_flow_extent_1p5m_m"] = (front - min(reverse)) if reverse else 0.0
        hole = m.hole
        kr = hole[5]
        roof = []
        for i in range(hole[0], hole[1]):
            cells = [m.cid[(kr * m.ny + j) * m.nx + i] for j in js]
            if all(c >= 0 for c in cells):
                roof.append(sum(ux(c) for c in cells) / len(cells))
        out["roof_first_cell_reverse_fraction"] = sum(1 for u in roof if u < 0) / max(len(roof), 1)
        out["ground_at_faces_m"] = {"windward": ter.ground(sign * front), "lee": ter.ground(sign * lee),
                                    "centre": ter.ground(0.5 * (b["x"][0] + b["x"][1])), "roof": ter.roof}
    if inlet[1.5]:
        best = max(((sp / inlet[1.5], a) for a, _, sp in series[1.5]), default=None)
        out["max_centreline_speed_ratio_1p5m"] = {"ratio": best[0], "at_s": best[1]} if best else None
    if kf is not None:
        out["k_note"] = "kMean is in fields.npz; no k metric is summarised here"
    s["flow_metrics"] = out


def flow_metrics(s, spec, lines, fields):
    """Headline numbers for a quick look on site; the full analysis happens on the dtcc-qes side."""
    if lines.get("terrain"):
        return flow_metrics_terrain(s, spec, lines, fields)
    m = meshmod.StructuredMesh(lines["x"], lines["y"], lines["z"], tuple(lines["hole"]) if lines["hole"] else None)
    U = fields.get("UMean") or fields.get("U")
    k = fields.get("kMean") or fields.get("k")
    source = "UMean" if fields.get("UMean") else "U"
    if U is None:
        return
    zc = m.cell_centres_z()
    xc = [(a + b) / 2 for a, b in zip(m.x, m.x[1:])]
    yc = [(a + b) / 2 for a, b in zip(m.y, m.y[1:])]
    out = {"velocity_source": source}
    angle = spec.get("flow_angle_deg", 0.0)
    d = (math.cos(math.radians(angle)), math.sin(math.radians(angle)))

    def ux(c):
        return U[3 * c] * d[0] + U[3 * c + 1] * d[1]

    def uh(c):
        return math.hypot(U[3 * c], U[3 * c + 1])

    if spec.get("kind") == "empty2d":
        # Drift of the approach profile from the inlet column.
        inlet = _column_cells(m, 0, 0)
        res = {}
        for station in (-88.0, -8.0, 0.0, 128.0, 256.0, 480.0):
            i = min(range(m.nx), key=lambda q: abs(xc[q] - station))
            col = _column_cells(m, i, 0)
            du, dk, rows = 0.0, 0.0, []
            for kk, (a, b) in enumerate(zip(inlet, col)):
                if 2.0 <= zc[kk] <= 100.0:
                    du = max(du, abs(ux(b) - ux(a)) / max(abs(ux(a)), 1e-9))
                    if k is not None:
                        dk = max(dk, abs(k[b] - k[a]) / max(k[a], 1e-12))
            for zq in (2.0, 10.0, 32.0, 64.0, 100.0):
                row = {"z": zq, "U_inlet": _interp_z(zc, [ux(c) for c in inlet], zq),
                       "U_here": _interp_z(zc, [ux(c) for c in col], zq)}
                if k is not None:
                    row["k_inlet"] = _interp_z(zc, [k[c] for c in inlet], zq)
                    row["k_here"] = _interp_z(zc, [k[c] for c in col], zq)
                rows.append(row)
            res["x=%g" % xc[i]] = {"max_rel_dU_2to100m": du, "max_rel_dk_2to100m": dk, "at_heights": rows}
        out["profile_drift_vs_inlet_column"] = res
        at_building = res.get(min(res, key=lambda key: abs(float(key[2:]) - (-8.0))))
        s["flags"]["empty_drift_U_ok"] = at_building["max_rel_dU_2to100m"] < THRESHOLDS["empty_profile_drift_U"]
        s["flags"]["empty_drift_k_ok"] = at_building["max_rel_dk_2to100m"] < THRESHOLDS["empty_profile_drift_k"]
        s["flow_metrics"] = out
        return

    # Building cases: speed ratio at 2 m (interpolated between the two cell layers around 2 m).
    k2 = max(q for q in range(m.nz - 1) if zc[q] <= 2.0)
    w = (2.0 - zc[k2]) / (zc[k2 + 1] - zc[k2])
    inlet_cells = _column_cells(m, 0, m.ny // 2)
    u_in_2 = (1 - w) * uh(inlet_cells[k2]) + w * uh(inlet_cells[k2 + 1])
    best = (0.0, None)
    for j in range(m.ny):
        for i in range(m.nx):
            a, b = m.cid[(k2 * m.ny + j) * m.nx + i], m.cid[((k2 + 1) * m.ny + j) * m.nx + i]
            if a < 0 or b < 0:
                continue
            r = ((1 - w) * uh(a) + w * uh(b)) / u_in_2
            if r > best[0]:
                best = (r, (xc[i], yc[j]))
    out["max_speed_ratio_2m_vs_inlet_2m"] = {"ratio": best[0], "at_xy": best[1], "inlet_speed_2m": u_in_2}
    if abs(angle) < 1e-9 and 0.0 in [round(v, 9) for v in m.y]:
        j0 = [round(v, 9) for v in m.y].index(0.0)
        js = (j0 - 1, j0)

        def centre_ux(i, kk):
            vals = [m.cid[(kk * m.ny + j) * m.nx + i] for j in js]
            if any(c < 0 for c in vals):
                return None
            return sum(ux(c) for c in vals) / 2

        b = spec["geometry"]["building"]
        series = []
        for i in range(m.nx):
            a_, b_ = centre_ux(i, k2), centre_ux(i, k2 + 1)
            if a_ is not None and b_ is not None:
                series.append((xc[i], (1 - w) * a_ + w * b_))
        behind = [(x, u) for x, u in series if x > b["x"][1]]
        reattach = None
        for (x0, u0), (x1, u1) in zip(behind, behind[1:]):
            if u0 < 0 <= u1:
                reattach = x0 + (x1 - x0) * (-u0) / (u1 - u0)
        out["wake_reattachment_x_at_2m"] = reattach
        out["wake_recirculation_length_at_2m_over_H"] = (reattach - b["x"][1]) / b["height"] if reattach else None
        ahead = [(x, u) for x, u in series if x < b["x"][0]]
        reverse = [x for x, u in ahead if u < 0]
        out["front_reverse_flow_extent_at_2m_m"] = (b["x"][0] - min(reverse)) if reverse else 0.0
        kr = next(q for q in range(m.nz) if zc[q] > b["height"])
        roof = [(xc[i], centre_ux(i, kr)) for i in range(m.nx) if b["x"][0] < xc[i] < b["x"][1]]
        out["roof_first_cell_reverse_fraction"] = sum(1 for _, u in roof if u is not None and u < 0) / max(len(roof), 1)
        out["roof_first_cell_height_m"] = zc[kr] - b["height"]
        out["centreline_Ux_at_2m"] = [(x, u) for x, u in series if -40 <= x <= 200]
    s["flow_metrics"] = out


# ------------------------------------------------------------------------------------------- main
def export(run_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    errors = []
    spec, lines = {}, {}
    for name in ("run_spec.json", "mesh_lines.json"):
        try:
            with open(os.path.join(run_dir, name)) as f:
                (spec if name == "run_spec.json" else lines).update(json.load(f))
        except Exception as exc:  # noqa: BLE001
            errors.append("%s: %s" % (name, exc))
    patches = list(lines.get("patches", {}))
    # inputs
    inputs = os.path.join(out_dir, "inputs")
    os.makedirs(inputs, exist_ok=True)
    for rel in ("run_spec.json", "mesh_lines.json", "inflow_profile.csv", "terrain.csv", "system/controlDict.solve",
                "system/controlDict.post", "system/controlDict.solved", "system/controlDict", "system/fvSchemes", "system/fvSolution",
                "system/decomposeParDict", "constant/turbulenceProperties", "constant/transportProperties",
                "constant/polyMesh/boundary", "budget.json"):
        src = os.path.join(run_dir, rel)
        if os.path.exists(src):
            dst = os.path.join(inputs, rel.replace("/", "__"))
            shutil.copy2(src, dst)
    # postProcessing
    pp = os.path.join(run_dir, "postProcessing")
    if os.path.isdir(pp):
        dst = os.path.join(out_dir, "postProcessing")
        if os.path.exists(dst):
            shutil.rmtree(dst)
        shutil.copytree(pp, dst)
    else:
        errors.append("postProcessing/ missing")

    # fields
    fields = {"boundary_yPlus": {}}
    t = latest_time(run_dir)
    exported = []
    if t is None:
        errors.append("no time directory with results")
    else:
        npz = NpzWriter(os.path.join(out_dir, "fields.npz"))
        n_cells = lines.get("n_cells")
        for name in VOL_FIELDS + ["phi"]:
            path = os.path.join(run_dir, t, name)
            if not os.path.exists(path):
                continue
            try:
                typecode = "d" if name in DOUBLE else "f"
                fld = read_field(path, patches, typecode)
                internal = fld["internal"]
                if name not in INTERNAL_SKIP and name != "phi" and internal is not None:
                    ncomp, data, uniform = internal
                    if data is None:
                        data = array(typecode, uniform * (n_cells or 0))
                    n = len(data) // ncomp
                    if n_cells is not None and n != n_cells:
                        raise ValueError("%d cells in field, %d in mesh" % (n, n_cells))
                    npz.add(name, data, (n,) if ncomp == 1 else (n, ncomp))
                    if name in ("U", "UMean", "k", "kMean", "UPrime2Mean"):
                        fields[name] = data
                for p, val in fld["boundary"].items():
                    if val is None or val[1] is None:
                        continue
                    ncomp, data, _ = val
                    n = len(data) // ncomp
                    npz.add("patch.%s.%s" % (p, "Cf" if name == "C" else name), data,
                            (n,) if ncomp == 1 else (n, ncomp))
                    if name == "yPlus":
                        fields["boundary_yPlus"][p] = data
                exported.append(name)
            except Exception as exc:  # noqa: BLE001
                errors.append("field %s: %s" % (name, exc))
        npz.close()

    summary = summarise(run_dir, spec, lines, fields, errors) if lines else {"schema": SCHEMA}
    summary.update({"latest_time": t, "exported_fields": exported, "errors": errors,
                    "fields_npz_layout": "cell arrays in mesh cell order (see inputs/mesh_lines.json); "
                                         "'patch.<patch>.<field>' are face values in patch face order"})
    with open(os.path.join(out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=str)
    return summary


def main(argv=None):
    argv = argv if argv is not None else sys.argv[1:]
    if len(argv) != 2:
        print(__doc__)
        return 2
    try:
        s = export(argv[0], argv[1])
    except Exception:  # noqa: BLE001
        traceback.print_exc()
        return 1
    print("exported %s: latest time %s, %d fields, %d errors" % (argv[0], s.get("latest_time"),
                                                               len(s.get("exported_fields", [])),
                                                               len(s.get("errors", []))))
    for e in s.get("errors", []):
        print("  error:", e)
    print("  flags:", json.dumps(s.get("flags", {})))
    return 0


if __name__ == "__main__":
    sys.exit(main())
