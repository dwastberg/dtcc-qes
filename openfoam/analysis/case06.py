"""Case 06 (block on a 10 % slope): read the terrain-following RANS results and compute what
TERRAIN_PLAN.md 6.10 asks for.

Usage (from the repository root; ``--qes`` needs a dtcc-qes build with terrain, i.e. ``feature/terrain``)::

    .venv/bin/python openfoam/analysis/case06.py --results <dir with block_up_L1/, ...> [--out <dir>] [--qes]

The exported cell arrays (fields.npz) are in mesh order (i fastest, then j, then k, hole cells skipped). With
terrain the z lines are computational heights, so every height here comes from the cell centroids ``C``:
h = C_z - g(C_x), the height above the local ground. Planes at a fixed height above the ground are
interpolated per column, component by component, between the two centres around the target (the 5.6 rule);
a target below the first centre takes that centre's value.

Quantities (6.10, "How to read the results"):

- K_in = |U|(h) / U_inflow(h), U_inflow the analytic inflow log profile at the same height above the ground
  (case 06 and dtcc-qes both use U = A ln((h + z0) / z0), 5 m/s at 10 m, z0 = 0.1 m);
- K_b  = |U_block| / |U_terrain-only| at the same point (the denominator from the 2D run of the same mesh
  and top);
- dK   = K_b(slope) - K_b(flat) at the same flow-aligned (s, y, h);
- recirculation lengths from summary.json (exporter definitions, measured from the lee face).

Runs are named ``<kind>_<level>[_top<metres>][_x<half-length>][_h<largest horizontal cell>]``. The top, the
domain half-length along x and the largest horizontal cell are read from each run's ``inputs/run_spec.json``,
and runs belong together when their case, top, half-length and largest cell agree. Each block run is paired
with the 2D run of the same name suffix and with the flat block of the same group. Points are compared on the
L1 core cell centres (1 m, the core box) outside the footprint.

Sweeps (06b): the top sweep varies the top at a fixed domain; the domain sweep varies the half-length at a
fixed top. Each picks the smallest value at which K_in at the block (1.5 m and 10 m, both directions) changes
by less than 2 % against the next larger one.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from functools import cached_property
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import mesh as meshmod  # noqa: E402

DEFAULT_RESULTS = HERE.parent / "06_block_on_slope" / "SAVE_THIS" / "results"
D, W = 0.25, 0.05            # hit-rate tolerances of TERRAIN_PLAN 6.8 item 12 / validation/aij/metrics.py
Z0, U_REF, Z_REF = 0.1, 5.0, 10.0
H_BLOCK, B_BLOCK = 10.0, 20.0
SLOPE = 0.1
PEDESTRIAN = 1.5
HIGHPASS_M = 20.0            # running-mean length of the high-pass stair metric (one 2 m stair on a 10 % slope)
RAMP_WINDOW = (-100.0, 100.0)
PROFILE_HEIGHTS = (1.5, 5.0, 10.0, 20.0, 50.0, 100.0, 150.0)
BANDS = ((0, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 40), (40, 50))
NAME = re.compile(r"^(?P<kind>block_flat|block_up|block_down|terrain2d_up|terrain2d_down|flat2d)_"
                  r"(?P<level>L1|L067)(?:_top(?P<top>\d+))?(?:_x(?P<x>\d+))?(?:_h(?P<h>\d+))?$")
SWEEP_TOLERANCE = 0.02       # a top or a domain length is large enough when K_in changes by less than this
PARTNER_2D = {"block_flat": "flat2d", "block_up": "terrain2d_up", "block_down": "terrain2d_down"}


def u_inflow(h):
    """The inflow log profile: U = A ln((h + z0) / z0), 5 m/s at 10 m above the ground."""
    return U_REF * np.log((np.asarray(h, dtype=float) + Z0) / Z0) / math.log((Z_REF + Z0) / Z0)


def fackrell_lr(height, width=B_BLOCK, length=B_BLOCK):
    """Fackrell's reattachment length, as the dtcc-qes polygon wake uses it."""
    w, l = width / height, length / height
    return 1.8 * w / (l ** 0.3 * (1.0 + 0.24 * w)) * height


def highpass_range(values, step, length=HIGHPASS_M):
    """max/min of values over their centred running mean (``length`` m); the trend is removed, cell-scale
    oscillation (stair noise) remains."""
    n = max(1, int(round(length / step)))
    if n % 2 == 0:
        n += 1
    v = np.asarray(values, dtype=float)
    mean = np.convolve(v, np.ones(n) / n, mode="valid")
    ratio = v[n // 2: n // 2 + len(mean)] / mean
    return float(ratio.max() / ratio.min())


class Run:
    def __init__(self, root: Path, name: str):
        self.root, self.name = Path(root), name
        self.path = self.root / name
        m = NAME.match(name)
        self.kind = m["kind"] if m else None
        self.level = m["level"] if m else None

    def __repr__(self):
        return f"Run({self.name})"

    @property
    def case(self) -> str:
        return self.spec.get("case_id", "")

    @property
    def top(self) -> int:
        return int(round(self.spec["domain"]["z_top"]))

    @property
    def half(self) -> int:
        """Half-length of the domain along x (the block is at x = 0)."""
        return int(round(self.spec["domain"]["x"][1]))

    @property
    def hmax(self) -> int:
        """The largest horizontal cell (far from the core)."""
        return int(round(self.spec["level_spec"]["delta_max_h"]))

    @property
    def group(self) -> str:
        """What runs that belong together share: case, level, top, domain half-length, largest cell."""
        return f"{self.case}:{self.level}_top{self.top}_x{self.half}_h{self.hmax}"

    def sibling_group(self, level: str | None = None) -> str:
        return self.group.replace(f":{self.level}_", f":{level or self.level}_", 1)

    @cached_property
    def summary(self) -> dict:
        return json.loads((self.path / "summary.json").read_text())

    @cached_property
    def spec(self) -> dict:
        return json.loads((self.path / "inputs" / "run_spec.json").read_text())

    @cached_property
    def lines(self) -> dict:
        return json.loads((self.path / "inputs" / "mesh_lines.json").read_text())

    @cached_property
    def terrain(self):
        return meshmod.Terrain(self.lines["terrain"], self.lines["z_top_physical"])

    @property
    def sign(self) -> float:
        return 1.0 if math.cos(math.radians(self.spec.get("flow_angle_deg", 0.0))) > 0 else -1.0

    @property
    def two_d(self) -> bool:
        return self.spec.get("kind") == "empty2d"

    @cached_property
    def shape(self):
        nx, ny, nz = (len(self.lines[a]) - 1 for a in "xyz")
        return nz, ny, nx

    @cached_property
    def fluid(self):
        mask = np.ones(self.shape, dtype=bool)
        hole = self.lines.get("hole")
        if hole:
            i0, i1, j0, j1, k0, k1 = hole
            mask[k0:k1, j0:j1, i0:i1] = False
        return mask

    @cached_property
    def npz(self):
        return np.load(self.path / "fields.npz")

    def grid(self, name: str) -> np.ndarray:
        values = np.asarray(self.npz[name], dtype=np.float64)
        out = np.full(self.shape + values.shape[1:], np.nan)
        out[self.fluid] = values
        return out

    @cached_property
    def xc(self):
        x = np.asarray(self.lines["x"])
        return 0.5 * (x[1:] + x[:-1])

    @cached_property
    def yc(self):
        y = np.asarray(self.lines["y"])
        return 0.5 * (y[1:] + y[:-1])

    @cached_property
    def height(self) -> np.ndarray:
        """(nz, ny, nx) centroid height above the local ground (NaN in the hole)."""
        C = self.grid("C")
        return C[..., 2] - np.vectorize(self.terrain.ground)(C[..., 0])

    @cached_property
    def U(self) -> np.ndarray:
        return self.grid("UMean")

    @cached_property
    def footprint(self) -> np.ndarray:
        """(ny, nx) True for columns with any building cell."""
        return ~self.fluid.all(axis=0)

    def plane(self, h: float, field: np.ndarray | None = None) -> np.ndarray:
        """(ny, nx, c) mean velocity (or ``field``, (nz, ny, nx, c)) at h above the local ground; NaN over the
        footprint."""
        F = self.U if field is None else field
        H = self.height
        idx = (np.where(np.isnan(H), -np.inf, H) < h).sum(axis=0)   # first layer at or above h
        k1 = np.clip(idx, 1, self.shape[0] - 1)
        k0 = k1 - 1
        h0 = np.take_along_axis(H, k0[None], axis=0)[0]
        h1 = np.take_along_axis(H, k1[None], axis=0)[0]
        w = np.clip((h - h0) / (h1 - h0), 0.0, 1.0)[..., None]
        f0 = np.take_along_axis(F, k0[None, ..., None], axis=0)[0]
        f1 = np.take_along_axis(F, k1[None, ..., None], axis=0)[0]
        out = f0 + w * (f1 - f0)
        out[self.footprint] = np.nan
        return out

    def at(self, xs, ys, h: float) -> np.ndarray:
        """(n, 3) velocity at h above the ground: bilinear in (x, y) of plane(h), weights renormalised over
        columns outside the footprint (2D runs: linear in x)."""
        P = self.plane(h)
        xs, ys = np.atleast_1d(np.asarray(xs, float)), np.atleast_1d(np.asarray(ys, float))
        if self.two_d:
            return np.stack([np.interp(xs, self.xc, P[0, :, c]) for c in range(3)], axis=-1)
        xc, yc = self.xc, self.yc
        i = np.clip(np.searchsorted(xc, xs) - 1, 0, len(xc) - 2)
        j = np.clip(np.searchsorted(yc, ys) - 1, 0, len(yc) - 2)
        fx = np.clip((xs - xc[i]) / (xc[i + 1] - xc[i]), 0, 1)
        fy = np.clip((ys - yc[j]) / (yc[j + 1] - yc[j]), 0, 1)
        tot = np.zeros(xs.shape + (3,))
        wt = np.zeros(xs.shape)
        for dj, wy in ((0, 1 - fy), (1, fy)):
            for di, wx in ((0, 1 - fx), (1, fx)):
                v = P[j + dj, i + di]
                ok = np.isfinite(v).all(axis=-1)
                ww = np.where(ok, wx * wy, 0.0)
                tot += ww[..., None] * np.where(ok[..., None], v, 0.0)
                wt += ww
        return tot / np.where(wt > 1e-12, wt, np.nan)[..., None]

    def speed_at(self, xs, ys, h):
        return np.linalg.norm(self.at(xs, ys, h), axis=-1)

    def cp_at(self, xs, h: float) -> np.ndarray:
        """2D runs: mean kinematic pressure at h above the ground, over 0.5 U_inflow(10 m)^2."""
        P = self.plane(h, self.grid("pMean")[..., None])[0, :, 0]
        return np.interp(np.atleast_1d(np.asarray(xs, float)), self.xc, P) / (0.5 * float(u_inflow(Z_REF)) ** 2)


# ------------------------------------------------------------------------------------------------ points
def core_points(step: float = 1.0, x=(-60.0, 60.0), y=(-30.0, 30.0)):
    """Cell centres of the L1 core box in flow-aligned (s, y), footprint excluded; 1-D arrays."""
    gx = np.arange(x[0] + step / 2, x[1], step)
    gy = np.arange(y[0] + step / 2, y[1], step)
    X, Y = np.meshgrid(gx, gy)
    keep = ~((np.abs(X) < B_BLOCK / 2) & (np.abs(Y) < B_BLOCK / 2))
    return X[keep], Y[keep]


def agree(a, b, d=D / 2, w=W / 2):
    """The two-mesh rule: |a - b| within half the hit-rate tolerance (relative to b, or absolute)."""
    err = np.abs(a - b)
    return (err <= d * np.abs(b)) | (err <= w)


def lee_window(xs, ys, lo, hi, half_width=2.0):
    """Centreline points between lo and hi metres behind the lee face (flow-aligned)."""
    return (np.abs(ys) <= half_width) & (xs > B_BLOCK / 2 + lo) & (xs <= B_BLOCK / 2 + hi)


# ------------------------------------------------------------------------------------------------ report
def health(runs: dict) -> list:
    rows = []
    for name, r in runs.items():
        s = r.summary
        res = s["residuals"]
        budget = json.loads((r.path / "inputs" / "budget.json").read_text())
        rows.append({
            "run": name, "flags_ok": all(s["flags"].values()), "flags": s["flags"],
            "iterations": res["iterations"],
            "worst_final_residual": max(v["final"] for v in res.values() if isinstance(v, dict)),
            "nonorth": s["log"].get("checkMesh_max_non_orthogonality"),
            "time_s": s["log"].get("execution_time_s"), "budget_limited": budget.get("budget_limited"),
            "unsteadiness": s.get("field_unsteadiness", {}).get("max_over_Uref"),
            "bounding": s["log"].get("bounding_messages"), "errors": s.get("errors"),
        })
    return rows


def two_d_report(r: Run) -> dict:
    """Terrain-only (or flat) 2D flow: profiles, confinement, ramp ranges and separation."""
    def k_in(x, h):
        return float(r.speed_at([x], [0.0], h)[0] / u_inflow(h))

    xs = np.arange(-250.0, 250.5, 1.0)
    sp = r.speed_at(xs, np.zeros_like(xs), PEDESTRIAN)
    # The pressure the fixed-velocity inflow starts from, against the block (20 m inside the inflow face).
    # Without friction, |U|^2 = U_in^2 - 2 dp along a streamline, so dp alone predicts K_in at the block.
    inlet = -r.sign * (r.half - 20.0)
    dcp = float(r.cp_at([0.0], 10.0)[0] - r.cp_at([inlet], 10.0)[0])
    bernoulli = {f"{h:g}": float(np.sqrt(max(0.0, 1.0 - dcp * float(u_inflow(Z_REF)) ** 2 / float(u_inflow(h)) ** 2)))
                 for h in (PEDESTRIAN, 10.0, 30.0)}
    window = (xs >= RAMP_WINDOW[0]) & (xs <= RAMP_WINDOW[1])
    U10 = r.at(xs, np.zeros_like(xs), 10.0)
    mid = np.abs(xs) <= 100
    return {
        "top_m": r.top, "half_length_m": r.half, "largest_horizontal_cell_m": r.hmax,
        "profile_at_block_K_in": {f"{h:g}": k_in(0.0, h) for h in PROFILE_HEIGHTS},
        "block_minus_inflow_Cp_10m": dcp, "bernoulli_K_in_at_block": bernoulli,
        "far_flat_x250_K_in": {f"{h:g}": k_in(r.sign * 250.0, h) for h in PROFILE_HEIGHTS},
        "K_in_1p5m_every_20m": {f"{x:+.0f}": float(v / u_inflow(PEDESTRIAN))
                                for x, v in zip(xs, sp) if x % 20 == 0},
        "ramp_1p5m_raw_max_over_min": float(sp[window].max() / sp[window].min()),
        "ramp_1p5m_highpass_max_over_min": highpass_range(sp[window], 1.0),
        "w_over_u_10m_midramp": float(np.median(U10[mid, 2] / U10[mid, 0])),
        "min_first_cell_flow_aligned_u": float(np.nanmin(r.U[0, 0, :, 0] * r.sign)),
    }


def _sweep(two_d: dict, runs: dict, vary: str, fixed: tuple) -> dict:
    """K_in at the block against ``vary`` ("top" or "half"), per series of 2D runs that agree in ``fixed``;
    the change against the next larger value, and the smallest value that passes SWEEP_TOLERANCE."""
    series = {}
    for n, rep in two_d.items():
        r = runs[n]
        key = (r.case, r.kind, r.level) + tuple(getattr(r, f) for f in fixed)
        series.setdefault(key, []).append((getattr(r, vary), n, rep))
    out = {}
    for key, rows in series.items():
        if len(rows) < 2:
            continue
        rows.sort()
        table, passing = [], None
        for (value, n, rep), nxt in zip(rows, rows[1:] + [None]):
            row = {vary: value, "run": n, "block_minus_inflow_Cp_10m": rep["block_minus_inflow_Cp_10m"]}
            ok = True
            for h in ("1.5", "10"):
                row[f"K_in_block_{h}m"] = rep["profile_at_block_K_in"][h]
                if nxt:
                    change = rep["profile_at_block_K_in"][h] / nxt[2]["profile_at_block_K_in"][h] - 1.0
                    row[f"change_to_next_{h}m"] = change
                    ok &= abs(change) < SWEEP_TOLERANCE
                else:
                    ok = False
            row["far_10m"] = rep["far_flat_x250_K_in"]["10"]
            table.append(row)
            if ok and passing is None:
                passing = value
        out[":".join(str(k) for k in key)] = {"rows": table, "smallest_passing": passing}
    return out


def top_sweep(two_d: dict, runs: dict) -> dict:
    return _sweep(two_d, runs, "top", ("half", "hmax"))


def domain_sweep(two_d: dict, runs: dict) -> dict:
    return _sweep(two_d, runs, "half", ("top", "hmax"))


def asymmetry(two_d: dict, runs: dict) -> dict:
    """Upslope against downslope terrain-only K_in at the block: direction mean and half-difference."""
    out = {}
    for n, rep in two_d.items():
        r = runs[n]
        if r.kind != "terrain2d_up":
            continue
        down = n.replace("terrain2d_up", "terrain2d_down", 1)
        if down not in two_d:
            continue
        row = {}
        for h in ("1.5", "10", "20", "50"):
            ku, kd = rep["profile_at_block_K_in"][h], two_d[down]["profile_at_block_K_in"][h]
            row[f"{h}m"] = {"up": ku, "down": kd, "mean": (ku + kd) / 2, "half_difference": (ku - kd) / 2}
        out[r.group] = row
    return out


def block_fields(runs: dict, xs, ys) -> dict:
    """K_in, K_b and the flow-aligned u on the core points for every block run with its 2D partner."""
    fields = {}
    for name, rb in runs.items():
        if not (rb.kind or "").startswith("block_"):
            continue
        r2 = runs.get(name.replace(rb.kind, PARTNER_2D[rb.kind], 1))
        if r2 is None:
            continue
        xp = rb.sign * xs
        for h in (PEDESTRIAN, 5.0):
            Ub = rb.at(xp, ys, h)
            sb = np.linalg.norm(Ub, axis=-1)
            s2 = r2.speed_at(xp, ys, h)
            fields[(name, h)] = {"K_in": sb / u_inflow(h), "K_b": sb / s2, "u_s": rb.sign * Ub[:, 0]}
    return fields


def find(runs, kind, group):
    for n, r in runs.items():
        if r.kind == kind and r.group == group:
            return n
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
    ap.add_argument("--out", type=Path, default=HERE / "output" / "case06")
    ap.add_argument("--qes", action="store_true", help="also solve the ramp with dtcc-qes (terrain build)")
    ap.add_argument("--qes-resolution", type=float, default=2.0)
    a = ap.parse_args(argv)
    names = sorted(p.name for p in a.results.iterdir() if (p / "summary.json").is_file())
    runs = {n: Run(a.results, n) for n in names if NAME.match(n)}
    a.out.mkdir(parents=True, exist_ok=True)
    report = {"results": str(a.results), "runs": list(runs)}

    # 1. health
    report["health"] = health(runs)

    # 2. 2D flows: approach flow, confinement, the terrain-only background, top sweep
    two_d = {n: two_d_report(r) for n, r in runs.items() if r.two_d}
    report["two_d"] = two_d
    report["top_sweep"] = top_sweep(two_d, runs)
    report["domain_sweep"] = domain_sweep(two_d, runs)
    report["asymmetry"] = asymmetry(two_d, runs)

    # 3. block runs: recirculation and forces, ratios to the flat block of the same level and top
    rec = {}
    for n, r in runs.items():
        if r.two_d:
            continue
        fm = r.summary["flow_metrics"]
        rec[n] = {k: fm.get(k) for k in ("recirculation_length_1p5m_m", "recirculation_length_half_H_m",
                                          "front_reverse_flow_extent_1p5m_m", "roof_first_cell_reverse_fraction")}
        rec[n]["Cd_x_inflow_UH"] = abs(r.summary.get("forces", {}).get("Cd_x_frontal_UH") or float("nan"))
        flat = find(runs, "block_flat", r.group)
        if flat and flat != n:
            ff = runs[flat].summary["flow_metrics"]
            for key in ("recirculation_length_1p5m_m", "recirculation_length_half_H_m"):
                if fm.get(key) and ff.get(key):
                    rec[n][key[:-2] + "_ratio_to_flat"] = fm[key] / ff[key]
    report["recirculation"] = rec
    # Gate (b) preview: Fackrell's Lr with the exposed lee-wall height H_l (TERRAIN_PLAN 6.3), slope / flat.
    flat_lr = fackrell_lr(H_BLOCK)
    report["gate_b_preview"] = {
        "note": "QES polygon-wake Lr ratio from H_l alone (F2/F3 use H_l; the cavity frame does not change Lr)",
        "block_up": {"H_l": H_BLOCK - 1.0, "qes_ratio": fackrell_lr(H_BLOCK - 1.0) / flat_lr},
        "block_down": {"H_l": H_BLOCK + 1.0, "qes_ratio": fackrell_lr(H_BLOCK + 1.0) / flat_lr},
    }
    for d in ("block_up", "block_down"):
        for n, v in rec.items():
            if runs[n].kind == d and "recirculation_length_1p5m_ratio_to_flat" in v:
                rans = v["recirculation_length_1p5m_ratio_to_flat"]
                report["gate_b_preview"][d][f"rans_{runs[n].group}"] = rans
                report["gate_b_preview"][d][f"abs_diff_{runs[n].group}"] = abs(
                    report["gate_b_preview"][d]["qes_ratio"] - rans)

    # 4. K_in, K_b, dK on the core points; two-mesh agreement
    xs, ys = core_points()
    fields = block_fields(runs, xs, ys)
    np.savez_compressed(a.out / "core_points.npz", xs=xs, ys=ys,
                        **{f"{q}__{n}__{h:g}": v[q] for (n, h), v in fields.items() for q in v})
    wake_box = (xs > B_BLOCK / 2) & (xs <= B_BLOCK / 2 + 5 * H_BLOCK) & (np.abs(ys) <= 2 * B_BLOCK)
    agreement = {}
    for n1, r1 in runs.items():
        if r1.level != "L1" or not (r1.kind or "").startswith("block_"):
            continue
        n2 = find(runs, r1.kind, r1.sibling_group("L067"))
        for h in (PEDESTRIAN, 5.0):
            f1, f2 = fields.get((n1, h)), fields.get((n2, h))
            if not (f1 and f2):
                continue
            row = {}
            for q in ("K_in", "K_b"):
                ok = agree(f1[q], f2[q])
                diff = np.abs(f1[q] - f2[q])
                row[q] = {"all": float(ok.mean()), "wake_box": float(ok[wake_box].mean()),
                          "median_abs_diff": float(np.nanmedian(diff)),
                          "p95_abs_diff": float(np.nanpercentile(diff, 95))}
            agreement[f"{r1.kind}_top{r1.top}_{h:g}m"] = row
    report["two_mesh_agreement"] = agreement

    dk = {}
    for n, r in runs.items():
        if r.kind not in ("block_up", "block_down"):
            continue
        flat = find(runs, "block_flat", r.group)
        fs, ff = fields.get((n, PEDESTRIAN)), fields.get((flat, PEDESTRIAN))
        if not (fs and ff):
            continue
        delta = fs["K_b"] - ff["K_b"]
        side = (np.abs(xs) <= B_BLOCK / 2) & (np.abs(ys) > B_BLOCK / 2) & (np.abs(ys) <= B_BLOCK / 2 + H_BLOCK)
        front = (xs < -B_BLOCK / 2) & (xs >= -B_BLOCK / 2 - 2 * H_BLOCK) & (np.abs(ys) <= B_BLOCK / 2)
        bands = {}
        for lo, hi in BANDS:
            sel = lee_window(xs, ys, lo, hi)
            bands[f"{lo}-{hi}"] = {"K_b": float(np.nanmean(fs["K_b"][sel])),
                                   "K_b_flat": float(np.nanmean(ff["K_b"][sel])),
                                   "dK": float(np.nanmean(delta[sel])),
                                   "u_s": float(np.nanmean(fs["u_s"][sel]))}
        # D1: the window as declared (within 1H behind the lee face) and as corrected from geometry
        # (from where the ground is 1.5 m below the base, 1.5 m / slope behind the lee face, to 5H).
        start = PEDESTRIAN / SLOPE
        d1 = {"declared_0_to_1H_mean_K_b": float(np.nanmean(fs["K_b"][lee_window(xs, ys, 0, H_BLOCK)])),
              "corrected_window_m": [start, 5 * H_BLOCK],
              "corrected_mean_K_b": float(np.nanmean(fs["K_b"][lee_window(xs, ys, start, 5 * H_BLOCK)])),
              "corrected_reverse_flow_fraction": float(np.mean(fs["u_s"][lee_window(xs, ys, start, 5 * H_BLOCK)] < 0))}
        dk[n] = {
            "wake_box_mean_dK": float(np.nanmean(delta[wake_box])),
            "front_mean_dK": float(np.nanmean(delta[front])), "side_mean_dK": float(np.nanmean(delta[side])),
            "side_max_K_b": float(np.nanmax(fs["K_b"][side])), "flat_side_max_K_b": float(np.nanmax(ff["K_b"][side])),
            "centreline_bands_behind_lee_face_m": bands,
            "D1": d1 if r.kind == "block_down" else None,
        }
    report["delta_K"] = dk

    if a.qes:
        report["qes_ramp"] = qes_ramp(a.qes_resolution, two_d)

    (a.out / "report.json").write_text(json.dumps(report, indent=1, default=float))
    print_summary(report)
    print(f"\nfull report: {a.out / 'report.json'}")


# ------------------------------------------------------------------------------------------------ dtcc-qes
def qes_ramp(resolution: float, two_d: dict, z_top: float = 200.0) -> dict:
    """dtcc-qes terrain-only solve of the case-06 ramp (stair steps), wind up and down the slope.

    The domain matches the OpenFOAM one (x +-300 m, y +-90 m, 200 m above the datum). Reported: K_in at the
    block and on the far flat, the raw and high-pass ranges at 1.5 m over the ramp interior, and the
    reversibility of the projection (max |u(down) + u(up)|).
    """
    from affine import Affine
    from dtcc_core.model import City, Raster
    from dtcc_qes import wind
    from dtcc_qes.terrain import Terrain

    ter = meshmod.Terrain({"type": "ramp_x", "slope": SLOPE, "x_start": -160.0, "x_end": 160.0,
                           "knee_half_length": 20.0}, z_top)
    pix, x0, y0, width, height = 0.5, -320.0, -110.0, 640.0, 220.0
    xr = x0 + (np.arange(int(width / pix)) + 0.5) * pix
    yr = y0 + height - (np.arange(int(height / pix)) + 0.5) * pix
    xx, _ = np.meshgrid(xr, yr)
    city = City()
    city.add_terrain(Raster(data=np.vectorize(ter.ground)(xx).astype(np.float64),
                            georef=Affine(pix, 0, x0, 0, -pix, y0 + height), crs=""))
    out, velocity = {"resolution_m": resolution, "z_top_m": z_top}, {}
    for direction, label in ((270.0, "up"), (90.0, "down")):
        res = wind.run(city, wind.LogProfile(U_REF, direction), resolution=resolution,
                       bounds=(-300.0, -90.0, 0.0, 300.0, 90.0, z_top), terrain=Terrain())
        velocity[label] = np.asarray(res.velocity, dtype=np.float64)
        xc = res.origin[0] + np.asarray(res.x, dtype=float)
        row = {"max_divergence": float(res.diagnostics.max_divergence)}
        for h in (PEDESTRIAN, 10.0):
            sp = np.asarray(res.sample(h, method="linear").speed, dtype=float)
            line = sp[sp.shape[0] // 2]
            k = line / float(u_inflow(h))
            sign = 1.0 if label == "up" else -1.0
            window = (xc >= RAMP_WINDOW[0]) & (xc <= RAMP_WINDOW[1])
            row[f"{h:g}m"] = {"K_in_block": float(np.interp(0.0, xc, k)),
                              "K_in_far_flat": float(np.interp(sign * 250.0, xc, k)),
                              "K_in_far_upstream": float(np.interp(-sign * 250.0, xc, k)),
                              "ramp_raw_max_over_min": float(line[window].max() / line[window].min()),
                              "ramp_highpass_max_over_min": highpass_range(line[window], resolution)}
        rans = two_d.get(f"terrain2d_{label}_L1")
        if rans:
            row["rans_L1_K_in_block"] = {h: rans["profile_at_block_K_in"][h] for h in ("1.5", "10")}
        out[label] = row
    fluid = np.isfinite(velocity["up"]).all(axis=-1) & np.isfinite(velocity["down"]).all(axis=-1)
    out["reversibility_max_abs_u_up_plus_u_down"] = float(np.abs(velocity["up"] + velocity["down"])[fluid].max())
    return out


def print_summary(rep: dict):
    def f(v, nd=3):
        return "-" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))

    print("== health")
    for h in rep["health"]:
        print(f"  {h['run']:28s} ok={h['flags_ok']} it={h['iterations']} res={h['worst_final_residual']:.1e} "
              f"nonorth={f(h['nonorth'], 1)} t={f(h['time_s'], 0)}s budget_limited={h['budget_limited']}")
    print("== 2D: K_in profile at the block (x = 0) and on the far flat (x = +-250)")
    for n, v in rep["two_d"].items():
        prof = " ".join(f"{k}:{x:.3f}" for k, x in v["profile_at_block_K_in"].items())
        far = " ".join(f"{k}:{x:.3f}" for k, x in v["far_flat_x250_K_in"].items())
        print(f"  {n:24s} block {prof}\n  {'':24s} far   {far}")
        print(f"  {'':24s} ramp 1.5 m raw {v['ramp_1p5m_raw_max_over_min']:.3f} high-pass "
              f"{v['ramp_1p5m_highpass_max_over_min']:.4f}  w/u(10 m) {v['w_over_u_10m_midramp']:.3f}  "
              f"min u first cell {v['min_first_cell_flow_aligned_u']:.2f}")
        print(f"  {'':24s} Cp(block) - Cp(inflow) at 10 m {v['block_minus_inflow_Cp_10m']:+.3f}; frictionless K_in "
              + " ".join(f"{h}:{k:.3f}" for h, k in v["bernoulli_K_in_at_block"].items()))
    for title, key in (("top sweep", "top_sweep"), ("domain sweep (half-length along x)", "domain_sweep")):
        if rep[key]:
            print(f"== {title}: K_in at the block, change against the next larger value")
            for k, v in rep[key].items():
                print(f"  {k}  smallest passing ({SWEEP_TOLERANCE:.0%}): {v['smallest_passing']}")
                for row in v["rows"]:
                    print("    " + " ".join(f"{a}={f(b)}" for a, b in row.items() if a != "run"))
    if rep["asymmetry"]:
        print("== terrain-only K_in at the block: upslope, downslope, mean, half-difference")
        for g, row in rep["asymmetry"].items():
            print(f"  {g:44s} " + "  ".join(f"{h}: {d['up']:.3f} {d['down']:.3f} {d['mean']:.3f} "
                                             f"{d['half_difference']:.3f}" for h, d in row.items()))
    print("== recirculation (from the lee face) and ratios to the flat block")
    for n, v in rep["recirculation"].items():
        print(f"  {n:28s} " + " ".join(f"{k.replace('recirculation_length_', 'Lr_')}={f(x)}" for k, x in v.items()))
    print("== gate (b) preview:", json.dumps(rep["gate_b_preview"], default=float))
    print("== two-mesh agreement (fraction within D/2, W/2)")
    for k, v in rep["two_mesh_agreement"].items():
        print(f"  {k:28s} " + " ".join(f"{q}: all {d['all']:.3f} wake {d['wake_box']:.3f} med {d['median_abs_diff']:.3f} "
                                       f"p95 {d['p95_abs_diff']:.3f}" for q, d in v.items()))
    print("== dK and D1")
    for n, v in rep["delta_K"].items():
        print(f"  {n:28s} wake-box mean dK {v['wake_box_mean_dK']:+.3f} front {v['front_mean_dK']:+.3f} "
              f"side {v['side_mean_dK']:+.3f} side max K_b {v['side_max_K_b']:.3f} (flat {v['flat_side_max_K_b']:.3f})")
        for b, d in v["centreline_bands_behind_lee_face_m"].items():
            print(f"      {b:6s} K_b {d['K_b']:.3f} flat {d['K_b_flat']:.3f} dK {d['dK']:+.3f} u_s {d['u_s']:+.3f}")
        if v["D1"]:
            print("      D1:", json.dumps(v["D1"], default=float))
    if "qes_ramp" in rep:
        print("== dtcc-qes ramp:", json.dumps(rep["qes_ramp"], indent=1, default=float))


if __name__ == "__main__":
    main()
