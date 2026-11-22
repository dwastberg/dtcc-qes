"""Read the OpenFOAM reference results (SAVE_THIS/results/<run>/) back onto their structured grid.

The exported cell arrays (fields.npz) are in mesh order: i (x) fastest, then j (y), then k (z), with the
building cells skipped (inputs/mesh_lines.json). ``Run.grid`` returns a field as a (nz, ny, nx[, c]) array
with NaN inside the building, and ``Run.sample`` interpolates trilinearly on the cell centres, ignoring
building cells (the weights are renormalised over fluid cells).
"""

from __future__ import annotations

import json
from functools import cached_property
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CASES = ("01_empty_domain", "02_case_a_0deg_mesh", "03_case_a_0deg_sst", "04_case_a_45deg")


def results_dir(case: str) -> Path:
    return ROOT / case / "SAVE_THIS" / "results"


def runs(case: str) -> list[str]:
    base = results_dir(case)
    return sorted(p.name for p in base.iterdir() if (p / "summary.json").is_file())


class Run:
    def __init__(self, case: str, name: str):
        self.case, self.name = case, name
        self.path = results_dir(case) / name

    def __repr__(self):
        return f"Run({self.case}/{self.name})"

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
    def budget(self) -> dict:
        return json.loads((self.path / "inputs" / "budget.json").read_text())

    @cached_property
    def npz(self):
        return np.load(self.path / "fields.npz")

    @property
    def closure(self) -> str:
        return self.spec["closure"]

    @property
    def level(self) -> str:
        return self.spec["level"]

    @property
    def delta(self) -> float:
        return float(self.spec["level_spec"]["delta"])

    @property
    def u_ref(self) -> float:
        return float(self.spec["inflow_profile"]["reference_speed_ms"])

    @cached_property
    def faces(self) -> tuple:
        return tuple(np.asarray(self.lines[a], dtype=np.float64) for a in "xyz")

    @cached_property
    def centres(self) -> tuple:
        return tuple(0.5 * (f[1:] + f[:-1]) for f in self.faces)

    @property
    def shape(self) -> tuple:
        x, y, z = self.centres
        return len(z), len(y), len(x)

    @cached_property
    def fluid(self) -> np.ndarray:
        """(nz, ny, nx) True for fluid cells."""
        mask = np.ones(self.shape, dtype=bool)
        hole = self.lines.get("hole")
        if hole:
            i0, i1, j0, j1, k0, k1 = hole
            mask[k0:k1, j0:j1, i0:i1] = False
        return mask

    def grid(self, name: str) -> np.ndarray:
        values = np.asarray(self.npz[name], dtype=np.float64)
        extra = values.shape[1:]
        out = np.full(self.shape + extra, np.nan)
        out[self.fluid] = values
        return out

    def sample(self, points, name: str, grid: np.ndarray | None = None) -> np.ndarray:
        """Trilinear interpolation of a cell field at points (n, 3); NaN outside the fluid.

        Points between a wall and the first cell centre take the nearest centre's value in that direction
        (clamped), as OpenFOAM's cell values do.
        """
        field = self.grid(name) if grid is None else grid
        return trilinear(self.centres, self.fluid, field, points)


def trilinear(centres, fluid, field, points) -> np.ndarray:
    x, y, z = centres
    pts = np.atleast_2d(np.asarray(points, dtype=np.float64))
    extra = field.shape[3:]
    idx, frac = [], []
    for axis, c in enumerate((x, y, z)):
        p = np.clip(pts[:, axis], c[0], c[-1])
        i = np.clip(np.searchsorted(c, p) - 1, 0, len(c) - 2)
        idx.append(i)
        frac.append((p - c[i]) / (c[i + 1] - c[i]))
    i, j, k = idx
    fx, fy, fz = frac
    total = np.zeros((len(pts),) + extra)
    weight = np.zeros(len(pts))
    for dk in (0, 1):
        wz = fz if dk else 1 - fz
        for dj in (0, 1):
            wy = fy if dj else 1 - fy
            for di in (0, 1):
                wx = fx if di else 1 - fx
                w = wx * wy * wz
                ok = fluid[k + dk, j + dj, i + di]
                v = field[k + dk, j + dj, i + di]
                w = np.where(ok, w, 0.0)
                total += (w.reshape((-1,) + (1,) * len(extra))) * np.where(
                    ok.reshape((-1,) + (1,) * len(extra)), v, 0.0)
                weight += w
    out = total / np.where(weight > 1e-12, weight, np.nan).reshape((-1,) + (1,) * len(extra))
    return out


def read_xy(path: Path) -> np.ndarray:
    return np.loadtxt(path, ndmin=2)


def sample_set(run: Run, name: str) -> dict:
    """An OpenFOAM uniform/cloud set as {column: array}; columns from the file name (ESI raw format)."""
    folder = run.path / "postProcessing" / "sampleSets"
    times = sorted(folder.iterdir(), key=lambda p: float(p.name))
    import re
    files = [f for f in times[-1].iterdir()
             if re.split(r"_(?=(?:epsilon|k|nut|omega|p|U)_)", f.stem, maxsplit=1)[0] == name]
    if not files:
        raise FileNotFoundError(f"{name} in {times[-1]}")
    f = files[0]
    fields = f.stem[len(name) + 1:].split("_")
    data = read_xy(f)
    out = {"x": data[:, 0], "y": data[:, 1], "z": data[:, 2]}
    col = 3
    width = {"U": 3, "UMean": 3, "UPrime2Mean": 6}
    for field in fields:
        n = width.get(field, 1)
        out[field] = data[:, col:col + n] if n > 1 else data[:, col]
        col += n
    return out


def all_runs(case: str) -> list[Run]:
    return [Run(case, name) for name in runs(case)]
