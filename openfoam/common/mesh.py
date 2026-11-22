"""Structured hexahedral meshes with one rectangular building removed, written as an OpenFOAM polyMesh.

Only the Python standard library is used, so the cases run on any machine with python3 and OpenFOAM.

The grid is a tensor product of three sets of grid lines. Inside a "core" box the spacing is uniform
(``delta``); outside it the spacing grows geometrically by ``ratio`` up to ``delta_max`` and is then
rescaled to land exactly on the domain boundary. Building faces must lie on core grid lines, so the
building is represented exactly (no staircase) and the cell set inside it is simply left out.

Cell numbering: i (x) fastest, then j (y), then k (z), skipping the building cells. The exporter and the
analysis on the dtcc-qes side rely on this ordering together with ``mesh_lines.json``.

Patch names: west (x-), east (x+), south (y-), north (y+), ground (z-), top (z+), building.
"""

from __future__ import annotations

import json
import math
import os
from array import array

PATCH_ORDER = ("ground", "building", "west", "east", "south", "north", "top")


def graded_segment(length: float, first: float, ratio: float, largest: float) -> list:
    """Cell sizes covering ``length``: first*ratio, first*ratio^2, ... capped at ``largest``, rescaled to fit."""
    if length <= 0:
        return []
    sizes = []
    size = first
    total = 0.0
    while total < length - 1e-9:
        size = min(size * ratio, largest)
        sizes.append(size)
        total += size
    # Drop a final sliver if removing it and stretching the rest is closer to the target.
    if len(sizes) > 1 and (total - length) > 0.5 * sizes[-1]:
        total -= sizes.pop()
    scale = length / total
    return [s * scale for s in sizes]


def grid_lines(lo: float, hi: float, core_lo: float, core_hi: float, delta: float, ratio: float,
               delta_max: float) -> list:
    """Grid lines from ``lo`` to ``hi``: uniform ``delta`` on [core_lo, core_hi], graded outside."""
    if not (lo <= core_lo < core_hi <= hi):
        raise ValueError(f"core [{core_lo}, {core_hi}] must lie inside [{lo}, {hi}]")
    n_core = (core_hi - core_lo) / delta
    if abs(n_core - round(n_core)) > 1e-6:
        raise ValueError(f"core length {core_hi - core_lo} is not a multiple of delta {delta}")
    n_core = int(round(n_core))
    core = [core_lo + delta * i for i in range(n_core + 1)]
    above = graded_segment(hi - core_hi, delta, ratio, delta_max)
    below = graded_segment(core_lo - lo, delta, ratio, delta_max)
    lines = []
    position = core_lo
    for size in below:
        position -= size
        lines.append(position)
    lines = lines[::-1] + core
    position = core_hi
    for size in above:
        position += size
        lines.append(position)
    lines[0], lines[-1] = lo, hi
    return [round(v, 9) for v in lines]


def _index_range(lines: list, lo: float, hi: float) -> tuple:
    """(first cell, end cell) whose cells exactly span [lo, hi]; raises if lo/hi are not grid lines."""
    def find(value):
        for i, v in enumerate(lines):
            if abs(v - value) < 1e-6:
                return i
        raise ValueError(f"{value} is not a grid line; building faces must lie on core grid lines")
    return find(lo), find(hi)


class StructuredMesh:
    """Tensor-product grid with an optional removed box of cells (the building)."""

    def __init__(self, x: list, y: list, z: list, hole: tuple | None = None):
        self.x, self.y, self.z = list(x), list(y), list(z)
        self.nx, self.ny, self.nz = len(x) - 1, len(y) - 1, len(z) - 1
        self.hole = hole  # (i0, i1, j0, j1, k0, k1), half-open cell index ranges
        nx, ny, nz = self.nx, self.ny, self.nz
        # Cell ids, -1 inside the hole.
        self.cid = array("l", [0]) * (nx * ny * nz)
        n = 0
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    flat = (k * ny + j) * nx + i
                    if self._in_hole(i, j, k):
                        self.cid[flat] = -1
                    else:
                        self.cid[flat] = n
                        n += 1
        self.n_cells = n
        # Point ids, -1 for points used only by hole cells.
        npx, npy, npz = nx + 1, ny + 1, nz + 1
        ux = [self._axis_unused(p, nx, 0) for p in range(npx)]
        uy = [self._axis_unused(p, ny, 1) for p in range(npy)]
        uz = [self._axis_unused(p, nz, 2) for p in range(npz)]
        self.pid = array("l", [0]) * (npx * npy * npz)
        n = 0
        for k in range(npz):
            for j in range(npy):
                row_unused = uy[j] and uz[k]
                base = (k * npy + j) * npx
                for i in range(npx):
                    if row_unused and ux[i]:
                        self.pid[base + i] = -1
                    else:
                        self.pid[base + i] = n
                        n += 1
        self.n_points = n

    def _in_hole(self, i, j, k):
        h = self.hole
        return h is not None and h[0] <= i < h[1] and h[2] <= j < h[3] and h[4] <= k < h[5]

    def _axis_unused(self, p, n, axis):
        """True when every cell adjacent to grid line ``p`` along ``axis`` lies inside the hole's range."""
        if self.hole is None:
            return False
        a, b = self.hole[2 * axis], self.hole[2 * axis + 1]
        cells = [c for c in (p - 1, p) if 0 <= c < n]
        return all(a <= c < b for c in cells)

    # ------------------------------------------------------------------ geometry helpers
    def cell_centres_z(self):
        return [(self.z[k] + self.z[k + 1]) / 2 for k in range(self.nz)]

    def active_cells(self):
        """Yield (i, j, k) of every cell in id order."""
        nx, ny = self.nx, self.ny
        cid = self.cid
        for k in range(self.nz):
            for j in range(ny):
                base = (k * ny + j) * nx
                for i in range(nx):
                    if cid[base + i] >= 0:
                        yield i, j, k

    # ------------------------------------------------------------------ writer
    def write(self, directory: str, patch_types: dict, empty_patches=()) -> dict:
        """Write points, faces, owner, neighbour and boundary; return patch metadata.

        ``patch_types`` maps patch name to "patch", "wall" or "empty". Patches with no faces are omitted
        (e.g. "building" for an empty domain). Returns {patch: {"nFaces", "startFace", "face_k", "face_ij"}}
        where face_k is the k index of each face's cell and face_ij the in-plane index used for inflow values.
        """
        os.makedirs(directory, exist_ok=True)
        nx, ny, nz = self.nx, self.ny, self.nz
        npx, npy = nx + 1, ny + 1
        cid, pid = self.cid, self.pid
        sxy = npx * npy

        def P(i, j, k):
            return pid[k * sxy + j * npx + i]

        boundary = {name: {"faces": [], "owner": array("l"), "face_k": array("l")} for name in PATCH_ORDER}

        def add(patch, owner, pts, k):
            b = boundary[patch]
            b["faces"].append("4(%d %d %d %d)" % pts)
            b["owner"].append(owner)
            b["face_k"].append(k)

        tmp_faces = os.path.join(directory, "faces.internal.tmp")
        tmp_owner = os.path.join(directory, "owner.internal.tmp")
        tmp_neigh = os.path.join(directory, "neighbour.internal.tmp")
        n_internal = 0
        with open(tmp_faces, "w") as ff, open(tmp_owner, "w") as fo, open(tmp_neigh, "w") as fn:
            fbuf, obuf, nbuf = [], [], []
            for k in range(nz):
                for j in range(ny):
                    base = (k * ny + j) * nx
                    for i in range(nx):
                        c = cid[base + i]
                        if c < 0:
                            continue
                        # +x
                        if i + 1 < nx:
                            n = cid[base + i + 1]
                            pts = (P(i + 1, j, k), P(i + 1, j + 1, k), P(i + 1, j + 1, k + 1), P(i + 1, j, k + 1))
                            if n >= 0:
                                fbuf.append("4(%d %d %d %d)" % pts); obuf.append(c); nbuf.append(n)
                            else:
                                add("building", c, pts, k)
                        else:
                            add("east", c, (P(i + 1, j, k), P(i + 1, j + 1, k), P(i + 1, j + 1, k + 1),
                                            P(i + 1, j, k + 1)), k)
                        # +y
                        if j + 1 < ny:
                            n = cid[base + nx + i]
                            pts = (P(i, j + 1, k), P(i, j + 1, k + 1), P(i + 1, j + 1, k + 1), P(i + 1, j + 1, k))
                            if n >= 0:
                                fbuf.append("4(%d %d %d %d)" % pts); obuf.append(c); nbuf.append(n)
                            else:
                                add("building", c, pts, k)
                        else:
                            add("north", c, (P(i, j + 1, k), P(i, j + 1, k + 1), P(i + 1, j + 1, k + 1),
                                             P(i + 1, j + 1, k)), k)
                        # +z
                        if k + 1 < nz:
                            n = cid[base + nx * ny + i]
                            pts = (P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1))
                            if n >= 0:
                                fbuf.append("4(%d %d %d %d)" % pts); obuf.append(c); nbuf.append(n)
                            else:
                                add("building", c, pts, k)
                        else:
                            add("top", c, (P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1),
                                           P(i, j + 1, k + 1)), k)
                        # -x, -y, -z: domain boundary or hole
                        if i == 0:
                            add("west", c, (P(i, j, k), P(i, j, k + 1), P(i, j + 1, k + 1), P(i, j + 1, k)), k)
                        elif cid[base + i - 1] < 0:
                            add("building", c, (P(i, j, k), P(i, j, k + 1), P(i, j + 1, k + 1), P(i, j + 1, k)), k)
                        if j == 0:
                            add("south", c, (P(i, j, k), P(i + 1, j, k), P(i + 1, j, k + 1), P(i, j, k + 1)), k)
                        elif cid[base - nx + i] < 0:
                            add("building", c, (P(i, j, k), P(i + 1, j, k), P(i + 1, j, k + 1), P(i, j, k + 1)), k)
                        if k == 0:
                            add("ground", c, (P(i, j, k), P(i, j + 1, k), P(i + 1, j + 1, k), P(i + 1, j, k)), k)
                        elif cid[base - nx * ny + i] < 0:
                            add("building", c, (P(i, j, k), P(i, j + 1, k), P(i + 1, j + 1, k), P(i + 1, j, k)), k)
                    if len(fbuf) > 200000:
                        n_internal += len(fbuf)
                        ff.write("\n".join(fbuf) + "\n"); fo.write("\n".join(map(str, obuf)) + "\n")
                        fn.write("\n".join(map(str, nbuf)) + "\n")
                        fbuf, obuf, nbuf = [], [], []
            if fbuf:
                n_internal += len(fbuf)
                ff.write("\n".join(fbuf) + "\n"); fo.write("\n".join(map(str, obuf)) + "\n")
                fn.write("\n".join(map(str, nbuf)) + "\n")

        patches = [p for p in PATCH_ORDER if boundary[p]["faces"]]
        n_boundary = sum(len(boundary[p]["faces"]) for p in patches)
        n_faces = n_internal + n_boundary
        note = "nPoints:%d  nCells:%d  nFaces:%d  nInternalFaces:%d" % (self.n_points, self.n_cells, n_faces,
                                                                        n_internal)

        # points
        with open(os.path.join(directory, "points"), "w") as f:
            f.write(_header("vectorField", "points"))
            f.write("%d\n(\n" % self.n_points)
            buf = []
            for k in range(nz + 1):
                zk = self.z[k]
                for j in range(npy):
                    yj = self.y[j]
                    base = k * sxy + j * npx
                    for i in range(npx):
                        if pid[base + i] >= 0:
                            buf.append("(%.15g %.15g %.15g)" % (self.x[i], yj, zk))
                if len(buf) > 200000:
                    f.write("\n".join(buf) + "\n"); buf = []
            if buf:
                f.write("\n".join(buf) + "\n")
            f.write(")\n")

        def assemble(name, cls, count, tmp, extra_lines):
            with open(os.path.join(directory, name), "w") as f:
                f.write(_header(cls, name, note if name in ("owner", "neighbour") else None))
                f.write("%d\n(\n" % count)
                with open(tmp) as src:
                    while True:
                        chunk = src.read(1 << 24)
                        if not chunk:
                            break
                        f.write(chunk)
                for line in extra_lines:
                    f.write(line)
                f.write(")\n")
            os.remove(tmp)

        def boundary_faces():
            for p in patches:
                yield "\n".join(boundary[p]["faces"]) + "\n"

        def boundary_owners():
            for p in patches:
                yield "\n".join(map(str, boundary[p]["owner"])) + "\n"

        assemble("faces", "faceList", n_faces, tmp_faces, boundary_faces())
        assemble("owner", "labelList", n_faces, tmp_owner, boundary_owners())
        assemble("neighbour", "labelList", n_internal, tmp_neigh, [])

        meta = {}
        start = n_internal
        with open(os.path.join(directory, "boundary"), "w") as f:
            f.write(_header("polyBoundaryMesh", "boundary"))
            f.write("%d\n(\n" % len(patches))
            for p in patches:
                kind = "empty" if p in empty_patches else patch_types.get(p, "patch")
                n = len(boundary[p]["faces"])
                group = "\n        inGroups        1(%s);" % kind if kind in ("wall", "empty") else ""
                f.write("    %s\n    {\n        type            %s;%s\n        nFaces          %d;\n"
                        "        startFace       %d;\n    }\n" % (p, kind, group, n, start))
                meta[p] = {"nFaces": n, "startFace": start, "type": kind, "face_k": boundary[p]["face_k"]}
                start += n
            f.write(")\n")
        self.n_faces, self.n_internal_faces = n_faces, n_internal
        return meta

    def summary(self) -> dict:
        def spacing(lines):
            d = [b - a for a, b in zip(lines, lines[1:])]
            growth = max(max(d[i + 1] / d[i], d[i] / d[i + 1]) for i in range(len(d) - 1)) if len(d) > 1 else 1.0
            return {"n": len(d), "min": min(d), "max": max(d), "max_neighbour_ratio": growth}
        return {"n_cells": self.n_cells, "n_points": self.n_points, "nx": self.nx, "ny": self.ny, "nz": self.nz,
                "hole": self.hole, "x": spacing(self.x), "y": spacing(self.y), "z": spacing(self.z)}

    def write_lines(self, path: str, extra: dict | None = None):
        data = {"schema": "dtcc-qes-openfoam-mesh-lines-v1",
                "cell_order": "i (x) fastest, then j (y), then k (z); cells inside the hole are skipped",
                "hole": self.hole, "x": self.x, "y": self.y, "z": self.z, "n_cells": self.n_cells}
        if extra:
            data.update(extra)
        with open(path, "w") as f:
            json.dump(data, f, indent=1)


def _header(cls: str, obj: str, note: str | None = None) -> str:
    note_line = '    note        "%s";\n' % note if note else ""
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n%s"
            '    location    "constant/polyMesh";\n    object      %s;\n}\n\n' % (cls, note_line, obj))


def build_mesh(domain: dict, core: dict, level: dict, building: dict | None, two_d_width: float | None = None):
    """Grid lines and hole for a case. ``two_d_width`` gives a one-cell-thick mesh in y (2D runs)."""
    delta, ratio = level["delta"], level["ratio"]
    x = grid_lines(domain["x"][0], domain["x"][1], core["x"][0], core["x"][1], delta, ratio, level["delta_max_h"])
    if two_d_width is None:
        y = grid_lines(domain["y"][0], domain["y"][1], core["y"][0], core["y"][1], delta, ratio,
                       level["delta_max_h"])
    else:
        y = [0.0, float(two_d_width)]
    z = grid_lines(0.0, domain["z_top"], 0.0, core["z_top"], level.get("delta_z", delta), ratio,
                   level["delta_max_z"])
    hole = None
    if building:
        i0, i1 = _index_range(x, *building["x"])
        j0, j1 = _index_range(y, *building["y"])
        k0, k1 = _index_range(z, 0.0, building["height"])
        hole = (i0, i1, j0, j1, k0, k1)
    return StructuredMesh(x, y, z, hole)


def estimate_cells(domain, core, level, building=None, two_d_width=None) -> int:
    """Cell count without building the id arrays."""
    delta, ratio = level["delta"], level["ratio"]
    x = grid_lines(domain["x"][0], domain["x"][1], core["x"][0], core["x"][1], delta, ratio, level["delta_max_h"])
    y = [0.0, 1.0] if two_d_width else grid_lines(domain["y"][0], domain["y"][1], core["y"][0], core["y"][1],
                                                   delta, ratio, level["delta_max_h"])
    z = grid_lines(0.0, domain["z_top"], 0.0, core["z_top"], level.get("delta_z", delta), ratio,
                   level["delta_max_z"])
    n = (len(x) - 1) * (len(y) - 1) * (len(z) - 1)
    if building:
        n -= int(round((building["x"][1] - building["x"][0]) / delta)) * \
            int(round((building["y"][1] - building["y"][0]) / delta)) * \
            int(round(building["height"] / level.get("delta_z", delta)))
    return n


if __name__ == "__main__":  # quick size table
    dom = {"x": [-168.0, 488.0], "y": [-168.0, 168.0], "z_top": 192.0}
    cor = {"x": [-24.0, 56.0], "y": [-32.0, 32.0], "z_top": 48.0}
    bld = {"x": [-8.0, 8.0], "y": [-8.0, 8.0], "height": 32.0}
    for d in (4.0, 1.0, 0.5):
        lv = {"delta": d, "ratio": 1.1, "delta_max_h": 16.0, "delta_max_z": 8.0}
        print(d, estimate_cells(dom, cor, lv, bld), math.nan)
