"""How many building wakes cover each AIJ probe (CASE_D_PLAN.md, step 1). Diagnostic; no physics change.

    python validation/wake_overlap.py --cases D E --errors OUTPUT/<arm>/runs [--output FILE.npz]

Each configuration is built as run_full_validation.py builds it (``runner.inputs``) and solved once with
the read-only construction trace, which records the faces of the probe cells after every building's pass.
Over the wake stage (code 2: per building, the cavity overwrites, the far wake multiplies) it counts per
probe and direction:

  n_far  buildings whose far wake multiplied the probe's horizontal faces (0 <= new/old < 1, same sign),
  n_cav  buildings that otherwise changed them (cavity overwrite),
  F      horizontal speed after the wake stage / before it (the compounded wake factor).

The control errors (simulated K - measured K) come from stored run records (``--errors``), matched by probe.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import compare, runner

STAGE_BEFORE, STAGE_AFTER = "cavity", "wake"


def probe_cells(model, probes):
    """Physical (i, j, k) of the cell containing each probe (global x, y; z above ground)."""
    from dtcc_qes import wind
    prepared = model._prepared
    origin, spacing = prepared.origin, float(prepared.resolution)
    nz, ny, nx = prepared.domain["shape"]
    centres = wind._layer_heights(prepared)
    xyz = np.asarray(probes.xyz, dtype=np.float64)
    i = np.floor((xyz[:, 0] - origin[0]) / spacing).astype(int)
    j = np.floor((xyz[:, 1] - origin[1]) / spacing).astype(int)
    k = np.array([int(np.abs(centres - z).argmin()) for z in xyz[:, 2]])
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    return np.column_stack([i, j, k]), inside


def trace(spec):
    """Per probe: n_far, n_cav, F, final wake-stage flag; probe ids."""
    from dtcc_qes import _qes, wind
    args = runner.inputs(spec)
    run = dict(args["run"])
    model = wind.prepare(args["city"], args["profile"], **run)
    try:
        cells, inside = probe_cells(model, args["probes"])
        origin = model._prepared.origin
        use = np.nonzero(inside)[0]
        unique, back = np.unique(cells[use], axis=0, return_inverse=True)  # probes sharing a cell
        condition = wind._native_condition(model._prepared.domain["profile"])
        options = wind._native_solver(wind.Solver(method="sor", max_iterations=1))  # trace control runs SOR only
        xy = np.asarray(args["probes"].xyz, dtype=np.float64)
        region = (float(xy[:, 0].min() - 10), float(xy[:, 0].max() + 10), float(xy[:, 1].min() - 10), float(xy[:, 1].max() + 10))
        monitor = wind.MonitorSpec(region=region, heights=(), frame="world", history_limit=4,
                                   receptors=(wind.Receptor("p", *map(float, xy[0]), required=False),))
        control = wind.Solver(max_iterations=1, max_solve_seconds=3600, checkpoint_interval=1,
                              monitor=monitor)._native(model._prepared.origin, None)
        n_buildings = len(model._prepared.arrays["heights"])
        # One frame per building and stage fits the native limit (1024) only for small cities; otherwise only
        # the stage frames are kept and the per-building counts are unknown (-1).
        per_building = 5 * n_buildings + 32 <= 1024
        native = model._runner._solve_trace(condition, options, control=control, cells=unique.tolist(),
                                            maximum_frames=1024, building_frames=per_building)
    finally:
        model.close()
    frames = native["trace"]["frames"]
    stages = [(f["stage"], f["building"]) for f in frames]
    before = max(n for n, (s, b) in enumerate(stages) if s == STAGE_BEFORE and b < 0)
    after = max(n for n, (s, b) in enumerate(stages) if s == STAGE_AFTER and b < 0)
    wake = [n for n in range(before + 1, after) if stages[n][0] == STAGE_AFTER and stages[n][1] >= 0]
    horizontal = lambda faces: np.asarray(faces, dtype=np.float64)[back.ravel(), :4]
    speed = lambda faces: np.hypot(.5 * (faces[:, 0] + faces[:, 1]), .5 * (faces[:, 2] + faces[:, 3]))
    previous = horizontal(frames[before]["faces"])
    n_far = np.zeros(len(use), int) if wake or per_building else np.full(len(use), -1)
    n_cav = np.zeros(len(use), int) if wake or per_building else np.full(len(use), -1)
    b_far = np.full(len(use), -1)  # the first building whose far wake (or cavity) wrote the probe
    b_cav = np.full(len(use), -1)
    for n in wake:
        current = horizontal(frames[n]["faces"])
        changed = current != previous
        touched = changed.any(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(changed, current / previous, 1.0)
        multiplicative = np.where(changed, (previous != 0) & (ratio >= 0) & (ratio < 1), True).all(axis=1)
        building = frames[n]["building"]
        b_far = np.where((b_far < 0) & touched & multiplicative, building, b_far)
        b_cav = np.where((b_cav < 0) & touched & ~multiplicative, building, b_cav)
        n_far += touched & multiplicative
        n_cav += touched & ~multiplicative
        previous = current
    s0, s1 = speed(horizontal(frames[before]["faces"])), speed(horizontal(frames[after]["faces"]))
    with np.errstate(divide="ignore", invalid="ignore"):
        factor = np.where(s0 > 0, s1 / s0, np.nan)
    flags = np.asarray(frames[after]["flags"])[back.ravel()]
    full_n = lambda values, fill: np.concatenate([values, np.full(len(cells) - len(use), fill)])[np.argsort(np.concatenate([use, np.nonzero(~inside)[0]]))]
    # Position of each probe relative to the building that wrote its wake: distance behind the building's
    # downwind extreme along the wind (m), lateral offset over the half cross-wind extent, that extent (m),
    # the building height and its code-2 cavity length L_r (Fackrell 1984 with QES's effective dimensions).
    table = np.asarray(native["trace"]["buildings"])  # native_index, id, cx, cy, ci, cj, xmin, ymin, xmax, ymax, height
    flow = np.radians(270.0 - spec.direction)
    e, q = np.array([np.cos(flow), np.sin(flow)]), np.array([-np.sin(flow), np.cos(flow)])
    polygons = {i: poly for i, poly in enumerate(_polygons(args["city"]))}
    def where(b, xy):
        out = np.full(5, np.nan)
        if b < 0:
            return out
        row = table[table[:, 0] == b]
        if not len(row):
            return out
        centre = np.array([row[0, 2], row[0, 3]]) + np.asarray(origin[:2])
        poly = min(polygons.values(), key=lambda p: np.hypot(*(np.array(p.centroid.coords[0]) - centre)))
        corners = np.asarray(poly.exterior.coords)[:-1] - centre
        along, across = corners @ e, corners @ q
        rel = np.asarray(xy) - centre
        width_eff = poly.area / (along.max() - along.min())
        length_eff = poly.area / (across.max() - across.min())
        height = float(row[0, 10])
        w, l = min(width_eff / height, 10.0), min(max(length_eff / height, 0.3), 3.0)
        lr = 1.8 * height * w / (l ** 0.3 * (1 + 0.24 * w))
        return np.array([rel @ e - along.max(), abs(rel @ q) / (0.5 * (across.max() - across.min())),
                         across.max() - across.min(), height, lr])
    xy_all = np.asarray(args["probes"].xyz, dtype=np.float64)[use, :2]
    pos_far = np.array([where(b, xy) for b, xy in zip(b_far, xy_all)])
    pos_cav = np.array([where(b, xy) for b, xy in zip(b_cav, xy_all)])
    return dict(ids=np.asarray(args["probes"].ids), n_far=full_n(n_far, -1), n_cav=full_n(n_cav, -1),
                factor=full_n(factor, np.nan), flag=full_n(flags, -1), buildings=n_buildings,
                b_far=full_n(b_far, -1), b_cav=full_n(b_cav, -1),
                pos_far=np.vstack([pos_far, np.full((len(cells) - len(use), 5), np.nan)])[order(use, inside)],
                pos_cav=np.vstack([pos_cav, np.full((len(cells) - len(use), 5), np.nan)])[order(use, inside)])


def order(use, inside):
    return np.argsort(np.concatenate([use, np.nonzero(~inside)[0]]))


def _polygons(city):
    from aij import cityutil
    return [p for _, p, _ in cityutil.footprints(city)]


def errors(records, case):
    """{(state, label, probe id): (simulated K, measured K)} of the thermistor K comparisons."""
    comps = compare.case_d(records) if case == "D" else compare.case_e_comparisons(records)
    out = {}
    for c in comps:
        if c.instrument != "thermistor" or c.quantity != "K":
            continue
        mirrored = np.asarray(c.strata.get("mirror", np.full(c.measured.shape, "measured"))) == "mirrored copy"
        for p, pid in enumerate(c.ids):
            for d, label in enumerate(c.labels):
                if not mirrored[p, d] and np.isfinite(c.measured[p, d]) and np.isfinite(c.simulated[p, d]):
                    out[c.state, label, int(pid)] = (float(c.simulated[p, d]), float(c.measured[p, d]))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cases", nargs="+", default=["D", "E"], choices=("D", "E"))
    parser.add_argument("--errors", type=Path, required=True, help="runs directory of the control arm (2 m)")
    parser.add_argument("--output", type=Path, default=full.VALIDATION / "output" / "case-d" / "wake_overlap.npz")
    args = parser.parse_args()
    rows = []
    for case in args.cases:
        specs = [s for s in full.specs(2., False) if s.case == case]
        records = {(s.case, s.state, s.label): runner.load(args.errors / s.case, s.key) for s in specs}
        err = errors(records, case)
        for spec in specs:
            t = trace(spec)
            for p, pid in enumerate(t["ids"]):
                key = (spec.state, spec.label, int(pid))
                if key in err:
                    rows.append((case, spec.state, spec.label, int(pid), t["n_far"][p], t["n_cav"][p], t["factor"][p],
                                 t["flag"][p], *err[key], *t["pos_far"][p], *t["pos_cav"][p]))
            print(f"{spec.name}: {t['buildings']} buildings, {len(t['ids'])} probes", flush=True)
    names = ("case", "state", "label", "probe", "n_far", "n_cav", "factor", "flag", "simulated", "measured",
             "far_behind", "far_lateral", "far_span", "far_height", "far_lr",
             "cav_behind", "cav_lateral", "cav_span", "cav_height", "cav_lr")
    columns = {n: np.array([r[i] for r in rows]) for i, n in enumerate(names)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **columns)
    print(f"{len(rows)} probe-direction pairs written to {args.output}")


if __name__ == "__main__":
    main()
