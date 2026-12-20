"""Phase 2: explain the Case D 45° thermistor loss of the signed tangent.

    .venv/bin/python dtcc-sim-comparison/case_d45.py runs      # D, 3 angles x 2 grids x 4 arms
    .venv/bin/python dtcc-sim-comparison/case_d45.py canyons   # per-probe canyon map at 45°
    .venv/bin/python dtcc-sim-comparison/case_d45.py analyse   # per-probe table and classification

Runs the installed (integrated) build, which reproduces the prototype's AIJ records bit for bit
(phase 1). The campaign settings are those of ``sign_check.plans("velocity-d")``.

Arms: production (legacy tangent, legacy circulation), signed (signed, legacy), closed
(legacy tangent, closed_loop_v1) and package (signed, closed_loop_v1). The tangent effect is
read twice: signed − production and package − closed.

Scoring follows the sign check: thermistor rows through the instrument operator
√(|U|² + floor) (``gates.instrument_view``); a hit is within 25 % of the measurement or 0.05.
At 45° the thermistors measure speed only, so no measured direction exists for these probes.

Per probe (``canyons``): whether the probe cell carries the canyon flag (6), whether a canyon
cell lies within 2 m at the probe level, and the distance to the nearest one. For a covering
canyon, from the canyon decision trace: the building, the wake length Lr, the along-wind
distance to the facing wall on that ray (0.5 · x_id · dxy), its ratio to Lr (near 1 = on the
detection limit), and whether the signed tangent reverses the legacy along-street direction
there (cos(canyon_dir − along_dir) < 0).
"""

import argparse
import csv
from dataclasses import replace
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VALIDATION = ROOT / ".worktrees" / "openfoam-slope" / "validation"
OUT = HERE / "output" / "case-d45"
CANYON = 6
ARMS = {
    "production": (),
    "signed": (("along_street_projection", "signed"),),
    "closed": (("canyon_vortex", "closed_loop_v1"),),
    "package": (("along_street_projection", "signed"), ("canyon_vortex", "closed_loop_v1")),
}
PAIRS = (("production", "signed"), ("closed", "package"))  # tangent effect, per circulation
NEAR = 2.0  # m


def setup():
    sys.path.insert(0, str(VALIDATION))
    sys.path.insert(0, str(HERE))


def specs():
    import sign_check as sign
    for dx, group in sign.plans("velocity-d"):
        for spec in group:
            yield dx, spec


def arm_inputs(runner, arm):
    """Apply the arm to the run inputs; the spec (and its key) stays the campaign's own."""
    original = runner.inputs

    def inputs(spec):
        out = original(spec)
        run = dict(out["run"])
        run["parameterizations"] = replace(run["parameterizations"], **dict(ARMS[arm]))
        return dict(out, run=run)
    return original, inputs


def runs(_args):
    setup()
    from aij import runner
    for arm in ARMS:
        original, patched = arm_inputs(runner, arm)
        runner.inputs = patched
        try:
            for dx, spec in specs():
                directory = OUT / "runs" / arm
                if runner.load(directory, spec.key) is not None:
                    continue
                record, arrays = runner.run(spec)
                record["arm"] = arm
                runner.write(record, arrays, directory)
                print(arm, dx, spec.label, record["diagnostics"]["converged"], round(record["wall_seconds"], 1), flush=True)
        finally:
            runner.inputs = original


def canyons(_args):
    setup()
    from aij import runner
    from dtcc_qes import wind

    rows = []
    for dx, spec in specs():
        if spec.label != "45 deg.":
            continue
        inputs = runner.inputs(spec)
        model = wind.prepare(inputs["city"], inputs["profile"], **inputs["run"])
        try:
            result = model.run(inputs["profile"])
            flags = np.asarray(result.cell_flags)
            origin = np.asarray(result.origin, float)
            axes = (result.x + origin[0], result.y + origin[1], result.z + origin[2])
            xyz = np.asarray(inputs["probes"].xyz, float)
            ii, jj, kk = (np.abs(axis[None, :] - xyz[:, [d]]).argmin(1) for d, axis in enumerate(axes))
            canyon = flags == CANYON
            buildings = len(result.metadata["buildings"])
            # Observe each probe cell, and the nearest canyon cell of probes within 2 m,
            # so the trace records which ray wrote them. Native k counts the ground ghost layer.
            reach0 = max(1, math.ceil(NEAR / dx))
            observed = set()
            for i, j, k in zip(ii, jj, kk):
                observed.add((int(i), int(j), int(k) + 1))
                level = canyon[k]
                box = [(jy, ix) for jy in range(max(j - reach0, 0), min(j + reach0 + 1, level.shape[0]))
                       for ix in range(max(i - reach0, 0), min(i + reach0 + 1, level.shape[1])) if level[jy, ix]]
                if box and not level[j, i]:
                    jy, ix = min(box, key=lambda c: (c[0] - j) ** 2 + (c[1] - i) ** 2)
                    observed.add((int(ix), int(jy), int(k) + 1))
            trace = full_trace(model, buildings, sorted(observed))
            owner = cell_owners(trace, canyon, sorted(observed))
        finally:
            model.close()
        reach = max(1, math.ceil(NEAR / dx))
        for probe, i, j, k in zip(inputs["probes"].ids, ii, jj, kk):
            level = canyon[k]
            cells = np.argwhere(level)
            distance = float(np.min(np.hypot(cells[:, 0] - j, cells[:, 1] - i)) * dx) if cells.size else float("inf")
            window = level[max(j - reach, 0):j + reach + 1, max(i - reach, 0):i + reach + 1]
            near_cells = [(k, jy, ix) for jy in range(max(j - reach, 0), j + reach + 1)
                          for ix in range(max(i - reach, 0), i + reach + 1)
                          if 0 <= jy < level.shape[0] and 0 <= ix < level.shape[1] and level[jy, ix]]
            ray = owner.get((k, j, i)) if level[j, i] else None
            if ray is None and near_cells:
                nearest = min(near_cells, key=lambda c: (c[1] - j) ** 2 + (c[2] - i) ** 2)
                ray = owner.get(nearest)
            row = dict(dx=dx, probe=int(probe), i=int(i), j=int(j), k=int(k), height=float(axes[2][k] - origin[2]),
                       in_canyon=bool(level[j, i]), within_2m=bool(window.any()), canyon_distance=distance)
            row.update(ray or dict(building="", lr="", reach="", wall_distance="", ratio="", reversed=""))
            rows.append(row)
        print(dx, "probes in canyon", sum(r["in_canyon"] for r in rows if r["dx"] == dx),
              "within 2 m", sum(r["within_2m"] for r in rows if r["dx"] == dx),
              "owned", sum(r["building"] != "" for r in rows if r["dx"] == dx), flush=True)
    write(OUT / "canyons.csv", rows)


def full_trace(model, buildings, cells):
    from dtcc_qes import wind
    nz, ny, nx = model._prepared.domain["shape"]
    spacing = model._prepared.resolution
    box = (nx * spacing * .4, nx * spacing * .6, ny * spacing * .4, ny * spacing * .6)
    solver = wind.Solver(max_solve_seconds=600, checkpoint_interval=50, monitor=wind.MonitorSpec(box, heights=(2.0,)))
    condition = wind._native_condition(model._prepared.domain["profile"])
    merged = dict(canyon_events=[], canyon_actors=[], canyon_values=[])
    pending = [list(range(buildings))]
    while pending:
        batch = pending.pop()
        try:
            raw = model._runner._solve_trace(condition, wind._native_solver(solver), cells=cells,
                                             control=solver._native((0, 0, 0), ""), building_frames=False,
                                             canyon_buildings=batch, maximum_decisions=100_000)
        except ValueError as error:
            if "limit reached" not in str(error) or len(batch) == 1:
                raise
            pending += [batch[:len(batch) // 2], batch[len(batch) // 2:]]
            continue
        trace = raw["trace"]
        values = np.asarray(trace["canyon_values"]).reshape(-1, 16)
        merged["canyon_events"] += list(trace["canyon_events"])
        merged["canyon_actors"] += list(trace["canyon_actors"])
        merged["canyon_values"] += list(values)
        print("traced", len(batch), "buildings,", len(trace["canyon_events"]), "events", flush=True)
    return merged


def cell_owners(trace, canyon, cells):
    """(k, j, i) of a canyon cell -> the qualified ray that wrote it, with its detection margin."""
    incident, downstream, qualified, writes = {}, {}, {}, []
    for event, actor, values in zip(trace["canyon_events"], trace["canyon_actors"], trace["canyon_values"]):
        actor = int(actor)
        if event == "incident":
            incident[actor] = dict(lr=float(values[6]), dxy=float(values[9]))
        elif event == "downstream":
            downstream[actor, int(values[0]), int(values[1]), int(values[2])] = int(values[3])
        elif event == "qualified":
            qualified[actor, int(values[0]), int(values[1]), int(values[2])] = (float(values[9]), float(values[11]))
        elif event in ("write_u", "write_v"):
            ray = (actor, int(values[0]), int(values[1]), int(values[2]))
            writes.append((ray, int(values[2]), int(values[4]), int(values[3]), event))
    if not writes:
        return {}
    # Only faces of observed cells are recorded. A u face i_u bounds cells i_u - 1 and i_u, a
    # v face j_v bounds j_v - 1 and j_v; native k counts the ground ghost layer.
    # The canyon loop's k sits one layer above the observed cell's native k, and every
    # observed cell has its own (i, j), so writes are matched in plan and take the cell's layer.
    observed = {(j, i): (k - 1, j, i) for i, j, k in cells}
    owners = {}
    for ray, _, j, i, event in writes:
        if event == "write_w":
            continue
        candidates = [(j, i), (j, i - 1)] if event == "write_u" else [(j, i), (j - 1, i)]
        cell = next((observed[c] for c in candidates if c in observed and canyon[observed[c]]), None)
        if cell is None:
            continue
        actor = ray[0]
        if ray not in qualified or actor not in incident:
            continue
        canyon_dir, along_dir = qualified[ray]
        lr, dxy = incident[actor]["lr"], incident[actor]["dxy"]
        x_id = downstream.get(ray)
        # The search steps half a cell: xc = 0.5 * x_id * dxy, up to ceil(Lr / dxy) * dxy.
        distance = None if x_id is None else 0.5 * x_id * dxy
        reach = math.ceil(lr / dxy) * dxy
        owners[cell] = dict(
            building=actor, lr=lr, reach=reach, wall_distance=distance,
            ratio=None if distance is None or lr <= 0 else distance / lr,
            reversed=bool(math.cos(canyon_dir - along_dir) < 0))
    print("writes", len(writes), "owned cells", len(owners), flush=True)
    return owners


def comparisons(arm, dx):
    from aij import compare, gates, runner
    records = {}
    for d, spec in specs():
        if d != dx:
            continue
        record = runner.load(OUT / "runs" / arm, spec.key)
        if record is None or record.get("arm") != arm:
            raise FileNotFoundError(f"run {arm} {dx} {spec.label} first")
        records[spec.case, spec.state, spec.label] = record
    found = {c.name: c for c in compare.case_d(records) if c.quantity == "K" and c.instrument == "thermistor"}
    return gates.instrument_view(found["D-thermistor-K"])


def hit(s, m):
    e = np.abs(s - m)
    return (e <= .25 * np.abs(m)) | (e <= .05)


def analyse(_args):
    setup()
    from aij import gates
    canyon_rows = list(csv.DictReader((OUT / "canyons.csv").open()))
    summary, table = {}, []
    for dx in (2.0, 1.0):
        view = {arm: comparisons(arm, dx) for arm in ARMS}
        base = view["production"]
        column = list(base.labels).index("45 deg.")
        measured = base.measured[:, column]
        sims = {arm: v.simulated[:, column] for arm, v in view.items()}
        for v in view.values():
            assert np.array_equal(v.measured, base.measured, equal_nan=True)
        valid = np.isfinite(measured) & np.all([np.isfinite(s) for s in sims.values()], axis=0)
        info = {int(r["probe"]): r for r in canyon_rows if float(r["dx"]) == dx}
        ids = [int(p) for p in base.ids]
        near = np.array([info[p]["within_2m"] == "True" for p in ids])
        inside = np.array([info[p]["in_canyon"] == "True" for p in ids])

        def stats(mask):
            out = {}
            for arm, s in sims.items():
                keep = valid & mask
                out[arm] = dict(n=int(keep.sum()), hits=int(hit(s[keep], measured[keep]).sum()),
                                r=float(gates.STATISTICS["r"](s, measured, keep, base.options)),
                                pearson=float(np.corrcoef(s[keep], measured[keep])[0, 1]),
                                bias=float(np.mean(s[keep] - measured[keep])))
            return out

        summary[dx] = dict(all=stats(np.ones_like(valid)), near_canyon=stats(near), away=stats(~near))
        for index, probe in enumerate(ids):
            if not valid[index]:
                continue
            row = dict(dx=dx, probe=probe, measured=round(float(measured[index]), 4),
                       **{arm: round(float(s[index]), 4) for arm, s in sims.items()},
                       **{f"hit_{arm}": bool(hit(s[index], measured[index])) for arm, s in sims.items()})
            for a, b in PAIRS:
                row[f"d_{b}"] = round(float(sims[b][index] - sims[a][index]), 4)
                row[f"err_change_{b}"] = round(float(abs(sims[b][index] - measured[index])
                                                   - abs(sims[a][index] - measured[index])), 4)
            c = info[probe]
            row.update(in_canyon=c["in_canyon"] == "True", within_2m=c["within_2m"] == "True",
                       canyon_distance=float(c["canyon_distance"]), building=c["building"],
                       ratio=c["ratio"], reversed=c["reversed"])
            changed = [row[f"hit_{a}"] != row[f"hit_{b}"] for a, b in PAIRS]
            row["changed"] = any(changed)
            row["class"] = classify(row)
            table.append(row)
    write(OUT / "probes.csv", table)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    report(summary, table)


def classify(row):
    """Descriptive tags; the plan's (a)/(b)/(c) decision is made in the results document.

    No measured direction exists at 45°, so the tags give where the probe is, whether the
    signed tangent reverses the legacy along-street flow there, whether the covering canyon
    is within 10 % of its search reach, and which way the signed tangent moves the error.
    """
    if not row["within_2m"]:
        return "away (solve)"
    tags = ["in canyon" if row["in_canyon"] else "within 2 m"]
    if row["ratio"] not in ("", "None") and float(row["ratio"]) > .9:
        tags.append("near detection limit")
    if row["reversed"] == "True":
        tags.append("reversed")
    tags.append("signed too fast" if row["signed"] > row["measured"] else "signed too slow")
    tags.append("error worse" if row["err_change_signed"] > 0 else "error better")
    return ", ".join(tags)


def report(summary, table):
    for dx, groups in summary.items():
        print(f"\n{dx:g} m")
        for name, arms in groups.items():
            print(f"  {name:12}", "  ".join(f"{arm} {v['hits']}/{v['n']} r={v['r']:.3f} p={v['pearson']:.3f} "
                                             f"bias={v['bias']:+.3f}" for arm, v in arms.items()))
    print()
    keys = ("dx", "probe", "measured", "production", "signed", "closed", "package", "hit_production", "hit_signed",
            "hit_closed", "hit_package", "in_canyon", "within_2m", "canyon_distance", "building", "ratio", "reversed", "class")
    print(" ".join(f"{k[:10]:>10}" for k in keys))
    for row in table:
        if row["changed"] or row["within_2m"]:
            print(" ".join(f"{str(row[k])[:10]:>10}" for k in keys))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", choices=("runs", "canyons", "analyse"))
    args = parser.parse_args()
    dict(runs=runs, canyons=canyons, analyse=analyse)[args.task](args)


if __name__ == "__main__":
    main()
