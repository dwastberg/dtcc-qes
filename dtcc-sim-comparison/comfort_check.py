"""Demo comfort map: legacy street canyon against the canyon package (phase 1 open item).

Runs the demo comfort screen (``demo/wind_comfort_dataset.py`` constants) once per arm,
with the weather window pinned, and keeps every directional speed and gust (GEM) field
together with the pedestrian-layer cell flags. ``analyse`` compares the arms.

    .venv/bin/python dtcc-sim-comparison/comfort_check.py run legacy
    .venv/bin/python dtcc-sim-comparison/comfort_check.py run package
    .venv/bin/python dtcc-sim-comparison/comfort_check.py analyse

Definitions (fields at the 5 m/s comfort reference speed, 1.5 m, 1 m grid):
- step: a 4-neighbour pair of valid cells whose values differ by more than 1 m/s;
  speed steps use |U|, gust steps use GEM.
- wall distance of a pair: the smaller of the two cells' distances to the nearest solid
  cell of the full simulation plane; "open ground" means more than 5 m.
- canyon edge: a pair with exactly one canyon cell (flag 6) in that direction; this is
  where a canyon zone ends against the field it did not write (street ends, roof edges).
- walking+: Lawson class walking or uncomfortable; class-boundary pairs: share of valid
  4-neighbour pairs whose comfort classes differ.
"""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import threading
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "output" / "comfort-check"
START, END = "2025-11-01", "2026-11-01"  # The default window on 2026-12-18, pinned.
ARMS = {
    "legacy": {},
    "package": dict(canyon_vortex="closed_loop_v1", along_street_projection="signed"),
}
CANYON, SOLID = 6, (0, 2)
STEP = 1.0
WALL_BINS = (1.5, 3., 5., 10.)
LABELS = ("frequent sitting", "occasional sitting", "standing", "walking", "uncomfortable")


def demo_settings():
    spec = importlib.util.spec_from_file_location("demo_comfort", ROOT / "demo" / "wind_comfort_dataset.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return {name: getattr(module, name) for name in
            ("BOUNDS", "RESOLUTION", "MAX_CELLS", "CRITERION", "SOURCE", "GUST_GRADIENT", "WEATHER_SOURCE")}


def run(arm, tag=None):
    from dtcc_core import datasets
    import dtcc_qes  # noqa: F401  Registers qes_wind_comfort.
    from dtcc_qes import comfort, comfort_dataset, wind
    from dtcc_qes.parameterizations import Parameterizations

    settings = demo_settings()
    chosen = Parameterizations(**ARMS[arm])
    plan = comfort_dataset.plan_footprint_domain

    def planned(*args, **kwargs):
        geometry, domain = plan(*args, **kwargs)
        chosen._apply(domain.model)
        return geometry, domain

    comfort_dataset.plan_footprint_domain = planned

    assess = comfort.assess
    calls = []

    def captured_assess(speeds, directions, fields, field_directions, *args, **kwargs):
        calls.append(dict(speeds=np.asarray(speeds), directions=np.asarray(directions),
                          fields=np.asarray(fields), field_directions=np.asarray(field_directions),
                          gem=None if kwargs.get("gem_fields") is None else np.asarray(kwargs["gem_fields"]),
                          gem_metadata=kwargs.get("gem_metadata")))
        return assess(speeds, directions, fields, field_directions, *args, **kwargs)

    comfort.assess = captured_assess

    worker_plan = comfort_dataset._comfort_worker_plan
    plans = []

    def captured_worker_plan(*args, **kwargs):
        plans.append(worker_plan(*args, **kwargs))
        return plans[-1]

    comfort_dataset._comfort_worker_plan = captured_worker_plan

    original = wind.PreparedWindModel._run_plane_on_runner
    planes, lock = {}, threading.Lock()

    def captured_plane(self, runner, profile, **kwargs):
        result, local, warnings = original(self, runner, profile, **kwargs)
        record = dict(flags=np.asarray(result.cell_flags[0]).copy(), x=np.asarray(result.x, float),
                      y=np.asarray(result.y, float), origin=tuple(float(v) for v in self._prepared.origin),
                      circulation=result.metadata.get("canyon_circulation"),
                      model=result.metadata.get("model"))
        with lock:
            planes[float(profile.direction)] = record
        return result, local, warnings

    wind.PreparedWindModel._run_plane_on_runner = captured_plane

    started = time.perf_counter()
    result = datasets.qes_wind_comfort(
        bounds=settings["BOUNDS"], resolution=settings["RESOLUTION"], max_cells=settings["MAX_CELLS"],
        source=settings["SOURCE"], criterion=settings["CRITERION"], weather_source=settings["WEATHER_SOURCE"],
        start=START, end=END, strict_live=True, gust_gradient=settings["GUST_GRADIENT"])
    seconds = time.perf_counter() - started

    fixed = [c for c in calls if c["gem"] is not None and "fixed_8m" in json.dumps(c["gem_metadata"], default=str)]
    if len(fixed) != 1:
        raise RuntimeError(f"expected one fixed_8m assessment, got {len(fixed)} of {len(calls)}")
    fixed = fixed[0]
    directions = [float(d) for d in fixed["field_directions"]]
    if sorted(planes) != sorted(directions):
        raise RuntimeError("captured planes do not match the assessed directions")
    first = planes[directions[0]]
    for record in planes.values():
        if record["origin"] != first["origin"] or not np.array_equal(record["x"], first["x"]):
            raise RuntimeError("plane geometry differs between directions")
    # Circulation statistics exist exactly when the closed loop ran.
    if any((planes[d]["circulation"] is None) != (arm == "legacy") for d in directions):
        raise RuntimeError(f"{arm} arm ran with the wrong canyon_vortex setting")

    OUT.mkdir(parents=True, exist_ok=True)
    stem = arm if tag is None else f"{arm}-{tag}"
    points = np.asarray(result.points)
    fields = {name: np.asarray(result.field(name).values) for name in result.field_names}
    np.savez_compressed(OUT / f"{stem}.npz", points=points, directions=np.asarray(directions),
                        speed=fixed["fields"], gem=fixed["gem"],
                        flags=np.stack([planes[d]["flags"] for d in directions]),
                        x=first["x"], y=first["y"], origin=np.asarray(first["origin"]),
                        climate_speeds=fixed["speeds"], climate_directions=fixed["directions"],
                        **{f"field_{k}": v for k, v in fields.items()})
    weather = result.metadata_payload["weather"]
    meta = dict(arm=arm, parameterizations=ARMS[arm], settings={k: list(v) if isinstance(v, tuple) else v
                                                                for k, v in settings.items()},
                start=START, end=END, weather=dict(start=weather["start"], end=weather["end_exclusive"],
                                                    coverage=weather["coverage"]),
                seconds=seconds, worker_plan=plans, field_names=list(result.field_names),
                climate_sha256=hashlib.sha256(fixed["speeds"].tobytes() + fixed["directions"].tobytes()).hexdigest(),
                directions={f"{d:g}": dict(circulation=planes[d]["circulation"], model=planes[d]["model"])
                            for d in directions},
                converged=result.dataset_context.health["solver_converged"])
    (OUT / f"{stem}.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    print(f"{stem}: {seconds:.1f} s, workers x threads {plans}, converged={meta['converged']}, {OUT / f'{stem}.npz'}")


# ---------------------------------------------------------------------------- analysis

def load(arm):
    data = dict(np.load(OUT / f"{arm}.npz"))
    meta = json.loads((OUT / f"{arm}.json").read_text())
    x = data["x"] + data["origin"][0]
    y = data["y"] + data["origin"][1]
    ix = np.rint((data["points"][:, 0] - x[0]) / (x[1] - x[0])).astype(int)
    iy = np.rint((data["points"][:, 1] - y[0]) / (y[1] - y[0])).astype(int)
    if not (np.allclose(x[ix], data["points"][:, 0]) and np.allclose(y[iy], data["points"][:, 1])):
        raise ValueError("points are not solver cell centres")
    cols, rows = np.unique(ix), np.unique(iy)
    shape = (rows.size, cols.size)
    if rows.size * cols.size != ix.size:
        raise ValueError("assessment points do not form a full rectangle")
    order = np.lexsort((ix, iy))
    if not np.array_equal(order, np.arange(ix.size)):
        raise ValueError("assessment points are not row-major")
    from scipy.ndimage import distance_transform_edt
    solid = np.isin(data["flags"], SOLID).all(axis=0)
    if not np.array_equal(solid, np.isin(data["flags"], SOLID).any(axis=0)):
        raise ValueError("solid cells change with direction")
    spacing = float(x[1] - x[0])
    wall = distance_transform_edt(~solid) * spacing
    window = (slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1))
    grid = lambda values: values.reshape(values.shape[:-1] + shape)
    return dict(meta=meta, shape=shape, directions=data["directions"],
                speed=grid(data["speed"]), gem=grid(data["gem"]),
                canyon=data["flags"][(slice(None),) + window] == CANYON,
                wall=wall[window], extent=(x[cols[0]] - spacing / 2, x[cols[-1]] + spacing / 2,
                                           y[rows[0]] - spacing / 2, y[rows[-1]] + spacing / 2),
                comfort=grid(data["field_comfort"]), safety=grid(data["field_safety"]),
                climate=meta["climate_sha256"], raw=data)


def pairs(a):
    """Horizontal and vertical neighbour pairs of a (..., ny, nx) array."""
    return ((a[..., :, :-1], a[..., :, 1:]), (a[..., :-1, :], a[..., 1:, :]))


def steps(values, wall, canyon=None):
    """Steps > STEP between valid neighbours, by wall-distance bin and canyon-edge flag."""
    bins = np.zeros(len(WALL_BINS) + 1, int)
    edge = 0
    for (a, b), (wa, wb), (ca, cb) in zip(pairs(values), pairs(wall),
                                          pairs(np.zeros(values.shape, bool) if canyon is None else canyon)):
        jump = np.isfinite(a) & np.isfinite(b) & (np.abs(a - b) > STEP)
        distance = np.minimum(wa, wb)[jump]
        bins += np.bincount(np.searchsorted(WALL_BINS, distance, side="right"), minlength=bins.size)
        edge += int(np.count_nonzero(jump & (ca != cb)))
    return bins, edge


def boundary_share(classes):
    total = changed = 0
    for a, b in pairs(classes):
        ok = (a >= 0) & (b >= 0)
        total += int(ok.sum())
        changed += int((ok & (a != b)).sum())
    return changed / total


def analyse():
    legacy, package = load("legacy"), load("package")
    checks = []
    checks.append(("climate identical", legacy["climate"] == package["climate"]))
    checks.append(("points identical", np.array_equal(legacy["raw"]["points"], package["raw"]["points"])))
    checks.append(("flags identical", np.array_equal(legacy["raw"]["flags"], package["raw"]["flags"])))
    checks.append(("both converged", legacy["meta"]["converged"] and package["meta"]["converged"]))
    assessed = legacy["comfort"] >= 0
    checks.append(("assessed cells identical", np.array_equal(assessed, package["comfort"] >= 0)))
    directions = legacy["directions"]
    near_canyon_any = np.zeros(legacy["shape"], bool)
    rows = []
    for i, direction in enumerate(directions):
        key = f"{direction:g}"
        stats = package["meta"]["directions"][key]["circulation"] or {}
        canyon = legacy["canyon"][i]
        from scipy.ndimage import binary_dilation
        near = binary_dilation(canyon, iterations=3)
        near_canyon_any |= canyon
        du = package["speed"][i] - legacy["speed"][i]
        dg = package["gem"][i] - legacy["gem"][i]
        finite = np.isfinite(du) & np.isfinite(dg)
        big = finite & (np.abs(du) > .5)
        su_l, se_l = steps(legacy["speed"][i], legacy["wall"], canyon)
        su_p, se_p = steps(package["speed"][i], legacy["wall"], canyon)
        sg_l, ge_l = steps(legacy["gem"][i], legacy["wall"], canyon)
        sg_p, ge_p = steps(package["gem"][i], legacy["wall"], canyon)
        rows.append(dict(
            direction=float(direction), loops=int(stats.get("loops", 0)),
            canyon_cells=int(canyon.sum()),
            identical=bool(np.array_equal(legacy["speed"][i], package["speed"][i], equal_nan=True)
                           and np.array_equal(legacy["gem"][i], package["gem"][i], equal_nan=True)),
            du_max=float(np.abs(du[finite]).max()), du_p99=float(np.percentile(np.abs(du[finite]), 99)),
            du_mean_canyon=float(du[finite & canyon].mean()) if (finite & canyon).any() else float("nan"),
            dg_max=float(np.abs(dg[finite]).max()), dg_p99=float(np.percentile(np.abs(dg[finite]), 99)),
            du_big=int(big.sum()), du_big_near_canyon=int((big & near).sum()),
            speed_steps=[su_l.tolist(), su_p.tolist()], speed_edge=[se_l, se_p],
            gem_steps=[sg_l.tolist(), sg_p.tolist()], gem_edge=[ge_l, ge_p]))
    classes = {}
    for name, arm in (("legacy", legacy), ("package", package)):
        c, s = arm["comfort"], arm["safety"]
        n = int((c >= 0).sum())
        classes[name] = dict(shares=[float((c == k).sum() / n) for k in range(len(LABELS))],
                             walking_plus=float((c >= 3).sum() / n), unsafe=float((s == 1).sum() / n),
                             boundary_pairs=boundary_share(c))
    both = assessed & (package["comfort"] >= 0)
    changed = both & (legacy["comfort"] != package["comfort"])
    transitions = {}
    for a, b in zip(legacy["comfort"][changed], package["comfort"][changed]):
        transitions[f"{LABELS[a]} -> {LABELS[b]}"] = transitions.get(f"{LABELS[a]} -> {LABELS[b]}", 0) + 1
    from scipy.ndimage import binary_dilation
    near_any = binary_dilation(near_canyon_any, iterations=3)
    summary = dict(
        checks={name: bool(ok) for name, ok in checks}, directions=rows, classes=classes,
        class_changed=int(changed.sum()), class_changed_share=float(changed.sum() / both.sum()),
        class_changed_near_canyon=int((changed & near_any).sum()),
        safety_changed=int((both & (legacy["safety"] != package["safety"])).sum()),
        transitions=dict(sorted(transitions.items(), key=lambda kv: -kv[1])),
        seconds=dict(legacy=legacy["meta"]["seconds"], package=package["meta"]["seconds"]))
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    report(summary)
    figures(legacy, package, rows)


def report(summary):
    print("checks:", summary["checks"])
    head = ("dir", "loops", "canyon", "same", "|dU|max", "p99", "|dGEM|max", "p99", ">0.5",
            "near", "U open L/P", "U edge L/P", "G open L/P", "G edge L/P", "G wall L/P")
    print(" ".join(f"{h:>10}" for h in head))
    for r in summary["directions"]:
        open_u = [sum(s[3:]) for s in r["speed_steps"]]
        open_g = [sum(s[3:]) for s in r["gem_steps"]]
        wall_g = [s[0] for s in r["gem_steps"]]
        cells = (f"{r['direction']:g}", r["loops"], r["canyon_cells"], "yes" if r["identical"] else "no",
                 f"{r['du_max']:.2f}", f"{r['du_p99']:.3f}", f"{r['dg_max']:.2f}", f"{r['dg_p99']:.3f}",
                 r["du_big"], r["du_big_near_canyon"], "/".join(map(str, open_u)),
                 "/".join(map(str, r["speed_edge"])), "/".join(map(str, open_g)),
                 "/".join(map(str, r["gem_edge"])), "/".join(map(str, wall_g)))
        print(" ".join(f"{str(c):>10}" for c in cells))
    for name, c in summary["classes"].items():
        print(name, {k: round(v, 4) for k, v in c.items() if k != "shares"}, [round(v, 4) for v in c["shares"]])
    print("class changed", summary["class_changed"], f"{summary['class_changed_share']:.4%}",
          "near canyon", summary["class_changed_near_canyon"], "safety changed", summary["safety_changed"])
    print("transitions", summary["transitions"])


def figures(legacy, package, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"])
    cmap.set_under("#bdbdbd")
    extent = legacy["extent"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.4), constrained_layout=True)
    for ax, (name, arm) in zip(axes, (("legacy", legacy), ("package", package))):
        ax.imshow(np.ma.masked_less(arm["comfort"], 0), origin="lower", extent=extent, cmap=cmap,
                  vmin=-.5, vmax=4.5, interpolation="nearest")
        ax.set_title(f"Lawson comfort, {name}")
    diff = (package["comfort"] - legacy["comfort"]).astype(float)
    diff[(legacy["comfort"] < 0)] = np.nan
    im = axes[2].imshow(diff, origin="lower", extent=extent, cmap="RdBu_r", vmin=-2, vmax=2, interpolation="nearest")
    axes[2].set_title("class change (package − legacy)")
    fig.colorbar(im, ax=axes[2], shrink=.8)
    fig.savefig(OUT / "comfort_maps.png", dpi=130)
    plt.close(fig)

    active = sorted(rows, key=lambda r: -r["du_big"])[:4]
    fig, axes = plt.subplots(len(active), 4, figsize=(18, 4.4 * len(active)), constrained_layout=True)
    for row_axes, r in zip(np.atleast_2d(axes), active):
        i = int(np.flatnonzero(legacy["directions"] == r["direction"])[0])
        canyon = legacy["canyon"][i]
        for ax, field, title, kw in (
                (row_axes[0], package["speed"][i] - legacy["speed"][i], "ΔU", dict(cmap="RdBu_r", vmin=-1.5, vmax=1.5)),
                (row_axes[1], package["gem"][i] - legacy["gem"][i], "ΔGEM", dict(cmap="RdBu_r", vmin=-1.5, vmax=1.5)),
                (row_axes[2], legacy["gem"][i], "GEM legacy", dict(cmap="viridis", vmin=0, vmax=8)),
                (row_axes[3], package["gem"][i], "GEM package", dict(cmap="viridis", vmin=0, vmax=8))):
            im = ax.imshow(field, origin="lower", extent=extent, interpolation="nearest", **kw)
            ax.contour(canyon.astype(float), levels=[.5], colors="k", linewidths=.6, origin="lower", extent=extent)
            ax.set_title(f"{r['direction']:g}°: {title} (m/s)")
            fig.colorbar(im, ax=ax, shrink=.8)
    fig.savefig(OUT / "direction_fields.png", dpi=110)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="task", required=True)
    runner = sub.add_parser("run")
    runner.add_argument("arm", choices=sorted(ARMS))
    runner.add_argument("--tag", help="suffix for the output files")
    sub.add_parser("analyse")
    args = parser.parse_args()
    if args.task == "run":
        run(args.arm, args.tag)
    else:
        analyse()


if __name__ == "__main__":
    main()
