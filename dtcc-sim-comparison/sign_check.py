"""Check the signed street projection using an isolated native build and AIJ data."""

import argparse
import csv
import importlib.util
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "output" / "sign-check"
ARMS = ("original", "signed")


def load_extension(path):
    if b"GAP_SIGNED_ALONG" not in path.read_bytes():
        raise ValueError("Expected the extension built by canyon_components.build_experiment")
    from canyon_components import use_pinned_package

    use_pinned_package(path)
    spec = importlib.util.spec_from_file_location("dtcc_qes._qes", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    from dtcc_qes import wind

    if wind._qes is not module:
        raise RuntimeError("Expected the temporary native build")
    if not Path(wind.__file__).resolve().is_relative_to(path.resolve().parents[1]):
        raise RuntimeError("Expected the pinned Python package")


def select(arm):
    os.environ.pop("GAP_VORTEX_SCALE", None)
    if arm == "signed":
        os.environ["GAP_SIGNED_ALONG"] = "1"
    else:
        os.environ.pop("GAP_SIGNED_ALONG", None)


def plans(mode):
    from dataclasses import replace
    import run_full_validation as full

    for dx in [2.0, 1.0] if mode in ("full", "velocity-d") else [2.0]:
        specs = full.specs(dx, mode == "fast", full.PRODUCT, full.PRODUCT_GRADIENT)
        if mode in ("velocity-d", "velocity-2m"):
            specs = [
                replace(s, stop="velocity", relaxation="grid", max_iterations=20000)
                for s in specs
                if mode == "velocity-2m" or s.case == "D"
            ]
        yield dx, specs


def campaign(mode):
    import run_full_validation as full
    from aij import runner

    fingerprint = runner.fingerprint()
    for dx, specs in plans(mode):
        for i, spec in enumerate(specs, 1):
            for arm in ARMS:
                select(arm)
                directory = OUT / arm / spec.case
                record = runner.load(directory, spec.key)
                if record and record.get("arm") == arm and record["fingerprint"] == fingerprint:
                    full.verify_record(record, spec, fingerprint)
                    continue
                print(dx, i, len(specs), arm, spec.name, flush=True)
                record, arrays = runner.run(spec)
                record["arm"] = arm
                full.verify_record(runner._clean(record), spec, fingerprint)
                runner.write(record, arrays, directory)
                print(round(record["wall_seconds"], 2), record["diagnostics"]["converged"], flush=True)


def save(name, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def street_trace(width, angle, *, cells=None, resolution=1.0, decisions=True):
    from itertools import product

    from dtcc_qes import wind

    from case import flat_city
    from solvers import qes_profile

    # Keep both walls on cell faces when the 20 m street is coarsened.
    centre = 84 if resolution == 2 else 85
    case = dict(
        domain=[0, 0, 0, 170, 200, 60],
        crs="EPSG:3006",
        buildings=[
            dict(height=16, rings=[[[x, 40], [x + 10, 40], [x + 10, 160], [x, 160]]])
            for x in (centre - 10 - width // 2, centre + width // 2)
        ],
        wind=dict(
            speed=5.0,
            direction=270.0 - angle,
            reference_height=10.0,
            roughness_length=0.5,
            wall_function_height=2.0,
        ),
    )
    # 80 central columns, two native levels bracketing each target plane.
    if cells is None:
        cells = list(product(range(83, 87), range(90, 110), (1, 2, 4, 5, 9, 10)))
    solver = wind.Solver(
        max_solve_seconds=120,
        checkpoint_interval=50,
        monitor=wind.MonitorSpec((centre - 2, centre + 2, 90, 110), heights=(1.75, 5, 10)),
    )
    with wind.prepare(
        flat_city(case),
        qes_profile(case, resolution=resolution),
        resolution=resolution,
        bounds=tuple(case["domain"]),
        terrain=0,
        footprints=wind.Footprints(fallback="tallest"),
        height_policy="allow_estimated",
        solver=solver,
        turbulence=wind.Turbulence(),
    ) as model:
        condition = wind._native_condition(model._prepared.domain["profile"])
        raw = model._runner._solve_trace(
            condition,
            wind._native_solver(solver),
            cells=cells,
            control=solver._native((0, 0, 0), case["crs"]),
            building_frames=False,
            canyon_buildings=[0, 1] if decisions else [],
            maximum_decisions=100000,
        )
        if not raw["diagnostics"]["converged"]:
            raise RuntimeError(raw["diagnostics"])
        return raw["trace"]


def ideal():
    from itertools import product
    from dtcc_qes import wind

    z0 = wind.Parameterizations().wall_roughness
    rows = []
    for width, angle in product((20, 10), (0, 15, -15, 30, -30, 45, -45)):
        for arm in ARMS:
            select(arm)
            trace = street_trace(width, angle)
            frames = {f["stage"]: f for f in trace["frames"]}
            events = np.asarray(trace["canyon_events"])
            data = trace["canyon_values"]
            reach = data[events == "incident", 6]
            # Each 'qualified' record describes the following u/v/w writes. Use only
            # those that actually write our observed northward velocity faces.
            qualified = np.flatnonzero(events == "qualified")
            writes = np.flatnonzero(events == "write_v")
            index = np.searchsorted(qualified, writes) - 1
            assert np.all(index >= 0)
            used = data[qualified[index]]
            np.testing.assert_equal(used[:, :3], data[writes, :3])
            reference_v = used[:, 8] * np.sin(used[:, 9])
            along_v = used[:, 12] * np.sin(used[:, 11])
            # The trace uses one-based k on a uniform 1 m grid, including a ghost level.
            expected = reference_v * np.log((used[:, 2] - 0.5) / z0) / np.log((used[:, 6] - 0.5) / z0)
            np.testing.assert_allclose(along_v, expected if arm == "signed" else -expected, atol=2e-6)
            for h, z in enumerate((1.75, 5, 10)):
                flags = np.asarray(frames["canyon"]["flags"]).reshape(-1, 3, 2)[:, h]
                observed = np.isin(used[:, 2], ((2, 3), (5, 6), (10, 11))[h])
                active = width == 10 or abs(angle) < 45
                assert observed.any() == active and np.all((flags == 6) == active)
                row = dict(
                    width=width,
                    angle=angle,
                    arm=arm,
                    z=z,
                    coverage=np.mean(flags == 6),
                    search_length=reach[0],
                    writes=observed.sum(),
                    reference_v=reference_v[observed].mean() if observed.any() else None,
                    mean_write_v_along=along_v[observed].mean() if observed.any() else None,
                )
                for stage in ("inflow", "wake", "canyon", "projection"):
                    faces = frames[stage]["faces"].reshape(-1, 3, 2, 3, 2)
                    centres = faces[:, h, :, :2].mean(axis=-1, dtype=float)
                    weight = 0.25 if h == 0 else 0.5
                    values = (1 - weight) * centres[:, 0] + weight * centres[:, 1]
                    row[stage + "_u"], row[stage + "_v"] = values.mean(axis=0)
                    row[stage + "_aligned"] = (
                        np.mean(values[:, 1] * np.sign(angle) > 0) if angle else None
                    )
                if active and angle:
                    assert row["projection_aligned"] == row["canyon_aligned"] == (arm == "signed")
                if not angle:
                    assert abs(row["projection_v"]) < 1e-3
                rows.append(row)
                if z == 10:
                    print(
                        width,
                        angle,
                        arm,
                        row["coverage"],
                        row["reference_v"],
                        row["canyon_v"],
                        row["projection_v"],
                        flush=True,
                    )
    for start in range(0, len(rows), 6):
        for i in range(start, start + 3):
            base, signed = rows[i], rows[i + 3]
            for key in ("inflow_v", "wake_v", "canyon_u"):
                np.testing.assert_allclose(base[key], signed[key], atol=2e-6)
            if not base["coverage"]:
                np.testing.assert_equal(base["projection_v"], signed["projection_v"])
    save("ideal.csv", rows)


def score(mode):
    from dataclasses import asdict
    import run_full_validation as full
    from aij import compare, gates, runner

    prefix = mode
    changes, angles, directions, benefits = [], [], [], []
    fingerprint = None
    for dx, specs in plans(mode):
        comparisons = {}
        for arm in ARMS:
            records = {}
            for spec in specs:
                record = runner.load(OUT / arm / spec.case, spec.key)
                if not record or record["arm"] != arm:
                    raise ValueError(f"Missing {arm} run for {spec.name}")
                fingerprint = fingerprint or record["fingerprint"]
                full.verify_record(record, spec, fingerprint)
                records[spec.case, spec.state, spec.label] = record
            print(
                dx,
                arm,
                "converged",
                sum(r["diagnostics"]["converged"] for r in records.values()),
                "of",
                len(records),
            )
            angle = compare.split_fibre_extras(records)["angle_error"]
            n = len(angle.pop("values"))
            angles.append(dict(dx=dx, arm=arm, n=n, **angle))
            print("D split fibre", angles[-1])
            groups = (
                [compare.case_d(records)] if mode == "velocity-d" else full.comparisons(records).values()
            )
            comparisons[arm] = {c.name: c for group in groups for c in group if c.quantity == "K"}

        assert comparisons["original"].keys() == comparisons["signed"].keys()
        development = []
        for name in comparisons["original"]:
            raw = [comparisons[a][name] for a in ARMS]
            base, signed = map(gates.instrument_view, raw)
            np.testing.assert_equal(base.directions, signed.directions)
            np.testing.assert_equal(base.measured, signed.measured)
            np.testing.assert_equal(np.isfinite(base.simulated), np.isfinite(signed.simulated))
            valid = np.isfinite(base.measured) & np.isfinite(base.simulated)
            scores = ("q", "r", "abs_bias", "tail_bias", "slow_share")
            delta = gates.paired_changes(base, signed, scores)
            print(
                dx,
                name,
                valid.sum(),
                *(round(c.scores()["hit_rate"], 4) for c in (base, signed)),
                "harm",
                [k for k, v in delta.items() if v.harm],
                flush=True,
            )
            for k, v in delta.items():
                row = dict(dx=dx, name=name, n=valid.sum(), **asdict(v))
                for arm, c, r in zip(ARMS, (base, signed), raw):
                    for label, x in [(arm, c), ("raw_" + arm, r)]:
                        row[label] = gates.STATISTICS[k](x.simulated, x.measured, valid, x.options)
                changes.append(row)
            if base.case in full.DEVELOPMENT and base.instrument == "thermistor":
                development.append((base, signed))
            if base.case in ("C", "D", "E"):
                for j, direction in enumerate(base.directions):
                    keep = valid[:, j]
                    if not keep.any():
                        continue
                    row = dict(dx=dx, name=name, direction=direction, n=keep.sum())
                    for arm, c in zip(ARMS, (base, signed)):
                        for k in ("q", "r", "abs_bias"):
                            row[arm + "_" + k] = gates.STATISTICS[k](
                                c.simulated[:, j], c.measured[:, j], keep, c.options
                            )
                    directions.append(row)
        if mode == "velocity-d":
            continue
        assert len(development) == 3
        result = gates.benefit(development)
        print(dx, "benefit", result)
        for k in ("q", "abs_bias"):
            benefits.append(dict(dx=dx, passes=result["passes"], **asdict(result[k])))
    for name, rows in (
        ("scores", changes),
        ("angles", angles),
        ("directions", directions),
        ("benefit", benefits),
    ):
        if rows:
            save(f"{prefix}-{name}.csv", rows)


def plot():
    """Plot the two independent tests from the saved CSVs."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    def read(name):
        with (OUT / name).open() as stream:
            return list(csv.DictReader(stream))

    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.78, bottom=0.22, wspace=0.52)
    fig.suptitle(
        "Does the signed street projection improve the wind field?",
        x=0.05,
        y=0.96,
        ha="left",
        fontsize=16,
        weight="bold",
    )
    for ax in (left, right):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="y", color="#e2e8eb")
        ax.set_axisbelow(True)
    left.set_title("Two blocks  ·  10 m street  ·  10 m height", loc="left", pad=12)
    left.axhline(0, color="#677780", lw=1)
    ideal_rows = read("ideal.csv")
    for arm, color, marker in zip(ARMS, ("#b54b25", "#056d76"), ("o", "s")):
        rows = sorted(
            (r for r in ideal_rows if r["arm"] == arm and float(r["z"]) == 10 and int(r["width"]) == 10),
            key=lambda r: int(r["angle"]),
        )
        angles = [int(r["angle"]) for r in rows]
        left.plot(
            angles,
            [float(r["projection_v"]) for r in rows],
            marker=marker,
            color=color,
            label=arm.capitalize(),
            lw=2,
        )
    left.set_xticks(angles)
    left.set_ylabel("Northward velocity after solve (m/s)")
    left.set_xlabel("Inflow angle from east (°), positive toward north", labelpad=9)
    left.legend(frameon=False, loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.23))
    right.set_title("AIJ speed hit rate  ·  2 m grid", loc="left", pad=12)
    rows = [
        r
        for r in read("2m-scores.csv")
        if r["score"] == "q" and "thermistor" in r["name"] and r["name"][0] in "DE"
    ]
    rows += [r for r in read("2m-benefit.csv") if r["score"] == "q"]
    right.axvline(0, color="#677780", lw=1)
    for j, r in enumerate(rows):
        x, lo, hi = (float(r[k]) for k in ("point", "low", "high"))
        color = "#142e43" if j == 3 else "#4b7388"
        right.errorbar(x, j, xerr=[[x - lo], [hi - x]], color=color, marker="o", capsize=4, lw=2)
    right.set_yticks(range(4), ["D", "E before", "E after", "Mean"])
    right.set_ylim(3.55, -0.55)
    right.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    right.set_xlabel("Signed minus original (percentage points)", labelpad=9)
    right.text(0.5, -0.30, "Paired 95% intervals over probes", transform=right.transAxes, ha="center")
    fig.savefig(OUT / "sign-check.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extension", type=Path)
    parser.add_argument("--validation-dir", type=Path, default=HERE.parent / "validation")
    modes = ["fast", "2m", "full", "velocity-d"]
    parser.add_argument(
        "task", choices=["study", "plot", "ideal", *modes, *("score-" + m for m in modes)]
    )
    args = parser.parse_args()
    sys.path.insert(0, str(args.validation_dir.resolve()))
    OUT.mkdir(exist_ok=True, parents=True)
    if args.task == "plot":
        return plot()
    if args.task != "ideal" and not (args.validation_dir / "run_full_validation.py").is_file():
        parser.error("Pass --validation-dir pointing to validation/ in a develop checkout with AIJ data")
    if args.task.startswith("score"):
        return score(args.task.removeprefix("score-"))
    from canyon_components import build_experiment

    with tempfile.TemporaryDirectory(prefix="qes-sign-") as temp:
        load_extension(args.extension or build_experiment(Path(temp)))
        if args.task == "study":
            ideal()
            for mode in ("fast", "2m", "velocity-d"):
                campaign(mode)
                score(mode)
            plot()
        elif args.task == "ideal":
            ideal()
        else:
            campaign(args.task)


if __name__ == "__main__":
    main()
