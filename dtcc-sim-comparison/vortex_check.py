"""Factorial test of canyon circulation and tangent sign in a disposable build."""

import argparse
import csv
import json
import os
from itertools import groupby, product
from pathlib import Path
import sys
import tempfile
from dataclasses import asdict, replace
from functools import partial

import numpy as np

import sign_check as sign

OUT = sign.HERE / "output" / "vortex-check"
SCALES = (1.0, 0.75, 0.5, 0.25, 0.0)
VARIANTS = tuple(product(sign.ARMS, SCALES))
CONTROL = VARIANTS[0]


def select(arm, scale):
    sign.select(arm)
    os.environ.pop("GAP_VORTEX_PROFILE", None)
    os.environ.pop("QES_CURL", None)
    os.environ.pop("QES_SKEW", None)
    os.environ.pop("QES_CURL_SMOOTH", None)
    if isinstance(scale, str) and scale.endswith(("-1x", "-2x")):
        scale, factor = scale.rsplit("-", 1)
        os.environ["QES_CURL_SMOOTH"] = factor[0]
    if scale in ("off", "loop25", "loop50", "skew25"):
        from mass_vortex import select as select_curl

        select_curl(scale)
        return
    if scale == "half-linear":
        os.environ["GAP_VORTEX_PROFILE"] = "linear"
        os.environ["GAP_VORTEX_SCALE"] = "0.5"
    elif isinstance(scale, str):
        os.environ["GAP_VORTEX_PROFILE"] = scale
    else:
        os.environ["GAP_VORTEX_SCALE"] = str(scale)


def suffix(scale):
    return scale if isinstance(scale, str) else str(int(scale * 100))


def audit():
    if "QES_CURL" not in os.environ:
        return {}
    path = Path(os.environ["QES_CURL_AUDIT"])
    data = path.read_text().split()
    path.unlink()
    keys = ("loops", "cells", "max_div", "rms_div", "peak_h", "peak_w")
    if len(data) > len(keys):
        from smooth_vortex import AUDIT_FIELDS

        keys += AUDIT_FIELDS
    return dict(zip(keys, map(float, data), strict=True))


def save(name, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run_path(spec, arm, scale, root=None):
    return (root or OUT) / "runs" / f"{arm}-{suffix(scale)}" / f"{spec.key}.json"


def solve(mode):
    from dtcc_qes import wind
    from aij import runner, sampling, case_ab
    import run_full_validation as full

    fingerprint = runner.fingerprint()
    # Each group shares the same geometry, grid, model and solver. Only the
    # inflow direction and the two temporary environment switches vary.
    for dx, specs in sign.plans(mode):
        for _, group in groupby(specs, key=lambda s: (s.case, s.state)):
            model = None
            try:
                for spec in group:
                    args = runner.inputs(spec)
                    probes, uref = args["probes"], args["reference_speed"]
                    if spec.case in ("A", "B"):
                        wall = case_ab.surface_distance(probes.xyz, spec.case)
                    else:
                        wall = sampling.wall_distance(probes.xyz[:, :2], args["polygons"])
                    for arm, scale in VARIANTS:
                        path = run_path(spec, arm, scale)
                        if path.exists() and json.loads(path.read_text())["fingerprint"] == fingerprint:
                            continue
                        print("RUN", mode, dx, spec.case, spec.state, spec.label, arm, scale, flush=True)
                        select(arm, scale)
                        if model is None:
                            model = wind.prepare(args["city"], args["profile"], **args["run"])
                            first = spec
                        assert replace(spec, label=first.label, direction=first.direction) == first
                        result = model.run(args["profile"])
                        sample = sampling.probe_sample(result, probes.xyz)
                        record = dict(
                            curl=audit(),
                            key=spec.key,
                            spec=spec.to_dict(),
                            arm=arm,
                            scale=scale,
                            fingerprint=fingerprint,
                            converged=result.diagnostics.converged,
                            profile=dict(reference_speed=uref),
                            probes=dict(
                                ids=probes.ids,
                                xyz=probes.xyz,
                                wall_distance=wall,
                                velocity=sample["velocity"],
                                K=sample["speed"] / uref,
                            ),
                        )
                        if mode.startswith("velocity-") and not record["converged"]:
                            raise RuntimeError(f"Unconverged velocity check {spec.name}")
                        if scale == 1:
                            prior = runner.load(sign.OUT / arm / spec.case, spec.key)
                            if prior and prior["fingerprint"] == fingerprint:
                                full.verify_record(prior, spec, fingerprint)
                                np.testing.assert_equal(
                                    prior["probes"]["velocity"], runner._clean(sample["velocity"])
                                )
                                record["matches_prior"] = True
                        path.parent.mkdir(parents=True, exist_ok=True)
                        tmp = path.with_suffix(".tmp")
                        tmp.write_text(json.dumps(runner._clean(record), allow_nan=False))
                        tmp.replace(path)
                        del result
            finally:
                if model is not None:
                    model.close()


def demo(variants=VARIANTS, *, observe=None):
    from case import case_id, flat_city
    from dtcc_qes import wind
    from gap_attribution import gap_ids, PROBE
    from report import compare_plane, sample_qes, sample_sim
    from solvers import qes_profile

    directory = OUT.parent
    case = json.loads((directory / "case.json").read_text())
    with np.load(directory / "planes.npz") as planes, np.load(directory / "sim.npz") as source:
        assert str(planes["case_id"]) == str(source["case_id"]) == case_id(case)
        x, y, z = (planes[k] for k in ("x", "y", "heights"))
        area = (x[1] - x[0]) * (y[1] - y[0])
        calm = float(planes["calm_m_s"])
        sim = sample_sim(source, x, y, z, case["domain"][2])
        np.testing.assert_allclose(sim, planes["sim_uv"], rtol=0, atol=1e-8)
        baseline = planes["qes_uv"]
        shared = planes["coverage"] == 3
    xx, yy = np.meshgrid(x, y)
    gaps = gap_ids(case, xx, yy)
    probe = (xx == PROBE[0]) & (yy == PROBE[1])
    assert probe.sum() == 1
    fields = {}
    audits = []
    with wind.prepare(
        flat_city(case),
        qes_profile(case),
        resolution=1.0,
        bounds=tuple(case["domain"]),
        terrain=case["domain"][2],
        footprints=wind.Footprints(fallback="tallest"),
        height_policy="allow_estimated",
        solver=wind.Solver(raise_on_failure=True),
    ) as model:
        for variant in variants:
            select(*variant)
            result = model.run(qes_profile(case))
            if observe:
                observe(variant, result)
            if "QES_CURL" in os.environ:
                audits.append(dict(arm=variant[0], scale=variant[1], **audit()))
            if not result.diagnostics.converged:
                raise RuntimeError(f"Unconverged demo {variant}")
            stop = np.searchsorted(result.z, max(z)) + 2
            volume = dict(
                x=result.x + np.float64(result.origin[0]),
                y=result.y + np.float64(result.origin[1]),
                z=result.z[:stop],
                fluid=~result.solid_mask[:stop],
                velocity=result.velocity[:stop],
            )
            q = sample_qes(volume, x, y, z)
            np.testing.assert_equal(np.isfinite(q), np.isfinite(baseline))
            if variant == CONTROL:
                np.testing.assert_allclose(q, baseline, rtol=0, atol=1e-6)
            fields[variant] = q
            print("Demo", variant, q[-1, probe], flush=True)
            del result, volume
    # Keep direction comparisons on exactly the same moving probes for the whole sweep.
    # Also retain the original pairwise calm-mask statistics for comparability.
    moving = (
        np.logical_and.reduce([np.linalg.norm(v, axis=-1) >= calm for v in (sim, *fields.values())])
        & shared
    )
    rows, probes = [], []
    regions = dict(
        city=np.ones_like(gaps, bool),
        gaps=gaps > 0,
        outside=gaps == 0,
        gap1=gaps == 1,
        gap2=gaps == 2,
        gap3=gaps == 3,
    )
    for (arm, scale), field in fields.items():
        for k, height in enumerate(z):
            common = dict(arm=arm, scale=scale, height_m=height)
            u, v = field[k, probe][0]
            su, sv = sim[k, probe][0]
            probes.append(dict(**common, qes_u=u, qes_v=v, sim_u=su, sim_v=sv))
            for name, mask in regions.items():
                keep = shared[k] & mask
                q, s = field[k, keep], sim[k, keep]
                _, angle, _, stats = compare_plane(q, s, calm, area)
                a = np.abs(angle[moving[k, keep]])
                rows.append(
                    dict(
                        **common,
                        region=name,
                        **stats,
                        vector_rmse=np.sqrt(np.mean(np.sum((q - s) ** 2, axis=1))),
                        qes_west_pct=100 * np.mean(q[:, 0] < 0),
                        sim_west_pct=100 * np.mean(s[:, 0] < 0),
                        mean_u=q[:, 0].mean(),
                        mean_v=q[:, 1].mean(),
                        sim_mean_u=s[:, 0].mean(),
                        sim_mean_v=s[:, 1].mean(),
                        common_n=len(a),
                        common_median_deg=np.median(a),
                        common_p90_deg=np.percentile(a, 90),
                    )
                )
    pooled = []
    for arm, scale in fields:
        for region in regions:
            group = [r for r in rows if (r["arm"], r["scale"], r["region"]) == (arm, scale, region)]
            pooled.append(
                dict(
                    arm=arm,
                    scale=scale,
                    region=region,
                    vector_rmse=np.sqrt(np.mean([r["vector_rmse"] ** 2 for r in group])),
                    speed_mae=np.mean([r["speed_mae_m_s"] for r in group]),
                )
            )
    save("pooled.csv", pooled)
    if audits:
        save("audit-demo.csv", audits)
    save("demo.csv", rows)
    save("probe.csv", probes)
    np.savez_compressed(
        OUT / "fields.npz",
        x=x,
        y=y,
        heights=z,
        case_id=case_id(case),
        sim=sim,
        moving=moving,
        shared=shared,
        gaps=gaps,
        calm=calm,
        **{f"{arm}_{suffix(scale)}": q for (arm, scale), q in fields.items()},
    )


def components(variants=VARIANTS):
    """Resolve the saved horizontal fields in the frame of the opposite wall."""
    from shapely.geometry import Polygon, Point
    from gap_attribution import CENTRES
    from case import case_id

    case = json.loads((OUT.parent / "case.json").read_text())
    buildings = [Polygon(b["rings"][0]) for b in case["buildings"]]
    with np.load(OUT / "fields.npz") as data:
        assert str(data["case_id"]) == case_id(case)
        gaps, shared, z = (data[key] for key in ("gaps", "shared", "heights"))
        east = np.zeros((*gaps.shape, 2))
        # All three downstream west walls are single straight segments. Use
        # the longest segment on the west side, oriented towards the south.
        for i, centre in enumerate(CENTRES[1:], 1):
            block = next(b for b in buildings if b.contains(Point(centre)))
            coords = np.asarray(block.exterior.coords)
            mid = (coords[:-1] + coords[1:]) / 2
            edges = np.diff(coords, axis=0)[mid[:, 0] < block.centroid.x]
            edge = edges[np.argmax(np.linalg.norm(edges, axis=1))]
            tangent = -np.sign(edge[1]) * edge / np.linalg.norm(edge)
            east[gaps == i] = [-tangent[1], tangent[0]]
        south = np.stack((east[..., 1], -east[..., 0]), axis=-1)
        basis = np.stack((east, south), axis=-1)

        def resolve(field):
            return np.einsum("zyxi,yxij->zyxj", field, basis)

        sim = resolve(data["sim"])
        rows = []
        for arm, scale in variants:
            field = data[f"{arm}_{suffix(scale)}"]
            q = resolve(field)
            for h, height in enumerate(z):
                for i in range(4):
                    mask = shared[h] & ((gaps == i) if i else (gaps > 0))
                    a, b = q[h, mask], sim[h, mask]
                    np.testing.assert_allclose(
                        np.linalg.norm(a, axis=1), np.linalg.norm(field[h, mask], axis=1)
                    )
                    row = dict(
                        arm=arm,
                        scale=scale,
                        height_m=height,
                        region=f"gap{i}" if i else "gaps",
                        n=len(a),
                    )
                    for j, key in enumerate(("cross", "along")):
                        row[key + "_qes"] = a[:, j].mean()
                        row[key + "_sim"] = b[:, j].mean()
                        row[key + "_rmse"] = np.sqrt(np.mean((a[:, j] - b[:, j]) ** 2))
                    rows.append(row)
    save("components.csv", rows)


def ideal(variants=VARIANTS, *, height=False):
    """Verify the switch against native faces in a fully active north-south canyon."""
    rows = []
    references = {}
    for arm, scale in variants:
        select(arm, scale)
        trace = sign.street_trace(20, 30)
        frames = {f["stage"]: f for f in trace["frames"]}
        assert np.all(np.asarray(frames["canyon"]["flags"]) == 6)
        faces = frames["canyon"]["faces"]
        if scale == 1:
            references[arm] = faces.copy()
        # u and w circulate, v runs along the street.
        if isinstance(scale, str):
            from height_vortex import face_factors

            factors = face_factors(scale, trace)
        else:
            factors = [scale, scale, 1, 1, scale, scale]
        np.testing.assert_allclose(faces, references[arm] * factors, rtol=0, atol=2e-6)
        stages = ("canyon", "tall_buildings", "projection") if height else ("canyon", "projection")
        for stage in stages:
            cells = frames[stage]["faces"].reshape(-1, 3, 2, 3, 2)
            for h, (z, fraction) in enumerate(((1.75, 0.25), (5, 0.5), (10, 0.5))):
                centres = cells[:, h].mean(axis=-1, dtype=float)
                uvw = (1 - fraction) * centres[:, 0] + fraction * centres[:, 1]
                rows.append(
                    dict(
                        arm=arm,
                        scale=scale,
                        stage=stage,
                        height_m=z,
                        u=uvw[:, 0].mean(),
                        v=uvw[:, 1].mean(),
                        rms_w=np.sqrt(np.mean(uvw[:, 2] ** 2)),
                    )
                )
    save("ideal.csv", rows)


def vectors(records, arm, scale, dx):
    """Supplement Case D's angular scores with normalized horizontal vector errors."""
    from aij import tables, metrics

    obs = tables.load_exp_s()
    r = records["D", "-", "0 deg."]
    np.testing.assert_equal(np.array(r["probes"]["ids"]), np.array(obs.ids))
    mask = obs.measured
    measured = obs.velocity[mask, :2] / obs.reference["speed"]
    velocity = np.asarray(r["probes"]["velocity"], float)[mask, :2] / r["profile"]["reference_speed"]
    error = metrics.angle_error(velocity, measured)
    if not np.all(np.isfinite(error)):
        raise ValueError("Incomplete Case D vector observations")
    points = [
        dict(
            arm=arm,
            scale=scale,
            dx=dx,
            id=i,
            obs_u=m[0],
            obs_v=m[1],
            qes_u=q[0],
            qes_v=q[1],
            angle_deg=a,
        )
        for i, m, q, a in zip(np.array(obs.ids)[mask], measured, velocity, error)
    ]
    return points, dict(
        mean_deg=error.mean(),
        within_30_n=int((error <= 30).sum()),
        vector_rmse=np.sqrt(np.mean(np.sum((measured - velocity) ** 2, axis=1))),
    )


def measurements(specs, arm, scale, fingerprint, root=None):
    """Run the benchmark package's alignment and scoring on compact probe records."""
    from aij import compare

    records = {}
    for spec in specs:
        r = json.loads(run_path(spec, arm, scale, root).read_text())
        if (r["spec"], r["arm"], r["scale"], r["fingerprint"]) != (
            spec.to_dict(),
            arm,
            scale,
            fingerprint,
        ):
            raise RuntimeError(f"Mismatched benchmark record {spec.name}")
        records[spec.case, spec.state, spec.label] = r
    rows = compare.case_d(records, ("K",))
    if specs[0].case != "D":
        rows += compare.case_c(records, ("K",)) + compare.case_e_comparisons(records, ("K",))
        for case in ("A", "B"):
            rows.extend(c for c in compare.isolated(records, case) if c.quantity == "K")
    angles = compare.split_fibre_extras(records)["angle_error"]
    n = len(angles.pop("values"))
    points, extra = vectors(records, arm, scale, specs[0].resolution)
    return (
        {r.name: r for r in rows if r.quantity == "K"},
        points,
        dict(
            n=n,
            **angles,
            **extra,
            runs=len(records),
            converged=sum(r["converged"] for r in records.values()),
            matches_prior=sum(r.get("matches_prior", False) for r in records.values()),
        ),
    )


def score(mode, *, height=False):
    from aij import gates
    from aij.metrics import scores

    changes, angles, directions, benefits, points, effects = [], [], [], [], [], []
    fingerprint = None
    for dx, specs in sign.plans(mode):
        if fingerprint is None:
            fingerprint = json.loads(run_path(specs[0], *CONTROL).read_text())["fingerprint"]
        refs = {}
        for arm, scale in VARIANTS:
            rows, obs, angle = measurements(specs, arm, scale, fingerprint)
            points.extend(obs)
            settings = dict(dx=dx, arm=arm, scale=scale)
            angles.append(dict(**settings, **angle))
            if scale == 1:
                refs[arm] = rows
            if scale == "off":
                refs[arm, "off"] = rows
            development, same_sign, harms, vs_off = [], [], [], []
            # Preserve the validation suite's D, E-before, E-after ordering so
            # its seeded bootstrap uses the same resamples in each row.
            for name in rows:
                raw = rows[name]
                candidate = gates.instrument_view(raw)
                base = gates.instrument_view(refs["original"][name])
                for key in ("measured", "ids", "directions"):
                    np.testing.assert_equal(getattr(base, key), getattr(candidate, key))
                np.testing.assert_equal(np.isfinite(base.simulated), np.isfinite(candidate.simulated))
                valid = np.isfinite(base.measured) & np.isfinite(base.simulated)
                if candidate.case in ("A", "B"):
                    np.testing.assert_equal(base.simulated, candidate.simulated)
                stats = tuple(gates.STATISTICS)
                identical = np.array_equal(candidate.simulated, base.simulated, equal_nan=True)
                deltas = (
                    {k: gates.Change(k, 0.0, 0.0, 0.0, True, False) for k in stats}
                    if identical
                    else gates.paired_changes(base, candidate, stats)
                )
                for k, delta in deltas.items():
                    if delta.harm:
                        harms.append(f"{name} {k}")
                    row = dict(**settings, name=name, n=int(valid.sum()), **asdict(delta))
                    for label, c in (("original", base), ("candidate", candidate), ("raw", raw)):
                        row[label] = gates.STATISTICS[k](c.simulated, c.measured, valid, c.options)
                    changes.append(row)
                if candidate.case in ("D", "E") and candidate.instrument == "thermistor":
                    development.append((base, candidate))
                    same_sign.append((gates.instrument_view(refs[arm][name]), candidate))
                    if (arm, "off") in refs and scale != "off":
                        vs_off.append((gates.instrument_view(refs[arm, "off"][name]), candidate))
                if candidate.case in ("C", "D", "E"):
                    for j, direction in enumerate(candidate.directions):
                        if valid[:, j].any():
                            s = scores(candidate.simulated[:, j], candidate.measured[:, j])
                            directions.append(
                                dict(
                                    **settings,
                                    name=name,
                                    direction=direction,
                                    **{
                                        k: s[k]
                                        for k in ("count", "hit_rate", "r", "bias", "mae", "rmse")
                                    },
                                )
                            )
            if mode != "velocity-d":
                assert len(development) == 3
                result = gates.benefit(development)
                within = result if arm == "original" else gates.benefit(same_sign)
                if vs_off:
                    effect = gates.benefit(vs_off)
                    for k in ("q", "abs_bias"):
                        effects.append(dict(**settings, **asdict(effect[k])))
                for k in ("q", "abs_bias"):
                    w = within[k]
                    benefits.append(
                        dict(
                            **settings,
                            **asdict(result[k]),
                            same_sign_delta=w.point,
                            same_sign_low=w.low,
                            same_sign_high=w.high,
                            benefit=result["passes"],
                            harms=" | ".join(harms),
                            passes=result["passes"] and not harms,
                        )
                    )
                print(mode, settings, result["q"], harms, flush=True)
            else:
                print(mode, settings, angle["median"], harms, flush=True)
    for key, data in (
        ("scores", changes),
        ("angles", angles),
        ("directions", directions),
        ("benefit", benefits),
        ("vs-off", effects),
        ("vectors", points),
    ):
        if data:
            save(f"{mode}-{key}.csv", data)
    if height:
        from height_vortex import compare_fixed

        compare_fixed(OUT, mode, run_path, measurements, save)


def read(name):
    with (OUT / name).open() as stream:
        return list(csv.DictReader(stream))


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.ticker import PercentFormatter
    import figures as f

    case = json.loads((OUT.parent / "case.json").read_text())
    fig = f.page(
        "Southeast gaps at 10 m",
        "Blue indicates flow toward the west. Arrows show horizontal direction at speeds of at least 0.5 m/s.",
        (14, 9),
    )
    axes = fig.subplots(
        2, 3, gridspec_kw=dict(left=0.055, right=0.95, top=0.79, bottom=0.15, wspace=0.07, hspace=0.22)
    )
    maps = [
        ("original_100", "Original · 100%"),
        ("original_25", "Original · 25%"),
        ("sim", "dtcc-sim"),
        ("signed_100", "Signed · 100%"),
        ("signed_25", "Signed · 25%"),
        ("signed_0", "Signed · 0%"),
    ]
    norm = Normalize(-3, 3)
    with np.load(OUT / "fields.npz") as data:
        j = data["heights"].tolist().index(10)
        mask = data["shared"][j]
        for ax, (key, title) in zip(axes.flat, maps):
            v = data[key][j]
            f.map_image(ax, case, np.where(mask, v[..., 0], np.nan), 10, f.DIFF, norm, bounds=f.ZOOM)
            speed = np.linalg.norm(v, axis=-1)
            unit = np.full_like(v, np.nan)
            np.divide(v, speed[..., None], out=unit, where=(mask & (speed >= data["calm"]))[..., None])
            arrows = unit[::4, ::4]
            ax.quiver(
                data["x"][::4],
                data["y"][::4],
                arrows[..., 0],
                arrows[..., 1],
                angles="xy",
                scale_units="xy",
                scale=1 / 5,
                pivot="middle",
                color=f.INK,
                width=0.0048,
                headwidth=3.9,
            )
            for color, lw in [("white", 3), (f.INK, 1)]:
                ax.scatter(*f.PROBE, s=90, facecolor="none", edgecolor=color, linewidth=lw)
            ax.set_title(title, loc="left", weight="bold", color=f.INK)
    f.scale_bar(axes[0, 0], f.ZOOM, 20)
    f.colorbar(
        fig,
        [0.065, 0.082, 0.34, 0.015],
        f.DIFF,
        norm,
        [-3, -2, -1, 0, 1, 2, 3],
        "Eastward velocity (m/s)",
        extend="both",
    )
    fig.text(
        0.49,
        0.065,
        "Percentages give the retained vortex strength.\nThe circle marks the same probe in each panel.",
        color=f.MUTED,
        fontsize=11,
    )
    fig.savefig(OUT / "flow.png", dpi=160)
    plt.close(fig)

    fig = f.page(
        "Vortex strength and the direction of street flow",
        "Southeast gaps in the flat-ground demo   /   1 m QES grid   /   horizontal wind after mass conservation",
        (14, 8),
    )
    axes = fig.subplots(
        2, 3, gridspec_kw=dict(left=0.065, right=0.965, top=0.745, bottom=0.14, wspace=0.26, hspace=0.53)
    )
    rows = read("demo.csv")
    comp = read("components.csv")
    for j, height in enumerate((1.75, 5, 10)):

        def series(source, arm, key):
            return [
                float(r[key])
                for r in source
                if r["region"] == "gaps" and float(r["height_m"]) == height and r["arm"] == arm
            ]

        for arm, c, m in zip(sign.ARMS, (f.ORANGE, f.TEAL), ("o", "s")):
            axes[0, j].plot(
                SCALES, series(rows, arm, "vector_rmse"), color=c, marker=m, lw=2, label=arm.capitalize()
            )
            axes[1, j].plot(
                SCALES, series(comp, arm, "cross_qes"), color=c, marker=m, lw=2, label=arm.capitalize()
            )
        axes[1, j].axhline(
            series(comp, "signed", "cross_sim")[0], ls="--", color=f.INK, label="dtcc-sim mean"
        )
        for k, ax in enumerate(axes[:, j]):
            style_axis(ax)
            ax.set_xticks(SCALES)
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.set_ylim((0.6, 2.9) if k == 0 else (-1.6, 0.25))
            ax.set_title(
                f"{height:g} m   ·   " + ("Vector RMSE" if k == 0 else "Mean cross-street flow"),
                loc="left",
                color=f.INK,
                weight="bold",
            )
            if j == 0:
                ax.set_ylabel("m/s")
            if k == 1:
                ax.set_xlabel("Retained vortex strength")
    fig.legend(
        *axes[1, 0].get_legend_handles_labels(),
        loc="center left",
        bbox_to_anchor=(0.05, 0.80),
        ncol=3,
        frameon=False,
    )
    f.note(
        fig,
        "The cross-street axis is perpendicular to the downstream wall. Negative values point back toward the upstream building.",
    )
    fig.savefig(OUT / "heights.png", dpi=160)
    plt.close(fig)
    if (OUT / "2m-benefit.csv").exists():
        plot_aij()


def style_axis(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=5)
    ax.grid(axis="y", color="#dee4e6")
    ax.set_axisbelow(True)
    ax.set_facecolor("none")


def plot_aij():
    import matplotlib.pyplot as plt
    import figures as f

    fig = f.page(
        "AIJ wind-tunnel measurements",
        "2 m grid   /   speed across all development directions and horizontal vectors for Case D at 0°",
        (14, 7.5),
    )
    left, right = fig.subplots(
        1, 2, gridspec_kw=dict(left=0.095, right=0.96, top=0.725, bottom=0.235, wspace=0.31)
    )
    rows = read("2m-benefit.csv")
    for ax in (left, right):
        style_axis(ax)
    left.axvline(0, color=f.INK, lw=1)
    left.set_title("Change in speed hit rate", loc="left", weight="bold")
    for arm, offset, c in zip(sign.ARMS, (-0.12, 0.12), (f.ORANGE, f.TEAL)):
        points = [r for r in rows if r["arm"] == arm and r["score"] == "q"]
        point, lo, hi = np.array([[float(r[k]) for r in points] for k in ("point", "low", "high")]) * 100
        left.errorbar(
            point,
            np.arange(len(points)) + offset,
            xerr=[point - lo, hi - point],
            capsize=3,
            color=c,
            marker="o",
            ls="none",
            label=arm.capitalize(),
        )
    left.set_yticks(range(5), [f"{100 * s:g}%" for s in SCALES])
    left.set_ylim(4.5, -0.5)
    left.set_ylabel("Retained vortex strength")
    left.set_xlabel("Change from original at 100% (percentage points)", labelpad=9)
    left.legend(ncol=2, frameon=False, bbox_to_anchor=(0, 1.085), loc="lower left", borderaxespad=0)

    vectors = read("2m-vectors.csv")
    right.set_title("Case D · eastward velocity at probe 15", loc="left", weight="bold")
    rows = [r for r in vectors if r["id"] == "15" and r["arm"] == "original"]
    right.axhline(0, color=f.INK, lw=1)
    right.plot(
        [100 * float(r["scale"]) for r in rows],
        [float(r["qes_u"]) for r in rows],
        color=f.ORANGE,
        marker="o",
        lw=2,
        label="QES · original",
    )
    right.axhline(float(rows[0]["obs_u"]), ls="--", color=f.INK, label="Measured")
    right.set_ylabel("Eastward velocity / reference speed")
    right.set_xticks([s * 100 for s in SCALES], [f"{100 * s:g}%" for s in SCALES])
    right.set_xlabel("Retained vortex strength", labelpad=9)
    right.set_ylim(-0.075, 0.13)
    right.legend(ncol=2, frameon=False, bbox_to_anchor=(0, 1.085), loc="lower left", borderaxespad=0)
    f.note(
        fig,
        "The speed score weights D thermistor and both E states equally. Bars show 95% paired bootstrap intervals over probes.\n"
        "Both projection conventions give the same eastward component at probe 15 to three decimal places.",
    )
    fig.savefig(OUT / "aij.png", dpi=160)
    plt.close(fig)


def main():
    global OUT, VARIANTS
    parser = argparse.ArgumentParser(description=__doc__)
    experiment = parser.add_mutually_exclusive_group()
    experiment.add_argument(
        "--smooth", action="store_true", help="Limit edge potential slopes before taking the curl"
    )
    experiment.add_argument("--mass", action="store_true", help="Test closed grid circulation")
    experiment.add_argument(
        "--height", action="store_true", help="Test height tapers instead of fixed strengths"
    )
    parser.add_argument("--extension", type=Path)
    parser.add_argument("--validation-dir", type=Path, default=sign.HERE.parent / "validation")
    parser.add_argument("--mode", choices=("fast", "2m", "velocity-d", "velocity-2m"))
    parser.add_argument(
        "task", choices=["study", "solve", "demo", "score", "plot", "ideal", "components"]
    )
    args = parser.parse_args()
    transform = None
    prepare_copy = None
    make_plots = plot
    demo_variants = VARIANTS
    if args.height:
        import height_vortex

        OUT = sign.HERE / "output" / "height-vortex"
        VARIANTS = tuple(product(sign.ARMS, height_vortex.PROFILES))
        demo_variants = tuple(product(sign.ARMS, (*height_vortex.PROFILES, 0.50, 0.25)))
        transform = height_vortex.transform
        make_plots = partial(height_vortex.plot, OUT)
    if args.mass or args.smooth:
        import mass_vortex

        prepare_copy = mass_vortex.prepare_copy
        if args.smooth:
            import smooth_vortex

            study = smooth_vortex
            OUT = sign.HERE / "output" / "smooth-vortex"
        else:
            study = mass_vortex
            OUT = sign.HERE / "output" / "mass-vortex"
        VARIANTS = tuple(product(sign.ARMS, study.PROFILES))
        demo_variants = VARIANTS
        make_plots = partial(study.plot, OUT)
    OUT.mkdir(exist_ok=True, parents=True)
    sys.path.insert(0, str(args.validation_dir.resolve()))
    if args.task == "plot":
        return make_plots()
    if args.task == "components":
        return components(demo_variants)
    if (
        args.task in ("solve", "score", "study")
        and not (args.validation_dir / "run_full_validation.py").is_file()
    ):
        parser.error("Pass --validation-dir pointing to validation/ in a develop checkout with AIJ data")
    modes = [args.mode] if args.mode else ["2m", "velocity-d"]
    if args.smooth and not args.mode:
        modes = ["velocity-2m", "velocity-d"]
    if args.mass and not args.mode:
        modes.append("velocity-2m")

    def score_mode(mode):
        score(mode, height=args.height)
        if args.smooth:
            smooth_vortex.check_scores(mode, OUT, run_path, measurements, save)
        elif args.mass:
            mass_vortex.audit_runs(mode, OUT, run_path, save)

    if args.task == "score":
        for mode in modes:
            score_mode(mode)
        return
    from canyon_components import build_experiment

    with tempfile.TemporaryDirectory(prefix="qes-vortex-") as temp:
        extension = args.extension or build_experiment(
            Path(temp), transform=transform, prepare_copy=prepare_copy
        )
        if args.mass or args.smooth:
            if args.smooth and b"QES_CURL_SMOOTH" not in extension.read_bytes():
                raise ValueError("Missing slope limiter")
            if b"QES_CURL_AUDIT" not in extension.read_bytes():
                raise ValueError("Missing circulation experiment")
            os.environ["QES_CURL_AUDIT"] = str(Path(temp) / "audit.txt")
        if args.height and b"GAP_VORTEX_PROFILE" not in extension.read_bytes():
            raise ValueError("Missing height-dependent vortex experiment")
        if b"GAP_VORTEX_SCALE" not in extension.read_bytes():
            raise ValueError("Missing experimental vortex scale")
        sign.load_extension(extension)
        if args.task in ("demo", "study"):
            demo(demo_variants, observe=smooth_vortex.collect_w(OUT, save) if args.smooth else None)
            components(demo_variants)
            if args.smooth:
                smooth_vortex.check_demo(OUT)
            elif args.mass:
                mass_vortex.compare_demo(OUT, save)
        if args.task in ("ideal", "study"):
            if args.smooth:
                smooth_vortex.ideal(select, audit, save)
            elif args.mass:
                mass_vortex.ideal(select, audit, save)
                mass_vortex.section(select, audit, save)
            else:
                ideal(demo_variants, height=args.height)
        if args.task in ("solve", "study"):
            for mode in modes:
                solve(mode)
    if args.task == "study":
        for mode in modes:
            score_mode(mode)
        if "2m" in modes or args.mass or args.smooth:
            make_plots()


if __name__ == "__main__":
    main()
