"""Check dtcc-sim as a direction reference, then score QES street-canyon variants against it.

Direction is the primary measure: dtcc-sim is trusted to point the right way more than
it is trusted for exact speed. Speed ratios are reported as information only.

Steps, from the repository root:

    # QES variants on every case in the matrix (temporary native build, about 1 h)
    .venv/bin/python dtcc-sim-comparison/reference_check.py qes
    # after copying reference/ back from the dtcc-sim machine
    .venv/bin/python dtcc-sim-comparison/reference_check.py analyse

The thresholds below were declared on 2026-12-17, before any new dtcc-sim run.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

import reference_cases as rc
from case import ROOT, case_id
from report import direction_from, grid_axis, sample_qes, sample_sim

REFERENCE = ROOT / "output" / "reference"

VARIANTS = (
    ("original", 1.0),
    ("original", "off"),
    ("original", "skew25-1x"),
    ("original", "loop50-1x"),
    ("signed", 1.0),
    ("signed", "off"),
    ("signed", "skew25-1x"),
    ("signed", "loop50-1x"),
)
CONTROL = VARIANTS[0]
# Candidate first, baseline second. Each isolates one change.
PAIRS = (
    ("signed_100", "original_100"),
    ("signed_skew25-1x", "original_skew25-1x"),
    ("original_skew25-1x", "original_off"),
    ("signed_skew25-1x", "signed_off"),
    ("original_skew25-1x", "original_100"),
    ("signed_skew25-1x", "original_100"),
    ("signed_loop50-1x", "signed_skew25-1x"),
    # Added 2026-12-18, after the first results: the circulation against the legacy
    # vortex with the corrected tangent. Not part of the predeclared rules.
    ("signed_skew25-1x", "signed_100"),
    ("signed_loop50-1x", "signed_100"),
    ("signed_off", "signed_100"),
)

# Predeclared constants.
CALM = 0.5  # m/s; both speeds must reach it before a direction is compared
COMPONENT = 0.25  # m/s; |dtcc-sim component| needed before its sign is scored
VERTICAL = 0.2  # m/s; the same for w
MESH_DIRECTION = 15.0  # degrees; largest median dtcc-sim change between meshes for a usable plane
MESH_SIGN = 85.0  # percent; smallest dtcc-sim along-street sign agreement between meshes
MIRROR_DIRECTION = 15.0  # degrees; largest median asymmetry of the mirrored street pair
MINIMUM_POINTS = 20
# Declared 2026-12-18 in plan revision 3, after phase 0: a robust difference must also reach
# 2° or 2 pp. Phase 0 itself was scored without it (--minimum-effect 0).
MINIMUM_EFFECT = 2.0

PROFILE_HEIGHTS = np.arange(0.5, 24.01, 0.5)
PROFILE_X = 120.5
PROFILE_Y = (50.5, 55.5, 60.5, 65.5, 90.5, 120.5, 150.5, 175.5, 180.5, 185.5, 190.5)

# Lower is better for errors, higher for agreement. Speed is not judged.
METRICS = dict(median_deg=-1, p90_deg=-1, reversed_pct=-1, along_agree_pct=1, cross_agree_pct=1, w_agree_pct=1)


def key(variant):
    from vortex_check import suffix

    arm, scale = variant
    return f"{arm}_{suffix(scale)}"


def cases(base):
    """Every case in the matrix once, in priority order."""
    seen = {}
    for name, _, kind, value, _ in rc.runs(include_baseline=True):
        seen.setdefault(name, rc.build_case(kind, value, base))
    return seen


def layout(case):
    """Sampling grid, heights, street frame and region masks for one case."""
    street = case.get("kind") == "street"
    spacing = rc.STREET_SPACING if street else rc.DEMO_SPACING
    xmin, ymin, xmax, ymax = case["roi"]
    x, y = grid_axis(xmin, xmax, spacing), grid_axis(ymin, ymax, spacing)
    xx, yy = np.meshgrid(x, y)
    if street:
        gap = (xx > rc.STREET_GAP[0]) & (xx < rc.STREET_GAP[1])
        south, north = rc.STREET_SPAN
        regions = dict(
            all=np.ones_like(gap),
            gap=gap,
            core=gap & (yy >= south + 20) & (yy <= north - 20),
            south_end=gap & (yy >= south - 20) & (yy < south + 20),
            north_end=gap & (yy > north - 20) & (yy <= north + 20),
        )
        heights, tangent, normal = rc.STREET_HEIGHTS, rc.STREET_TANGENT, rc.STREET_NORMAL
    else:
        from gap_attribution import gap_ids

        gaps = gap_ids(case, xx, yy)
        regions = dict(all=np.ones_like(gaps, bool), gaps=gaps > 0)
        regions.update({f"gap{i}": gaps == i for i in (1, 2, 3)})
        heights, tangent, normal = rc.DEMO_HEIGHTS, rc.DEMO_TANGENT, rc.DEMO_NORMAL
    return dict(
        x=x,
        y=y,
        heights=np.asarray(heights, float),
        tangent=np.asarray(tangent),
        normal=np.asarray(normal),
        regions=regions,
        street=street,
    )


def role(case, region):
    """Whether a street end is where the along-street flow leaves or enters."""
    if case.get("kind") != "street" or not region.endswith("_end") or case["angle"] == 0:
        return ""
    north = case["angle"] > 0
    return "downstream" if (region == "north_end") == north else "upstream"


def grid_hash(lay):
    parts = [lay["x"], lay["y"], lay["heights"], PROFILE_HEIGHTS, np.asarray(PROFILE_Y)]
    return hashlib.sha256(b"".join(np.ascontiguousarray(p, float).tobytes() for p in parts)).hexdigest()


# ---------------------------------------------------------------- QES variants


def qes_volume(result, top):
    stop = np.searchsorted(result.z, top) + 2
    return dict(
        x=result.x + np.float64(result.origin[0]),
        y=result.y + np.float64(result.origin[1]),
        z=result.z[:stop],
        fluid=~result.solid_mask[:stop],
        velocity=result.velocity[:stop],
    )


def solve_case(name, case, folder, variants):
    from dtcc_qes import wind

    from case import flat_city
    from solvers import qes_profile
    from vortex_check import audit, select

    lay = layout(case)
    path = folder / "qes.npz"
    identity = dict(case_id=case_id(case), grid=grid_hash(lay), variants=[key(v) for v in variants])
    if path.is_file():
        with np.load(path, allow_pickle=False) as old:
            if json.loads(str(old["identity"])) == identity:
                print("Done", name, flush=True)
                return
    arrays, audits = {}, {}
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
            audits[key(variant)] = audit()
            if not result.diagnostics.converged:
                raise RuntimeError(f"Unconverged {name} {variant}")
            volume = qes_volume(result, max(lay["heights"].max(), PROFILE_HEIGHTS.max()))
            arrays[f"plane_{key(variant)}"] = sample_qes(volume, lay["x"], lay["y"], lay["heights"], 3)
            if lay["street"]:
                arrays[f"profile_{key(variant)}"] = sample_qes(
                    volume, [PROFILE_X], list(PROFILE_Y), PROFILE_HEIGHTS, 3
                )[:, :, 0]
            print(name, variant, audits[key(variant)].get("loops", ""), flush=True)
            del result, volume
    if name == "demo-270" and CONTROL in variants:
        # The production control must reproduce the saved demo report exactly.
        with np.load(ROOT / "output" / "planes.npz") as planes:
            if str(planes["case_id"]) == case_id(case):
                np.testing.assert_allclose(
                    arrays[f"plane_{key(CONTROL)}"][..., :2], planes["qes_uv"], rtol=0, atol=1e-6
                )
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path, identity=json.dumps(identity), audits=json.dumps(audits), **arrays
    )
    print("Saved", path, flush=True)


def run_qes(args):
    import mass_vortex  # noqa: F401  (checks the prototype is present)
    import sign_check as sign
    from canyon_components import build_experiment
    from run_reference import write_case

    base = json.loads((ROOT / "output" / "case.json").read_text())
    selected = cases(base)
    if args.only:
        selected = {n: c for n, c in selected.items() if n in args.only}
    variants = (CONTROL,) if args.production_only else VARIANTS
    with tempfile.TemporaryDirectory(prefix="qes-reference-") as temp:
        if not args.production_only:
            extension = args.extension or build_experiment(
                Path(temp), prepare_copy=mass_vortex.prepare_copy
            )
            if b"QES_CURL_SMOOTH" not in extension.read_bytes():
                raise ValueError("Missing slope limiter in the experimental build")
            os.environ["QES_CURL_AUDIT"] = str(Path(temp) / "audit.txt")
            sign.load_extension(extension)
        for name, case in selected.items():
            folder = args.reference / name
            write_case(folder, case)
            solve_case(name, case, folder, variants)


# Plan phase 1: the prototype variants and their typed settings on the integrated build,
# as (along_street_projection, canyon_vortex).
INTEGRATED = {
    ("original", 1.0): ("legacy", "legacy"),
    ("signed", 1.0): ("signed", "legacy"),
    ("original", "skew25-1x"): ("legacy", "closed_loop_v1"),
    ("signed", "skew25-1x"): ("signed", "closed_loop_v1"),
}


def run_integrated(args):
    """Solve the four combinations with the installed (integrated) build and compare every sampled
    plane and profile with the prototype's qes.npz."""
    from dtcc_qes import wind

    from case import flat_city
    from solvers import qes_profile

    if "QES_CURL" in os.environ or "GAP_SIGNED_ALONG" in os.environ:
        raise RuntimeError("Clear the prototype environment variables first")
    base = json.loads((ROOT / "output" / "case.json").read_text())
    selected = cases(base)
    if args.only:
        selected = {n: c for n, c in selected.items() if n in args.only}
    rows = []
    for name, case in selected.items():
        folder = args.reference / name
        lay = layout(case)
        with np.load(folder / "qes.npz", allow_pickle=False) as old:
            prototype = dict(old)
        if json.loads(str(prototype["identity"]))["grid"] != grid_hash(lay):
            raise RuntimeError(f"{name}: the prototype planes use another grid")
        arrays, stats = {}, {}
        for variant, (along, vortex) in INTEGRATED.items():
            settings = wind.Parameterizations(canyon_vortex=vortex, along_street_projection=along)
            with wind.prepare(
                flat_city(case),
                qes_profile(case),
                resolution=1.0,
                bounds=tuple(case["domain"]),
                terrain=case["domain"][2],
                footprints=wind.Footprints(fallback="tallest"),
                height_policy="allow_estimated",
                parameterizations=settings,
                solver=wind.Solver(raise_on_failure=True),
            ) as model:
                result = model.run(qes_profile(case))
            if not result.diagnostics.converged:
                raise RuntimeError(f"Unconverged {name} {variant}")
            stats[key(variant)] = result.metadata.get("canyon_circulation", {})
            volume = qes_volume(result, max(lay["heights"].max(), PROFILE_HEIGHTS.max()))
            arrays[f"plane_{key(variant)}"] = sample_qes(volume, lay["x"], lay["y"], lay["heights"], 3)
            if lay["street"]:
                arrays[f"profile_{key(variant)}"] = sample_qes(
                    volume, [PROFILE_X], list(PROFILE_Y), PROFILE_HEIGHTS, 3
                )[:, :, 0]
            del result, volume
        audits = json.loads(str(prototype["audits"]))
        for name_key, array in arrays.items():
            variant = name_key.split("_", 1)[1]
            reference = prototype[name_key]
            finite = np.isfinite(reference) & np.isfinite(array)
            if not np.array_equal(np.isfinite(reference), np.isfinite(array)):
                raise RuntimeError(f"{name} {name_key}: the sampled masks differ")
            loops = audits.get(variant, {}).get("loops")
            rows.append(dict(
                case=name,
                field=name_key,
                max_abs=float(np.abs(array - reference)[finite].max()) if finite.any() else 0.0,
                identical=bool(np.array_equal(array[finite], reference[finite])),
                prototype_loops=loops if loops is not None else "",
                integrated_loops=stats.get(variant, {}).get("loops", ""),
            ))
            print(rows[-1], flush=True)
        np.savez_compressed(folder / "qes-integrated.npz", stats=json.dumps(stats), **arrays)
    write_csv(args.reference / "integrated-parity.csv", rows)
    worst = max(row["max_abs"] for row in rows)
    print(f"Largest difference from the prototype: {worst:.3g} m/s; "
          f"{sum(row['identical'] for row in rows)}/{len(rows)} fields identical", flush=True)


# ---------------------------------------------------------------- dtcc-sim samples


def sim_samples(folder, case, lay):
    """Sample every mesh level of one case once, caching the planes beside sim.npz."""
    meshes = {}
    sources = sorted(folder.glob("m*/sim.npz"))
    baseline = ROOT / "output" / "sim.npz"
    if folder.name == "demo-270" and not (folder / "m12.5").exists() and baseline.is_file():
        sources.append(baseline)
    for source in sources:
        with np.load(source, allow_pickle=False) as volume:
            if str(volume["case_id"]) != case_id(case):
                print(f"Skipping {source}: different case", flush=True)
                continue
            size = float(volume["mesh_max_size"]) if "mesh_max_size" in volume else 12.5
            label = rc.mesh_label(size)
            cache = source.with_name(f"samples-{label}.npz") if source != baseline else folder / "samples-m12.5.npz"
            identity = f"{case_id(case)}:{grid_hash(lay)}:{source.stat().st_size}"
            if cache.is_file():
                with np.load(cache, allow_pickle=False) as old:
                    if str(old["identity"]) == identity:
                        meshes[size] = dict(old)
                        continue
            print("Sampling", source, flush=True)
            ground = case["domain"][2]
            data = dict(plane=sample_sim(volume, lay["x"], lay["y"], lay["heights"], ground, 3))
            if lay["street"]:
                data["profile"] = sample_sim(
                    volume, np.array([PROFILE_X]), np.array(PROFILE_Y), PROFILE_HEIGHTS, ground, 3
                )[:, :, 0]
        np.savez_compressed(cache, identity=identity, **data)
        meshes[size] = data
    return dict(sorted(meshes.items(), reverse=True))  # coarse first


# ---------------------------------------------------------------- scoring


def mirror(field):
    """Reflect a street field about the block centre line, flipping v."""
    out = field[:, ::-1].copy()
    out[..., 1] *= -1
    return out


def score(q, s, keep, moving, tangent, normal):
    """Direction-first agreement of q with reference s at one height and region."""
    qh, sh = q[..., :2], s[..., :2]
    rotation = (direction_from(qh) - direction_from(sh) + 180.0) % 360.0 - 180.0
    angles = np.abs(rotation[moving])
    row = dict(n=int(keep.sum()), n_moving=int(moving.sum()))
    if angles.size >= MINIMUM_POINTS:
        row.update(
            median_deg=float(np.median(angles)),
            p90_deg=float(np.percentile(angles, 90)),
            reversed_pct=float(100 * np.mean(angles > 90)),
            speed_ratio=float(np.median(np.linalg.norm(qh[moving], axis=1) / np.linalg.norm(sh[moving], axis=1))),
        )
    for name, (axis, limit) in dict(
        along=(tangent, COMPONENT), cross=(normal, COMPONENT), w=(None, VERTICAL)
    ).items():
        a = q[..., 2] if axis is None else qh @ axis
        b = s[..., 2] if axis is None else sh @ axis
        use = keep & (np.abs(b) >= limit)
        row[f"{name}_n"] = int(use.sum())
        if use.sum() >= MINIMUM_POINTS:
            row[f"{name}_agree_pct"] = float(100 * np.mean(np.sign(a[use]) == np.sign(b[use])))
            row[f"{name}_qes_mean"] = float(a[use].mean())
            row[f"{name}_sim_mean"] = float(b[use].mean())
    return row


def compare(fields, reference, lay):
    """Score every field against one reference on the points all of them share."""
    rows = []
    for h, height in enumerate(lay["heights"]):
        finite = np.isfinite(reference[h]).all(-1)
        fast = np.linalg.norm(reference[h][..., :2], axis=-1) >= CALM
        for field in fields.values():
            finite &= np.isfinite(field[h]).all(-1)
            fast &= np.linalg.norm(np.nan_to_num(field[h][..., :2]), axis=-1) >= CALM
        for region, mask in lay["regions"].items():
            keep = finite & mask
            for name, field in fields.items():
                row = score(field[h], reference[h], keep, keep & fast, lay["tangent"], lay["normal"])
                rows.append(dict(model=name, region=region, height_m=float(height), **row))
    return rows


def profile_table(name, mesh, model, profile):
    """Street-frame columns at the gap centre: along is northward, cross eastward."""
    return [
        dict(case=name, mesh=mesh, model=model, x=PROFILE_X, y=yv, z=z,
             along=profile[k, j, 1], cross=profile[k, j, 0], w=profile[k, j, 2])
        for j, yv in enumerate(PROFILE_Y)
        for k, z in enumerate(PROFILE_HEIGHTS)
    ]


def reversal_heights(profile_rows):
    """Lowest height where the cross-street flow changes sign from its near-ground sign."""
    rows = []
    columns = {}
    for r in profile_rows:
        columns.setdefault((r["case"], r["mesh"], r["model"], r["y"]), []).append((r["z"], r["cross"]))
    for (name, mesh, model, y), values in columns.items():
        z, cross = (np.array(v, float) for v in zip(*sorted(values)))
        valid = np.isfinite(cross)
        z, cross = z[valid], cross[valid]
        found = np.nan
        if len(cross) and cross[0] != 0:
            flips = np.flatnonzero(np.sign(cross[1:]) == -np.sign(cross[0]))
            if flips.size:
                k = flips[0]
                # Linear zero crossing between the last same-sign and first opposite-sign point.
                found = z[k] + (z[k + 1] - z[k]) * cross[k] / (cross[k] - cross[k + 1])
        rows.append(dict(case=name, mesh=mesh, model=model, x=PROFILE_X, y=y, ground_sign=np.sign(cross[0]) if len(cross) else np.nan,
                         reversal_m=found, reversal_over_H=found / rc.STREET_HEIGHT))
    return rows


def usable(check):
    ok = check.get("median_deg", np.inf) <= MESH_DIRECTION
    if check.get("along_n", 0) >= MINIMUM_POINTS:
        ok &= check.get("along_agree_pct", 0) >= MESH_SIGN
    return bool(ok)


def noise(checks, metric):
    """How far dtcc-sim itself moves a metric between meshes or under mirroring."""
    values = []
    for check in checks:
        if metric in ("median_deg", "p90_deg") and metric in check:
            values.append(check[metric])
        elif metric == "reversed_pct" and "reversed_pct" in check:
            values.append(check["reversed_pct"])
        elif metric.endswith("_agree_pct") and metric in check:
            values.append(100 - check[metric])
    return max(values) if values else np.nan


def analyse(args):
    floor = getattr(args, "minimum_effect", MINIMUM_EFFECT)
    qes_file = getattr(args, "qes_file", "qes.npz")  # the variants' planes in each case folder
    pairs = getattr(args, "pairs", PAIRS)
    base = json.loads((ROOT / "output" / "case.json").read_text())
    out = args.reference
    destination = getattr(args, "output", None) or out
    reference_rows, score_rows, verdict_rows, profile_rows = [], [], [], []
    streets = {}
    for name, case in cases(base).items():
        folder = out / name
        if not folder.is_dir():
            continue
        lay = layout(case)
        meshes = sim_samples(folder, case, lay)
        if not meshes:
            print("No dtcc-sim result for", name, flush=True)
            continue
        if lay["street"]:
            streets[case["angle"]] = (meshes, lay)
        sizes = list(meshes)
        checks = {}
        # Mesh sensitivity: the coarser dtcc-sim field scored against the finer one.
        for coarse, fine in zip(sizes, sizes[1:]):
            label = f"{rc.mesh_label(coarse)} vs {rc.mesh_label(fine)}"
            for row in compare({label: meshes[coarse]["plane"]}, meshes[fine]["plane"], lay):
                row.update(case=name, check="mesh", usable=usable(row), role=role(case, row["region"]))
                checks.setdefault((row["region"], row["height_m"]), []).append(row)
                reference_rows.append(row)
        qes_path = folder / qes_file
        if not qes_path.is_file():
            print("No QES variants for", name, flush=True)
            continue
        with np.load(qes_path, allow_pickle=False) as data:
            if json.loads(str(data["identity"]))["case_id"] != case_id(case):
                raise ValueError(f"{qes_path} came from a different case")
            planes = {k[6:]: data[k] for k in data.files if k.startswith("plane_")}
            profiles = {k[8:]: data[k] for k in data.files if k.startswith("profile_")}
        deltas = {}
        for size, sim in meshes.items():
            for row in compare(planes, sim["plane"], lay):
                row.update(case=name, mesh=rc.mesh_label(size), role=role(case, row["region"]))
                score_rows.append(row)
                deltas[(size, row["model"], row["region"], row["height_m"])] = row
            if "profile" in sim:
                profile_rows += profile_table(name, rc.mesh_label(size), "dtcc-sim", sim["profile"])
        for model, profile in profiles.items():
            profile_rows += profile_table(name, "", model, profile)
        for candidate, baseline in pairs:
            for region in lay["regions"]:
                for height in lay["heights"].tolist():
                    for metric, better in METRICS.items():
                        values = []
                        for size in sizes:
                            a = deltas.get((size, candidate, region, height), {})
                            b = deltas.get((size, baseline, region, height), {})
                            values.append(better * (a.get(metric, np.nan) - b.get(metric, np.nan)))
                        own = checks.get((region, height), [])
                        level = noise(own, metric)
                        ok = bool(own) and all(c["usable"] for c in own)
                        finest = values[-1]
                        robust = (
                            ok
                            and len(values) > 1
                            and np.all(np.isfinite(values))
                            and len(set(np.sign(values))) == 1
                            and abs(finest) > level
                            and abs(finest) >= floor
                        )
                        verdict_rows.append(
                            dict(case=name, candidate=candidate, baseline=baseline, region=region,
                                 role=role(case, region), height_m=height, metric=metric,
                                 gain_coarse=values[0], gain_finest=finest, reference_noise=level,
                                 reference_usable=ok, robust=robust,
                                 outcome=("better" if finest > 0 else "worse") if robust else "unresolved")
                        )
    # Mirror check: +θ against the reflected −θ at each shared mesh size.
    for angle, (meshes, lay) in streets.items():
        if angle <= 0 or -angle not in streets:
            continue
        other = streets[-angle][0]
        np.testing.assert_allclose(lay["y"] + lay["y"][::-1], 2 * rc.STREET_CENTRE_Y)
        for size in set(meshes) & set(other):
            label = f"{rc.case_name('street', -angle)} mirrored"
            for row in compare({label: mirror(other[size]["plane"])}, meshes[size]["plane"], lay):
                row.update(case=rc.case_name("street", angle), check="mirror", mesh=rc.mesh_label(size),
                           usable=row.get("median_deg", np.inf) <= MIRROR_DIRECTION)
                reference_rows.append(row)
    destination.mkdir(parents=True, exist_ok=True)
    for filename, rows in (
        ("reference-checks.csv", reference_rows),
        ("scores.csv", score_rows),
        ("verdicts.csv", verdict_rows),
        ("profiles.csv", profile_rows),
        ("reversal.csv", reversal_heights(profile_rows) if profile_rows else []),
    ):
        if rows:
            write_csv(destination / filename, rows)
    summarise(destination, reference_rows, verdict_rows, pairs)


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def summarise(out, reference_rows, verdict_rows, pairs=PAIRS):
    lines = ["# dtcc-sim reference check", ""]
    mesh = [r for r in reference_rows if r["check"] == "mesh"]
    if mesh:
        lines += ["## Is dtcc-sim stable enough to judge direction?", "",
                  "| Case | Region | Height | Median Δ° | Along sign agree % | Usable |",
                  "|---|---|---:|---:|---:|---|"]
        for r in mesh:
            if r["region"] in ("all", "gaps", "gap", "core", "south_end", "north_end"):
                lines.append(
                    f"| {r['case']} | {r['region']} | {r['height_m']:g} | {r.get('median_deg', np.nan):.1f} | "
                    f"{r.get('along_agree_pct', np.nan):.0f} | {'yes' if r['usable'] else 'no'} |"
                )
        lines.append("")
    if verdict_rows:
        lines += ["## Robust changes per pair", "",
                  "Counted over usable region–height–metric cells. Robust: same sign on every mesh, larger "
                  "than dtcc-sim's own mesh change and at least the minimum effect.", "",
                  "| Candidate | Baseline | Better | Worse | Unresolved |", "|---|---|---:|---:|---:|"]
        for candidate, baseline in pairs:
            rows = [r for r in verdict_rows if (r["candidate"], r["baseline"]) == (candidate, baseline)]
            count = {o: sum(r["outcome"] == o for r in rows) for o in ("better", "worse", "unresolved")}
            lines.append(f"| {candidate} | {baseline} | {count['better']} | {count['worse']} | {count['unresolved']} |")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", choices=("qes", "analyse", "integrated"))
    parser.add_argument("--reference", type=Path, default=REFERENCE)
    parser.add_argument("--only", nargs="+", help="Case names, e.g. street+30 demo-225")
    parser.add_argument("--extension", type=Path, help="Reuse an experimental build")
    parser.add_argument(
        "--production-only", action="store_true", help="Run only the control with the installed build (smoke test)"
    )
    parser.add_argument(
        "--minimum-effect", type=float, default=MINIMUM_EFFECT,
        help="Smallest robust difference in degrees or pp (phase 0 used 0)",
    )
    parser.add_argument("--validation-dir", type=Path, default=ROOT.parent / "validation")
    args = parser.parse_args()
    args.reference = args.reference.resolve()
    sys.path.insert(0, str(args.validation_dir.resolve()))
    if args.task == "qes":
        run_qes(args)
    elif args.task == "integrated":
        run_integrated(args)
    else:
        analyse(args)


if __name__ == "__main__":
    main()
