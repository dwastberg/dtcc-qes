"""Evaluate the four prespecified comfort gates on paired offline captures."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter, minimum_filter

DIRECTIONS = np.arange(0., 360., 22.5).tolist()
NAMES = {1: "fluid", 3: "upwind cavity", 4: "cavity", 5: "far wake", 6: "canyon", 7: "cut cell",
         8: "terrain cut cell", 9: "sidewall", 10: "rooftop"}


def ridge_share(sigma, valid, centres):
    valid = valid & np.isfinite(sigma)
    complete = minimum_filter(valid.astype(np.uint8), size=5, mode="constant", cval=0).astype(bool)
    region = complete & centres
    # Values outside valid cannot contribute to an eligible centre's median.
    median = median_filter(np.where(valid, sigma, 0.), size=5)
    return int(((sigma - median > .5) & region).sum()), int(region.sum())


def original_ridge(sigma, valid):
    region = valid & np.isfinite(sigma)
    # The investigation's ridge count zero-filled missing neighbours and
    # divided by all 62,500 map cells, including buildings.
    filled = np.where(region, sigma, 0.)
    return int(((sigma - median_filter(filled, size=5) > .5) & region).sum()), int(region.size)


def step_pairs(speed, flags, frozen_flags, fluid):
    wakes = np.isin(frozen_flags, (4, 5))
    attribution = Counter()
    events = eligible = frozen_events = frozen_eligible = 0
    for ax in (0, 1):
        a = (slice(None, -1), slice(None)) if ax == 0 else (slice(None), slice(None, -1))
        b = (slice(1, None), slice(None)) if ax == 0 else (slice(None), slice(1, None))
        pairs = fluid[a] & fluid[b]
        subset = pairs & (wakes[a] | wakes[b])
        jumps = (np.abs(speed[a] - speed[b]) > 1.) & pairs
        events += int(jumps.sum())
        eligible += int(pairs.sum())
        frozen_events += int((subset & jumps).sum())
        frozen_eligible += int(subset.sum())
        if jumps.any():
            codes, counts = np.unique(np.sort(np.stack((flags[a][jumps], flags[b][jumps]), axis=1), axis=1),
                                      axis=0, return_counts=True)
            for (p, q), count in zip(codes, counts):
                key = " | ".join(sorted((NAMES.get(p, str(p)), NAMES.get(q, str(q)))))
                attribution[key] += int(count)
    return dict(all=(events, eligible), frozen=(frozen_events, frozen_eligible), attribution=dict(attribution))


def ratio(pair):
    return pair[0] / pair[1] if pair[1] else None


def reduction(base, candidate):
    if not base[0] or not base[1] or not candidate[1]:
        return None
    return 1 - ratio(candidate) / ratio(base)


def check_capture(meta):
    if meta["schema"] != 1 or [r["direction"] for r in meta["directions"]] != DIRECTIONS:
        raise ValueError("Invalid capture schema or direction order")
    for run in meta["directions"]:
        if not run["diagnostics"]["converged"]:
            raise ValueError("A directional run did not converge")
        model = run["model"]
        if (model["wake_blend"] != meta["wake_blend"] or model["parameterizations"]["wake_blend"] != meta["wake_blend"]
                or model["wake_flag"] != 2):
            raise ValueError("Effective settings differ from the requested model")
    return meta


def load(folder):
    meta = check_capture(json.loads((folder / "capture.json").read_text()))
    path = folder / "planes.npz"
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta["planes_sha256"]:
        raise ValueError(f"Capture archive hash mismatch at {path}")
    with np.load(path) as archive:
        arrays = dict(archive)
    if not np.array_equal(arrays["directions"], DIRECTIONS):
        raise ValueError("Plane direction order mismatch")
    return meta, arrays


def buffered_edges(folder, capture_meta, assessment):
    meta = json.loads((folder / "edges.json").read_text())
    path = folder / "edges.npz"
    for key in ("wake_blend", "native_sha256", "input_hashes"):
        if meta[key] != capture_meta[key]:
            raise ValueError(f"Buffered field has different {key}")
    expected = [r for r in capture_meta["directions"] if r["direction"] in (247.5, 270.)]
    for actual, run in zip(meta["directions"], expected, strict=True):
        for key in ("direction", "solver", "model", "diagnostics"):
            if actual[key] != run[key]:
                raise ValueError(f"Buffered field has different {key}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta["planes_sha256"]:
        raise ValueError("Buffered field hash mismatch")
    with np.load(path) as archive:
        edge = dict(archive)
    if not np.array_equal(edge["directions"], [247.5, 270.]):
        raise ValueError("Incorrect buffered field directions")
    ix, iy = (np.searchsorted(edge[key], assessment[key]) for key in ("x", "y"))
    crop = np.ix_(iy, ix)
    if not (np.array_equal(edge["x"][ix], assessment["x"]) and np.array_equal(edge["y"][iy], assessment["y"])):
        raise ValueError("Buffered field coordinates differ from assessment")
    for k, d in enumerate(edge["directions"]):
        i = DIRECTIONS.index(d)
        if not np.array_equal(edge["flags"][k][crop], assessment["flags"][i]):
            raise ValueError("Different buffered/cropped flags")
        valid = assessment["valid"][i]
        # Full-domain hypot follows the investigation on native float32 vectors.
        if not np.allclose(edge["horizontal_speed"][k][crop][valid], assessment["horizontal_speed"][i][valid],
                           rtol=2e-7, atol=0.):
            raise ValueError("Different buffered/cropped horizontal speeds")
    return edge


def check_aligned(base, candidate):
    for key in ("x", "y", "directions", "footprint_distance", "assessed", "valid", "stress_valid"):
        if not np.array_equal(base[key], candidate[key]):
            raise ValueError(f"Different {key} geometry/validity or grid")
    for label in ("flags", "mean_only"):
        fn = (lambda x: np.isin(x, (0, 2))) if label == "flags" else (lambda x: np.asarray(x) >= 0)
        if not np.array_equal(fn(base[label]), fn(candidate[label])):
            raise ValueError(f"Different {label} validity")


def controls(meta):
    """Direction-dependent model and solver settings, with the treatment removed."""
    rows = []
    for run in meta["directions"]:
        model = dict(run["model"])
        model.pop("wake_blend")
        nested = dict(model.pop("parameterizations"))
        nested.pop("wake_blend")
        rows.append((run["direction"], run["solver"], model, nested))
    return rows


def pass_at_least(value, target):
    return None if value is None else value >= target


def compare(base_paths, candidate_paths):
    bases, candidates = [load(p) for p in base_paths], [load(p) for p in candidate_paths]
    blend = candidates[0][0]["wake_blend"]
    hashes = bases[0][0]["input_hashes"]
    for h, ((bm, base), (cm, cand)) in enumerate(zip(bases, candidates), 1):
        if (bm["resolution"], cm["resolution"], bm["wake_blend"], cm["wake_blend"]) != (h, h, 0., blend):
            raise ValueError("Expected baseline and candidate each in 1 m, 2 m order")
        for key in ("args", "domain", "native_sha256", "omp_num_threads"):
            if bm[key] != cm[key]:
                raise ValueError(f"Different {key} within same resolution")
        if bm["input_hashes"] != hashes or cm["input_hashes"] != hashes or controls(bm) != controls(cm):
            raise ValueError("Different frozen inputs or effective solver/model settings")
        check_aligned(base, cand)
    b, c = bases[0][1], candidates[0][1]
    be = buffered_edges(base_paths[0], bases[0][0], b)
    ce = buffered_edges(candidate_paths[0], candidates[0][0], c)
    for key in ("x", "y", "directions"):
        if not np.array_equal(be[key], ce[key]):
            raise ValueError(f"Different buffered {key}")
    if not np.array_equal(np.isin(be["flags"], (0, 2)), np.isin(ce["flags"], (0, 2))):
        raise ValueError("Different buffered occupancy")
    step, ridges = {}, {}
    for k, direction in enumerate(DIRECTIONS):
        fluid = b["valid"][k] & c["valid"][k] & ~np.isin(b["flags"][k], (0, 2))
        for a in (b, c):
            fluid &= np.isfinite(a["horizontal_speed"][k])
        if direction in (247.5, 270.):
            crop = [step_pairs(a["horizontal_speed"][k], a["flags"][k], b["flags"][k], fluid) for a in (b, c)]
            i = [247.5, 270.].index(direction)
            full_fluid = ~np.isin(be["flags"][i], (0, 2))
            for a in (be, ce):
                full_fluid &= np.isfinite(a["horizontal_speed"][i])
            old, new = [step_pairs(a["horizontal_speed"][i], a["flags"][i], be["flags"][i], full_fluid) for a in (be, ce)]
            value = reduction(old["frozen"], new["frozen"])
            step[direction] = dict(baseline=old, candidate=new, reduction=value, assessment_crop=crop,
                                   meets=None if value is None else value >= .8 and new["all"][0] <= old["all"][0])
        valid = fluid & b["stress_valid"][k] & c["stress_valid"][k] & np.isfinite(b["sigma"][k]) & np.isfinite(c["sigma"][k])
        centres = b["assessed"] & (b["footprint_distance"] >= 10.)
        old, new = [ridge_share(a["sigma"][k], valid, centres) for a in (b, c)]
        value = reduction(old, new)
        ridges[direction] = dict(baseline=old, candidate=new, reduction=value,
                                 original_full_plane=[original_ridge(a["sigma"][k], valid) for a in (b, c)],
                                 meets=pass_at_least(value, .5) if direction in (247.5, 270.) else None)

    def walking(captures):
        return [(int(((a["comfort"] >= 3) & a["assessed"]).sum()), int(a["assessed"].sum())) for _, a in captures]
    old, new = walking(bases), walking(candidates)
    def gap(p):
        return abs(ratio(p[0]) - ratio(p[1])) if all(n for _, n in p) else None
    old_gap, new_gap = gap(old), gap(new)
    assessed = b["assessed"] & (b["mean_only"] >= 0) & (c["mean_only"] >= 0)
    change = (int(((b["mean_only"] != c["mean_only"]) & assessed).sum()), int(assessed.sum()))
    metrics = dict(S1=step, S2=dict(baseline=old, candidate=new, baseline_gap=old_gap, candidate_gap=new_gap,
                                    meets=None if old_gap is None or new_gap is None else new_gap <= old_gap / 2),
                   S3=ridges, S4=dict(changed=change, meets=ratio(change) <= .1 if change[1] else None))
    gates = {}
    if blend == .072:
        for gate, statuses in dict(S1=[v["meets"] for v in step.values()], S2=[metrics["S2"]["meets"]],
                                   S3=[ridges[d]["meets"] for d in (247.5, 270.)], S4=[metrics["S4"]["meets"]]).items():
            gates[gate] = "FAIL" if False in statuses else "INCONCLUSIVE" if None in statuses else "PASS"
    else:
        for row in (*step.values(), *ridges.values(), metrics["S2"], metrics["S4"]):
            row.pop("meets")
    return dict(wake_blend=blend, gates=gates, metrics=metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, nargs=2, required=True)
    parser.add_argument("--candidate", type=Path, nargs=2, required=True)
    args = parser.parse_args()
    print(json.dumps(compare(args.baseline, args.candidate), indent=2))
