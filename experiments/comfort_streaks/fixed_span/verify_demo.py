"""Measure narrow class warnings in a paired Lawson demo export and render both maps."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
from scipy.ndimage import distance_transform_edt, find_objects, label, median_filter, minimum_filter


def narrow_warnings(classes, threshold, interior, spacing):
    # A warning ridge is locally narrower than its 5 x 5 neighbourhood.
    warn = classes >= threshold
    ridge = interior & warn & (median_filter(warn.astype(np.uint8), size=5) == 0)
    clusters, _ = label(ridge, structure=np.ones((3, 3)))
    span_cells = max((max(axis.stop - axis.start for axis in box)
                      for box in find_objects(clusters)), default=0)
    return dict(cells=int(ridge.sum()), max_axis_span_m=span_cells * spacing)


def verify(folder):
    context = json.loads((folder / "context.json").read_text())
    step = context["provenance"]["processing_steps"][-1]
    local = step["local_reference"]
    if (step["assessment"]["gem"]["horizontal_gradient"], local["gem"]["horizontal_gradient"]) != ("fixed_8m", "local"):
        raise ValueError("This check requires the paired fixed-span Lawson product")
    dirs, reference_dirs = step["directions"], local["directions"]
    expected = list(np.arange(0., 360., 22.5))
    for group in (dirs, reference_dirs):
        if [r["direction"] for r in group] != expected or not all(r["diagnostics"]["converged"] for r in group):
            raise ValueError("Expected a converged solve for each of the 16 wind directions")
    if any(a["diagnostics"] != b["diagnostics"] for a, b in zip(dirs, reference_dirs)):
        raise ValueError("The two mean-flow solutions have different diagnostics")

    features = json.loads((folder / "comfort.geojson").read_text())["features"]
    xy = np.array([f["geometry"]["coordinates"][:2] for f in features])
    x, y = [np.unique(v) for v in xy.T]
    order = np.lexsort((xy[:, 0], xy[:, 1]))
    xx, yy = np.meshgrid(x, y)
    np.testing.assert_array_equal(xy[order], np.column_stack((xx.ravel(), yy.ravel())))
    spacing = float(context["request"]["parameters"]["resolution"])
    for axis in (x, y):
        np.testing.assert_allclose(np.diff(axis), spacing, rtol=0, atol=1e-8)

    def field(name):
        return np.array([f["properties"][name] for f in features])[order].reshape(xx.shape)

    old, fixed, review = [field(key) for key in ("comfort_local", "comfort", "standing_review")]
    common = (old >= 0) & (fixed >= 0)
    np.testing.assert_array_equal(review > 0, (old >= 3) | (fixed >= 3))
    np.testing.assert_array_equal(review == 0, common & (old < 3) & (fixed < 3))
    np.testing.assert_array_equal(review == 2, (old >= 3) & (fixed >= 3))
    # This export-only mask uses distance to an unassessed cell or the crop boundary.
    distance = distance_transform_edt(np.pad(common, 1), sampling=spacing)[1:-1, 1:-1]
    interior = (distance >= 10) & minimum_filter(common.astype(np.uint8), size=5, mode="constant").astype(bool)
    row = dict(assessed_both=int(common.sum()), assessment_mask_changes=int(np.sum((old >= 0) != (fixed >= 0))),
               valid_weather_hours=step["weather"]["valid_hours"], converged_directions_per_estimator=len(dirs),
               interior_cells=int(interior.sum()), grid_spacing_m=spacing,
               local_standing_warnings=int((old >= 3).sum()), fixed_standing_warnings=int((fixed >= 3).sum()),
               local_only=int(((old >= 3) & (fixed < 3) & common).sum()),
               fixed_only=int(((old < 3) & (fixed >= 3) & common).sum()),
               both_warn=int((review == 2).sum()))
    row["narrow_warnings"] = {
        use: {name: narrow_warnings(values, threshold, interior, spacing)
              for name, values in (("local", old), ("fixed", fixed))}
        for threshold, use in enumerate(["frequent_sitting", "occasional_sitting", "standing", "walking"], 1)}
    (folder / "streak_check.json").write_text(json.dumps(row, indent=2) + "\n")

    colors = ["#bdbdbd", "#3288bd", "#abdda4", "#ffffbf", "#fdae61", "#d53e4f"]
    names = ["Unassessed", "Frequent sitting", "Occasional sitting", "Standing", "Walking", "Uncomfortable"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=.08, right=.99, top=.91, bottom=.23, wspace=.08)
    for ax, values, title in zip(axes, (old, fixed), ("Local gradient", "8 m horizontal span")):
        ax.imshow(values, cmap=ListedColormap(colors), vmin=-1.5, vmax=4.5, origin="lower",
                  interpolation="nearest", extent=(0, len(x)*spacing, 0, len(y)*spacing))
        ax.set_title(title)
        ax.set_xlabel("Easting from study boundary (m)")
    axes[0].set_ylabel("Northing from study boundary (m)")
    fig.legend(handles=[Patch(color=c, label=n) for c, n in zip(colors, names)], loc="lower center", ncols=3)
    fig.savefig(folder / "comfort_comparison.png", dpi=160)
    plt.close(fig)
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Directory containing context.json and comfort.geojson")
    print(json.dumps(verify(parser.parse_args().folder), indent=2))
