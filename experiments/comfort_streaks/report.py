"""Generate tables, exact counts and figures from the ten frozen comfort captures."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import ScalarFormatter
import numpy as np

if __package__:
    from .metrics import compare, load
else:
    from metrics import compare, load


def figures(captures, output):
    labels = ["unassessed", "frequent sitting", "occasional sitting", "standing", "walking", "uncomfortable"]
    colors = ["#bdbdbd", "#3288bd", "#abdda4", "#ffffbf", "#fdae61", "#d53e4f"]
    cmap = ListedColormap(colors)
    fig, axes = plt.subplots(2, 2, figsize=(9, 9), layout="constrained", sharex=True, sharey=True)
    for i, c in enumerate((0., .072)):
        for j, h in enumerate((1, 2)):
            _, a = load(captures / f"c{c:g}-r{h}")
            extent = (a["x"][0]-h/2, a["x"][-1]+h/2, a["y"][0]-h/2, a["y"][-1]+h/2)
            ax = axes[i, j]
            ax.imshow(a["comfort"], origin="lower", extent=extent, cmap=cmap,
                      norm=BoundaryNorm(np.arange(-1.5, 5.5), cmap.N), interpolation="nearest")
            ax.set_title(f"c = {c:g}, {h} m grid")
            ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=True))
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=True))
    fig.supxlabel("Easting (EPSG:3006, m)")
    fig.supylabel("Northing (EPSG:3006, m)")
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(colors, labels)], loc="outside lower center", ncol=3)
    fig.savefig(output / "comfort.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), layout="constrained", sharex=True, sharey=True)
    for i, c in enumerate((0., .072)):
        _, a = load(captures / f"c{c:g}-r1")
        for j, d in enumerate((247.5, 270., 180.)):
            k = list(a["directions"]).index(d)
            sigma = np.where(a["valid"][k] & a["stress_valid"][k], a["sigma"][k], np.nan)
            x, y = a["x"][120:250], a["y"][120:250]
            im = axes[i,j].imshow(sigma[120:250, 120:250], origin="lower", interpolation="nearest", vmin=0,
                                  vmax=1.5, extent=(x[0]-.5,x[-1]+.5,y[0]-.5,y[-1]+.5))
            axes[i,j].set_title(f"c = {c:g}, wind from {d:g}°")
    fig.supxlabel("Easting (EPSG:3006, m)")
    fig.supylabel("Northing (EPSG:3006, m)")
    fig.colorbar(im, ax=axes, shrink=.7, label="Streamwise standard deviation (m/s)", extend="max")
    fig.savefig(output / "sigma_zoom.png", dpi=160)
    plt.close(fig)


def main(captures, output):
    output.mkdir(parents=True, exist_ok=True)
    baseline = [captures / f"c0-r{h}" for h in (1, 2)]
    records, captures_used = [], []
    for c in (0., .036, .072, .144, .2):
        metrics = compare(baseline, [captures / f"c{c:g}-r{h}" for h in (1, 2)])
        records.append(metrics)
        for h in (1, 2):
            folder = captures / f"c{c:g}-r{h}"
            meta = json.loads((folder / "capture.json").read_text())
            row = {key: meta[key] for key in ("resolution", "wake_blend", "native_sha256", "input_hashes",
                                              "omp_num_threads", "platform", "planes_sha256")}
            row["runs"] = [dict(direction=r["direction"], effective_blend=r["model"]["wake_blend"],
                                effective_wake=r["model"]["wake_flag"], **r["diagnostics"]) for r in meta["directions"]]
            if h == 1:
                row["buffered_planes_sha256"] = json.loads((folder / "edges.json").read_text())["planes_sha256"]
            captures_used.append(row)
    (output / "capture_provenance.json").write_text(json.dumps(captures_used, indent=2) + "\n")
    (output / "metrics.json").write_text(json.dumps(records, indent=2) + "\n")
    figures(captures, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--captures", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.captures, args.out)
