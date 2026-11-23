"""Show where the fitted Lawson comfort class exceeds a proposed use on aligned 1 m and 2 m grids."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from metrics import load

USES = [(1, "Frequent sitting"), (2, "Occasional sitting"), (3, "Standing"), (4, "Walking")]
LABELS = ["Neither assessed", "One assessed, fits", "One assessed, exceeds",
          "Both fit", "1 m exceeds", "2 m exceeds", "Both exceed"]
COLORS = ["#cacaca", "#eef1f0", "#8d609f", "#cce6dc", "#f1bd52", "#3380ac", "#ad392f"]


def aligned_pair(root, coefficient):
    captures = [load(root / f"c{coefficient:g}-r{spacing}") for spacing in (1, 2)]
    (fm, fine), (cm, coarse) = captures
    if (fm["wake_blend"], cm["wake_blend"], fm["resolution"], cm["resolution"]) != (coefficient, coefficient, 1, 2):
        raise ValueError("Unexpected treatment or spacing")
    if fm["input_hashes"] != cm["input_hashes"] or fm["native_sha256"] != cm["native_sha256"]:
        raise ValueError("The two grids use different inputs or builds")
    for axis in ("x", "y"):
        x, y = fine[axis], coarse[axis]
        if not (np.all(np.diff(x) == 1) and np.all(np.diff(y) == 2)
                and np.array_equal(x[::2], y - .5) and np.array_equal(x[1::2], y + .5)):
            raise ValueError(f"Cell boundaries differ along {axis}")
    for plane in (fine, coarse):
        if not np.array_equal(plane["assessed"], plane["comfort"] >= 0):
            raise ValueError("Published classes and assessment mask disagree")
    return fine, np.repeat(np.repeat(coarse["comfort"], 2, axis=0), 2, axis=1)


def decisions(fine, coarse, threshold):
    valid_f, valid_c = fine >= 0, coarse >= 0
    single, both = valid_f ^ valid_c, valid_f & valid_c
    f, c = fine >= threshold, coarse >= threshold
    result = np.zeros(fine.shape, dtype=np.int8)
    result[single] = 1 + (f | c)[single].astype(np.int8)
    result[both] = 3 + f[both].astype(np.int8) + 2 * c[both].astype(np.int8)
    return result


def render(root, output):
    fine, coarse = aligned_pair(root, 0.)
    fig, axes = plt.subplots(2, 2, figsize=(9, 9.5), layout="constrained", sharex=True, sharey=True)
    x, y = fine["x"], fine["y"]
    extent = (0, x[-1]-x[0]+1, 0, y[-1]-y[0]+1)
    print("Use," + ",".join(LABELS))
    for ax, (threshold, label) in zip(axes.flat, USES):
        screen = decisions(fine["comfort"], coarse, threshold)
        counts = np.bincount(screen.ravel(), minlength=len(LABELS))
        print(label + "," + ",".join(map(str, counts)))
        ax.imshow(screen, origin="lower", extent=extent, interpolation="nearest",
                  cmap=ListedColormap(COLORS), vmin=-.5, vmax=6.5)
        ax.set_title(label)
    for ax in axes[-1]:
        ax.set_xlabel(f"Easting from {x[0]-.5:.0f} m (EPSG:3006)")
    fig.supylabel(f"Northing from {y[0]-.5:.0f} m (EPSG:3006)")
    fig.suptitle("Worst-season comfort for the proposed use")
    fig.legend(handles=[Patch(color=color, label=label) for color, label in zip(COLORS, LABELS)],
               loc="outside lower center", ncols=4)
    fig.savefig(output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--captures", type=Path, default=Path(__file__).parent / "final-captures")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    render(args.captures, args.out)
