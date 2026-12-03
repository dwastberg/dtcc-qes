"""Figures for the AIJ validation (static PNG, light surface).

Colour follows the job: speed ratios use one blue ramp (light = slow), signed
changes a blue-red diverging ramp with a grey midpoint, and series the first
categorical slots in fixed order.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

from .conventions import flow_vector  # noqa: E402

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
GRID = "#e4e3df"
BUILDING = "#d9d8d3"
MISSING = "#9a9994"
SERIES = ("#2a78d6", "#eb6834", "#1baf7a")  # categorical slots 1-3
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "blue", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"])
DIVERGING = LinearSegmentedColormap.from_list(
    "blue_red", ["#184f95", "#3987e5", "#9ec5f4", "#f0efec", "#f4a3a2", "#e34948", "#a32727"])


def _style(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MISSING)
    ax.tick_params(colors=INK_SECONDARY, labelsize=8)
    ax.xaxis.label.set_color(INK_SECONDARY)
    ax.yaxis.label.set_color(INK_SECONDARY)


def _figure(nrows, ncols, size):
    fig, axes = plt.subplots(nrows, ncols, figsize=size, squeeze=False, facecolor=SURFACE)
    return fig, axes


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, facecolor=SURFACE, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)


def _map_axes(ax, polygons, extent):
    ax.add_collection(PolyCollection([np.asarray(p.exterior.coords)[:, :2] for p in polygons],
                                     facecolor=BUILDING, edgecolor="none", zorder=1))
    ax.set_xlim(extent[0], extent[2])
    ax.set_ylim(extent[1], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color(GRID)
    ax.set_facecolor(SURFACE)


def _arrow(ax, direction, extent):
    flow = flow_vector(direction)
    width, height = extent[2] - extent[0], extent[3] - extent[1]
    centre = np.array([extent[0] + 0.12 * width, extent[3] - 0.12 * height])
    length = 0.16 * min(width, height)
    ax.annotate("", centre + 0.5 * length * flow, centre - 0.5 * length * flow,
                arrowprops=dict(arrowstyle="-|>", color=INK_SECONDARY, lw=1.5), zorder=4)


def plot_maps(xy, values, directions, titles, polygons, path, *, suptitle, label,
              diverging=False, extent=None, ncols=4, mask=None):
    """One map per direction: buildings in grey, probes coloured by ``values[:, d]``.

    Missing values are hollow rings; ``mask[:, d]`` marks points drawn with a
    dashed ring (for example values copied by symmetry).
    """
    xy = np.asarray(xy)
    if extent is None:
        pad = 0.08 * np.ptp(xy, axis=0).max()
        extent = (*(xy.min(axis=0) - pad), *(xy.max(axis=0) + pad))
    finite = values[np.isfinite(values)]
    if diverging:
        limit = np.abs(finite).max()
        norm, cmap = TwoSlopeNorm(0.0, -limit, limit), DIVERGING
    else:
        norm, cmap = plt.Normalize(0.0, finite.max()), SEQUENTIAL
    nrows = int(np.ceil(len(directions) / ncols))
    width = 3.4 if ncols > 1 else 4.6
    height = width * (extent[3] - extent[1]) / (extent[2] - extent[0])
    fig, axes = _figure(nrows, ncols, (width * ncols, height * nrows + 1.2))
    for d, ax in enumerate(axes.ravel()):
        if d >= len(directions):
            ax.set_visible(False)
            continue
        _map_axes(ax, polygons, extent)
        ok = np.isfinite(values[:, d])
        scatter = ax.scatter(*xy[ok].T, c=values[ok, d], cmap=cmap, norm=norm, s=30,
                             edgecolors=SURFACE, linewidths=0.8, zorder=3)
        ax.scatter(*xy[~ok].T, s=30, facecolors="none", edgecolors=MISSING, linewidths=0.8, zorder=3)
        if mask is not None and mask[:, d].any():
            ax.scatter(*xy[mask[:, d]].T, s=70, facecolors="none", edgecolors=INK_SECONDARY,
                       linewidths=0.6, linestyles="--", zorder=2)
        _arrow(ax, directions[d], extent)
        ax.set_title(titles[d], fontsize=9, color=INK)
    fig.suptitle(suptitle, color=INK, fontsize=11)
    bottom = 0.9 / (height * nrows + 1.2)
    fig.tight_layout(rect=(0, bottom, 1, 1 - 0.45 / (height * nrows + 1.2)))
    bar = fig.colorbar(scatter, cax=fig.add_axes((0.3, 0.45 * bottom, 0.4, 0.18 * bottom)), orientation="horizontal")
    bar.set_label(label, color=INK_SECONDARY, fontsize=9)
    bar.ax.tick_params(colors=INK_SECONDARY, labelsize=8)
    bar.outline.set_visible(False)
    _save(fig, path)
