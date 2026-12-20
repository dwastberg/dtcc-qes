"""Generate the figure set from the demo's saved comparison planes, without either solver."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import shapely
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.patches import Patch, Rectangle
from shapely.geometry import Polygon

from case import HEIGHTS, ROOT, case_id

PAPER, INK, MUTED = "#fbfaf7", "#182c37", "#4d6068"
TEAL, ORANGE = "#00766f", "#b5471f"
MISSING, CALM = "#cdd2d3", "#f0e2c1"
SPEED = LinearSegmentedColormap.from_list(
    "horizontal_speed", ["#fafbf1", "#b3dcce", "#51a4a0", "#166377", "#102e4c"]
)
DIFF = LinearSegmentedColormap.from_list(
    "signed_difference", ["#254f86", "#73abce", "#f9f8f2", "#eaa16b", "#9d321d"]
)
ANGLE = ListedColormap(["#f7f6f1", "#d9d4e4", "#aba3c5", "#786d9e", "#402c62"])
ANGLE_EDGES = [0, 15, 30, 60, 90, 180]
ANGLE_NORM = BoundaryNorm(ANGLE_EDGES, ANGLE.N, clip=True)
ZOOM = (319948, 320094, 6397790, 6397894)
PROBE = (320020, 6397842)


def page(title, subtitle, figsize=(14, 7.7)):
    fig = plt.figure(figsize=figsize, facecolor=PAPER)
    fig.text(0.055, 0.947, title, size=26, weight="bold", va="top")
    fig.text(0.056, 0.865, subtitle, size=12, color=MUTED, va="top")
    return fig


def note(fig, text):
    fig.text(0.055, 0.045, text, size=10, color=MUTED, va="bottom", linespacing=1.45)


def map_image(ax, data, values, height, cmap, norm, *, bounds=None, calm_mask=None):
    xmin, ymin, xmax, ymax = data["roi"]
    extent = (xmin, xmax, ymin, ymax)
    ax.set_facecolor(MISSING)
    if calm_mask is not None:
        ax.imshow(
            np.where(calm_mask, 1.0, np.nan),
            extent=extent,
            origin="lower",
            cmap=ListedColormap([CALM]),
            interpolation="nearest",
        )
    im = ax.imshow(values, extent=extent, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    for solid in data["buildings"]:
        if solid["height"] >= height:
            for ring in solid["rings"]:
                xy = np.asarray([*ring, ring[0]])
                ax.plot(*xy.T, color="#465156", lw=0.50, alpha=0.92)
    ax.set(
        xlim=(bounds or extent)[:2], ylim=(bounds or extent)[2:], xticks=[], yticks=[], aspect="equal"
    )
    for spine in ax.spines.values():
        spine.set_edgecolor("#bfc8c6")
    return im


def scale_bar(ax, bounds, length):
    x0, x1, y0, y1 = bounds
    x, y = x0 + 0.05 * (x1 - x0), y0 + 0.045 * (y1 - y0)
    ax.plot([x, x + length], [y, y], color="white", lw=4, solid_capstyle="butt")
    ax.plot([x, x + length], [y, y], color=INK, lw=1.7)
    ax.text(
        x + length / 2,
        y + 0.014 * (y1 - y0),
        f"{length} m",
        fontsize=8,
        ha="center",
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=1, alpha=0.9),
    )


def colorbar(fig, position, cmap, norm, ticks, label, *, extend="neither", labels=None):
    bar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=fig.add_axes(position),
        orientation="horizontal",
        ticks=ticks,
        extend=extend,
    )
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, length=3)
    if labels is not None:
        bar.set_ticklabels(labels)
    bar.set_label(label, size=10, color=INK, labelpad=5)


def outlines_legend(ax, calm=False):
    items = [Patch(facecolor=MISSING, label="Outside shared fluid coverage")]
    if calm:
        items.append(Patch(facecolor=CALM, label="Below direction threshold"))
    ax.legend(
        handles=items,
        loc="upper right",
        bbox_to_anchor=(1, 1),
        frameon=False,
        borderaxespad=0,
        fontsize=9,
        handlelength=1,
    )


def summary(d):
    hs = d["heights"]
    shared = d["coverage"] == 3
    qs, ss = (
        np.array([np.linalg.norm(uv[m], axis=-1).mean() for uv, m in zip(d[key], shared)])
        for key in ("qes_uv", "sim_uv")
    )
    abs_diff = np.nanmean(abs(d["delta_speed"]), axis=(1, 2))
    directions = np.nanpercentile(abs(d["delta_direction_deg"]), [50, 90], axis=(1, 2))
    fig = page(
        "QES gives higher mean wind speeds at all three heights",
        "Area means use the same fluid locations in both models. Direction differences use the shortest angle between vectors.",
    )
    axes = fig.subplots(
        1, 3, gridspec_kw=dict(left=0.08, right=0.95, top=0.70, bottom=0.22, wspace=0.37)
    )
    pos = np.arange(len(hs))
    for ax, title, limit, unit in zip(
        axes,
        ["Mean horizontal speed", "Pointwise speed difference", "Absolute direction difference"],
        [max(qs.max(), ss.max()) * 1.22, abs_diff.max() * 1.25, directions.max() * 1.23],
        ["m/s", "m/s", "Degrees"],
    ):
        ax.set_title(title, loc="left", fontsize=14, pad=32, weight="bold")
        ax.set(
            yticks=pos,
            yticklabels=[f"{h:g} m" for h in hs],
            ylim=(-0.55, len(hs) - 0.45),
            xlim=(0, limit),
            xlabel=unit,
            facecolor=PAPER,
        )
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce1dd", lw=0.8)
        ax.tick_params(length=0, pad=5, labelsize=10)
        ax.spines[:].set_visible(False)
    for ax, values, labels, colors, fmt in zip(
        axes,
        [(qs, ss), (abs_diff, qs - ss), (directions[1], directions[0])],
        [("QES", "dtcc-sim"), ("Mean absolute", "Mean signed¹"), ("90th percentile", "Median")],
        [(TEAL, ORANGE), (INK, "#70868f"), ("#655182", "#aa98b6")],
        [".2f", ".2f", ".1f"],
    ):
        for shift, vals, label, col in zip((0.15, -0.15), values, labels, colors):
            bars = ax.barh(pos + shift, vals, height=0.20, color=col, label=label)
            ax.bar_label(bars, labels=[format(v, fmt) for v in vals], padding=4, fontsize=9)
        ax.legend(
            loc="lower left",
            bbox_to_anchor=(0, 1.005),
            ncol=2,
            frameon=False,
            fontsize=9,
            borderaxespad=0,
            handlelength=0.85,
            columnspacing=0.9,
        )
    note(
        fig,
        f"¹ Signed difference is QES minus dtcc-sim.   •   Direction requires both horizontal speeds ≥ {d['calm_m_s']:g} m/s.\n"
        "Flat-ground LOD1 case   •   5 m/s at 10 m from the west   •   250 × 250 m reporting area",
    )
    return fig


def pedestrian(d):
    h = d["heights"][0]
    shared = d["coverage"][0] == 3
    speeds = [np.where(shared, np.linalg.norm(d[k][0], axis=-1), np.nan) for k in ("qes_uv", "sim_uv")]
    speed_norm = Normalize(0, np.ceil(np.nanmax(speeds)))
    diff_norm = Normalize(-3, 3)
    fig = page(
        "Pedestrian wind at 1.75 m",
        "Horizontal speed in each model and the signed local difference. West is left and the prescribed wind blows east →",
    )
    axes = fig.subplots(
        1, 3, gridspec_kw=dict(left=0.055, right=0.95, top=0.75, bottom=0.24, wspace=0.09)
    )
    for ax, a, title, cmap, norm in zip(
        axes,
        [*speeds, d["delta_speed"][0]],
        ["QES", "dtcc-sim", "QES minus dtcc-sim"],
        [SPEED, SPEED, DIFF],
        [speed_norm, speed_norm, diff_norm],
    ):
        map_image(ax, d, a, h, cmap, norm)
        ax.set_title(title, loc="left", weight="bold", fontsize=14)
    scale_bar(axes[0], np.asarray(d["roi"])[[0, 2, 1, 3]], 50)
    colorbar(
        fig,
        [0.15, 0.18, 0.38, 0.021],
        SPEED,
        speed_norm,
        np.arange(0, speed_norm.vmax + 1),
        "Horizontal speed (m/s) • same scale on both maps",
    )
    colorbar(
        fig,
        [0.685, 0.18, 0.235, 0.021],
        DIFF,
        diff_norm,
        [-3, -2, -1, 0, 1, 2, 3],
        "Speed difference (m/s) • orange = QES faster",
        extend="both",
    )
    note(
        fig,
        "Grey indicates locations without two valid samples. Outlines mark buildings reaching the plane.\n"
        "The difference scale saturates beyond ±3 m/s to keep street-scale variation visible.",
    )
    return fig


def atlas(d):
    fig = page(
        "How disagreement changes with height",
        "Top row shows where each model is faster. Bottom row shows how far their wind directions diverge.",
        figsize=(14, 11.4),
    )
    axes = fig.subplots(
        2,
        3,
        gridspec_kw=dict(left=0.080, right=0.952, top=0.807, bottom=0.187, hspace=0.12, wspace=0.07),
    )
    for col, h in enumerate(d["heights"]):
        angle = abs(d["delta_direction_deg"][col])
        map_image(axes[0, col], d, d["delta_speed"][col], h, DIFF, Normalize(-3, 3))
        map_image(
            axes[1, col],
            d,
            angle,
            h,
            ANGLE,
            ANGLE_NORM,
            calm_mask=(d["coverage"][col] == 3) & ~np.isfinite(angle),
        )
        axes[0, col].set_title(f"{h:g} m above ground", weight="bold", fontsize=14)
    axes[0, 0].set_ylabel("Speed difference", weight="bold", labelpad=12)
    axes[1, 0].set_ylabel("Direction difference", weight="bold", labelpad=12)
    colorbar(
        fig,
        [0.09, 0.14, 0.31, 0.015],
        DIFF,
        Normalize(-3, 3),
        [-3, -2, -1, 0, 1, 2, 3],
        "QES minus dtcc-sim (m/s)",
        extend="both",
    )
    colorbar(
        fig,
        [0.56, 0.14, 0.34, 0.015],
        ANGLE,
        ANGLE_NORM,
        [7.5, 22.5, 45, 75, 135],
        "Absolute angle between vectors",
        labels=["0–15°", "15–30°", "30–60°", "60–90°", "90–180°"],
    )
    note(
        fig,
        f"Each map covers the same 250 × 250 m area, north up. All speed panels use the same ±3 m/s scale.\n"
        f"Direction requires both winds ≥ {d['calm_m_s']:g} m/s.",
    )
    legend_ax = fig.add_axes([0.56, 0.035, 0.35, 0.04])
    legend_ax.axis("off")
    outlines_legend(legend_ax, calm=True)
    return fig


def proximity(d):
    h = d["heights"][0]
    shared = d["coverage"][0] == 3
    x, y = np.meshgrid(d["x"], d["y"])
    footprints = shapely.union_all(
        [Polygon(b["rings"][0], b["rings"][1:]) for b in d["buildings"] if b["height"] >= h]
    )
    dist = shapely.distance(shapely.points(x, y), footprints)
    groups = np.digitize(dist, [10, 20, 30], right=True)
    bands = ["≤10 m", "10–20 m", "20–30 m", ">30 m"]
    colors = ["#174a66", "#397f87", "#8dbab0", "#dbe7d4"]
    vals = [[], []]
    for k in range(4):
        m = shared & (groups == k)
        vals[0].append(np.mean(abs(d["delta_speed"][0][m])))
        vals[1].append(np.nanmedian(abs(d["delta_direction_deg"][0][m])))
    fig = page(
        "The largest pedestrian-level differences occur near buildings",
        "Each shared sample at 1.75 m is grouped by horizontal distance to the nearest building footprint reaching that height.",
    )
    axes = fig.subplots(
        1,
        3,
        gridspec_kw=dict(
            left=0.055, right=0.95, top=0.72, bottom=0.24, wspace=0.32, width_ratios=[1.15, 1, 1]
        ),
    )
    map_image(
        axes[0], d, np.where(shared, groups, np.nan), h, ListedColormap(colors), Normalize(-0.5, 3.5)
    )
    axes[0].set_title("Distance from a footprint", loc="left", weight="bold", fontsize=13)
    for ax, numbers, title, unit, suffix in zip(
        axes[1:],
        vals,
        ["Mean absolute speed gap", "Median direction gap"],
        ["m/s", "Degrees"],
        ["", "°"],
    ):
        bars = ax.barh(bands, numbers, height=0.48, color=colors)
        ax.bar_label(
            bars,
            labels=[(f"{v:.2f}" if not suffix else f"{v:.1f}°") for v in numbers],
            padding=4,
            size=10,
        )
        ax.invert_yaxis()
        ax.set(xlim=(0, max(numbers) * 1.25), xlabel=unit, facecolor=PAPER)
        ax.set_title(title, loc="left", weight="bold", fontsize=13, pad=14)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
        ax.grid(axis="x", lw=0.8, color="#dce1dd")
        ax.set_axisbelow(True)
    note(
        fig,
        f"Within 10 m, the average speed gap is {vals[0][0] / vals[0][-1]:.1f}× the gap beyond 30 m. "
        f"The median direction gap is {vals[1][0]:.1f}° near buildings and {vals[1][-1]:.1f}° beyond 30 m.\n"
        f"Grey marks unavailable samples. Direction statistics use both winds ≥ {d['calm_m_s']:g} m/s.",
    )
    return fig


def reversal(d):
    k = -1
    h = d["heights"][k]
    q, s = d["qes_uv"][k], d["sim_uv"][k]
    i = int(np.argmin(abs(d["x"] - PROBE[0])))
    j = int(np.argmin(abs(d["y"] - PROBE[1])))
    px, py = d["x"][i], d["y"][j]
    shared = d["coverage"][k] == 3
    fig = page(
        "Opposing wind directions in the southeast building gaps",
        "At 10 m, colour shows the east–west velocity component. Arrows show the full horizontal direction at constant length.",
    )
    axes = fig.subplots(
        1,
        3,
        gridspec_kw=dict(
            left=0.055, right=0.96, top=0.75, bottom=0.29, wspace=0.12, width_ratios=[1.27, 1.27, 0.78]
        ),
    )
    for ax, uv, label in zip(axes[:2], (q, s), ("QES", "dtcc-sim")):
        map_image(ax, d, np.where(shared, uv[..., 0], np.nan), h, DIFF, Normalize(-5, 5), bounds=ZOOM)
        speed = np.linalg.norm(uv, axis=-1)
        good = shared & (speed >= d["calm_m_s"]) & (speed > 0)
        direction = np.full_like(uv, np.nan)
        np.divide(uv, speed[..., None], out=direction, where=good[..., None])
        v = direction[::4, ::4]
        ax.quiver(
            d["x"][::4],
            d["y"][::4],
            v[..., 0],
            v[..., 1],
            angles="xy",
            scale_units="xy",
            scale=1 / 5,
            pivot="middle",
            color=INK,
            width=0.0048,
            headwidth=3.9,
        )
        ax.scatter(px, py, marker="o", s=92, facecolor="none", edgecolor="white", linewidth=2.8)
        ax.scatter(px, py, marker="o", s=92, facecolor="none", edgecolor=INK, linewidth=1)
        ax.set_title(label, loc="left", weight="bold", fontsize=14)
    scale_bar(axes[0], ZOOM, 20)
    # A full-domain locator places the crop in the context of the urban block.
    loc = axes[2]
    base = np.where(shared, 1.0, np.nan)
    map_image(loc, d, base, h, ListedColormap(["#fafaf5"]), Normalize(0, 1))
    loc.add_patch(
        Rectangle(
            (ZOOM[0], ZOOM[2]),
            ZOOM[1] - ZOOM[0],
            ZOOM[3] - ZOOM[2],
            edgecolor=TEAL,
            facecolor="none",
            lw=2.2,
        )
    )
    loc.set_title("Detail location", fontsize=12, weight="bold", loc="left")
    colorbar(
        fig,
        [0.15, 0.22, 0.48, 0.02],
        DIFF,
        Normalize(-5, 5),
        [-5, -2.5, 0, 2.5, 5],
        "East–west velocity (m/s)     •     blue = westward     /     orange = eastward",
        extend="both",
    )
    bearing = np.abs(d["delta_direction_deg"][k, j, i])
    note(
        fig,
        f"At the circled probe ({px:.0f} E, {py:.0f} N), QES flows at {np.linalg.norm(q[j, i]):.2f} m/s "
        f"and dtcc-sim at {np.linalg.norm(s[j, i]):.2f} m/s. Their headings differ by {bearing:.0f}°.\n"
        f"North is up. Arrows require a model speed ≥ {d['calm_m_s']:g} m/s. Grey marks locations outside shared coverage. Coordinates in EPSG:3006.",
    )
    return fig


def main():
    plt.switch_backend("Agg")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, default=ROOT / "output")
    args = parser.parse_args()
    case = json.loads((args.work_dir / "case.json").read_text())
    with np.load(args.work_dir / "planes.npz", allow_pickle=False) as archive:
        if str(archive["case_id"]) != case_id(case):
            raise ValueError("The sampled planes and city snapshot must describe the same case.")
        d = {**case, **{key: archive[key] for key in archive.files}}
    if not np.array_equal(d["heights"], HEIGHTS):
        raise ValueError("Generate the report at 1.75, 5 and 10 m, in that order.")
    dest = args.work_dir / "figures"
    dest.mkdir(exist_ok=True)
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": MUTED,
            "axes.titlecolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "pdf.fonttype": 42,
        }
    )
    with PdfPages(
        dest / "wind-comparison.pdf", metadata={"Title": "QES and dtcc-sim urban wind comparison"}
    ) as pdf:
        for name, build in [
            ("01-height-summary", summary),
            ("02-pedestrian-speed", pedestrian),
            ("03-height-maps", atlas),
            ("04-building-distance", proximity),
            ("05-southeast-flow", reversal),
        ]:
            fig = build(d)
            fig.savefig(dest / f"{name}.png", dpi=180)
            pdf.savefig(fig)
            plt.close(fig)
    print(f"Saved five figures and wind-comparison.pdf to {dest}")


if __name__ == "__main__":
    main()
