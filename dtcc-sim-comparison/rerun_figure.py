"""One summary figure of the rerun: direction against dtcc-sim in the street gaps, per case, height and arm.

    .venv/bin/python dtcc-sim-comparison/rerun_figure.py   # after rerun_current.py analyse

Writes output/rerun-current/gap-direction.png. Finest dtcc-sim mesh per case; region "gaps" (demo) or
"gap" (idealized street).
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "output" / "rerun-current"
ARMS = {  # label, colour (validated default categorical order), marker
    "production": ("Production", "#257de0", "o"),
    "phase3_package": ("Phase 3 package (signed + closed loop)", "#f47230", "s"),
    "phase5_search": ("Phase 5 search only", "#00b894", "^"),
    "phase5_package": ("Phase 5 package (search + profile)", "#f2a600", "D"),
    "phase5b_bound": ("Phase 5b bound", "#ee7fac", "v"),
    "phase5c_signed_bound": ("Phase 5c signed + bound", "#008a17", "P"),
}
CASES = ("demo-225", "demo-270", "demo-292.5", "street+0", "street+15", "street+30", "street-30", "street+45")
METRICS = (("along_agree_pct", "Along-street sign agrees (%)", (0, 102)),
           ("median_deg", "Median direction error (°)", (0, 180)))
INK, MUTED, GRID = "#1f2a33", "#5b6670", "#e6e8ea"


def main():
    rows = list(csv.DictReader((OUT / "reference" / "scores.csv").open()))
    data = {}
    for r in rows:
        if r["region"] in ("gaps", "gap"):
            data.setdefault(r["case"], {}).setdefault(r["mesh"], []).append(r)
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
    fig, axes = plt.subplots(len(METRICS), len(CASES), figsize=(17, 6.6), sharey="row")
    for c, case in enumerate(CASES):
        meshes = data[case]
        mesh = min(meshes, key=lambda m: float(m.lstrip("m")))
        heights = sorted({float(r["height_m"]) for r in meshes[mesh]})
        for m, (metric, label, limits) in enumerate(METRICS):
            ax = axes[m, c]
            for a, (arm, (name, colour, marker)) in enumerate(ARMS.items()):
                values = {float(r["height_m"]): float(r[metric]) for r in meshes[mesh] if r["model"] == arm}
                x = np.arange(len(heights)) + (a - (len(ARMS) - 1) / 2) * 0.12
                ax.scatter(x, [values.get(h, np.nan) for h in heights], s=38, color=colour, marker=marker,
                           edgecolors="white", linewidths=1.2, zorder=3, label=name)
            ax.set_xticks(range(len(heights)), [f"{h:g}" for h in heights])
            ax.set_ylim(*limits)
            ax.grid(axis="y", color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if m == 0:
                ax.set_title(f"{case}\n({mesh.lstrip('m')} m mesh)", fontsize=10, color=INK)
            if c == 0:
                ax.set_ylabel(label, fontsize=10)
            if m == len(METRICS) - 1:
                ax.set_xlabel("Height (m)", fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.93))
    fig.suptitle("QES direction against dtcc-sim in the street gaps, current build", x=0.01, ha="left",
                 fontsize=15, fontweight="bold", color=INK)
    fig.text(0.01, 0.008, "Higher is better in the top row, lower in the bottom row. Points need both speeds ≥ 0.5 m/s. "
             "Phase 5b bound lies on production: it caps speed and never turns the flow.\n"
             "Signed alone is in the tables, not plotted. "
             "street±30 compare on dtcc-sim's 4.4 m mesh, the others on 6.25 m.",
             fontsize=9, color=MUTED)
    fig.tight_layout(rect=(0, 0.06, 1, 0.88))
    fig.savefig(OUT / "gap-direction.png", dpi=150, facecolor="white")
    print("Saved", OUT / "gap-direction.png")


if __name__ == "__main__":
    main()
