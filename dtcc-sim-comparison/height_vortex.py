"""Height profiles for the temporary StreetCanyon build and its independent checks."""

import numpy as np

PROFILES = (1.0, "linear", "shelf", "early", "half-linear")


def taper(name, eta):
    if name == 1:
        return np.ones_like(eta)
    if name == "linear":
        return np.clip(1 - eta, 0, 1)
    if name == "half-linear":
        return 0.5 * np.clip(1 - eta, 0, 1)
    if name == "early":
        return np.clip(1 - eta / 0.6, 0, 1)
    if name != "shelf":
        raise ValueError(name)
    t = np.clip((eta - 0.25) / 0.5, 0, 1)
    return 1 - t * t * (3 - 2 * t)


def transform(source):
    """Apply the horizontal and vertical tapers at their staggered face elevations."""
    marker = "            const float cos_along = std::cos(along_dir);"
    vertical = "0.5 * cross_vel_mag * (1 - 2 * x_pos * inv_s)"
    if source.count(marker) != 1 or source.count(vertical) != 2:
        raise RuntimeError("Review native street-canyon face writes before running this experiment")
    patch = """
            float vertical_mag = cross_vel_mag;
            if (const char *profile = std::getenv("GAP_VORTEX_PROFILE")) {
              const float top = WGD->domain.z_face[k_ref]; // flat ground at z=0
              const auto retained = [profile, top](float height) {
                const float eta = height / top;
                if (std::strcmp(profile, "linear") == 0) return std::max(0.f, 1.f - eta);
                if (std::strcmp(profile, "early") == 0) return std::max(0.f, 1.f - eta / 0.6f);
                if (std::strcmp(profile, "shelf") != 0) throw std::invalid_argument("Unknown vortex profile");
                const float t = std::clamp(2.f * eta - 0.5f, 0.f, 1.f);
                return 1.f - t*t*(3.f - 2.f*t);
              };
              cross_vel_mag *= retained(WGD->domain.z[k]);
              vertical_mag *= retained(WGD->domain.z_face[k]);
            }
"""
    return "#include <algorithm>\n#include <cstring>\n#include <stdexcept>\n" + source.replace(
        marker, patch + marker
    ).replace(vertical, vertical.replace("cross_vel_mag", "vertical_mag"))


def face_factors(profile, trace):
    """Expected u, v and w multipliers for the 1 m grid and 16 m ideal street."""
    z = trace["cell_coordinates"][:, 2].astype(float)
    events = np.asarray(trace["canyon_events"])
    data = trace["canyon_values"]
    qualified = np.flatnonzero(events == "qualified")
    writes = np.flatnonzero(events == "write_u")
    if len(writes) == 0:
        raise AssertionError("Missing observed canyon writes")
    # k_ref indexes the first air cell above the roof, with one ghost level.
    used = data[qualified[np.searchsorted(qualified, writes) - 1]]
    np.testing.assert_equal(used[:, 6], 17)
    horizontal = taper(profile, z / 16)
    bottom = taper(profile, (z - 0.5) / 16)
    top = taper(profile, (z + 0.5) / 16)
    one = np.ones_like(z)
    return np.column_stack((horizontal, horizontal, one, one, bottom, top))


def plot(out):
    plot_demo(out)
    if (out / "2m-benefit.csv").exists():
        plot_aij(out)


def compare_fixed(out, mode, run_path, measurements, save):
    """Check that the earlier fixed campaign is comparable before pairing it."""
    import json
    from aij import gates
    import sign_check as sign

    previous = out.parent / "vortex-check"
    pairs = {"linear": 0.5, "shelf": 0.5, "half-linear": 0.25}
    results = []
    for dx, specs in sign.plans(mode):
        for arm in sign.ARMS:
            old_paths = [run_path(s, arm, scale, previous) for s in specs for scale in (1, 0.5, 0.25)]
            if not all(p.is_file() for p in old_paths):
                print(
                    "Skipping paired fixed strengths. Run the fixed vortex campaign to supply the records."
                )
                return
            for spec in specs:
                current = json.loads(run_path(spec, arm, 1, out).read_text())
                prior = json.loads(run_path(spec, arm, 1, previous).read_text())
                for key in ("arm", "spec", "profile", "probes"):
                    if current[key] != prior[key]:
                        raise ValueError(f"Different full-strength controls for {spec.name}, {arm}")
            for name, strength in pairs.items():
                target, _, angles = measurements(specs, arm, name, current["fingerprint"], out)
                fixed, _, reference = measurements(specs, arm, strength, prior["fingerprint"], previous)
                row = dict(
                    dx=dx,
                    arm=arm,
                    profile=name,
                    constant=strength,
                    fixed_median=reference["median"],
                    profile_median=angles["median"],
                    fixed_within_30=reference["within_30_n"],
                    profile_within_30=angles["within_30_n"],
                )
                if mode != "velocity-d":
                    dev = []
                    for key, c in target.items():
                        if c.case in ("D", "E") and c.instrument == "thermistor":
                            baseline = fixed[key]
                            for attr in ("measured", "ids", "directions"):
                                np.testing.assert_equal(getattr(c, attr), getattr(baseline, attr))
                            np.testing.assert_equal(
                                np.isfinite(c.simulated), np.isfinite(baseline.simulated)
                            )
                            dev.append((gates.instrument_view(baseline), gates.instrument_view(c)))
                    assert len(dev) == 3
                    q = gates.benefit(dev)["q"]
                    row.update(delta_q=q.point, low=q.low, high=q.high)
                results.append(row)
    save(f"{mode}-matched.csv", results)


def read(out, name):
    import csv

    with (out / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


STYLES = {
    "1.0": ("Full", "#7d8587"),
    "linear": ("Linear", "#3676b7"),
    "shelf": ("Shelf", "#b57312"),
    "early": ("Early cutoff", "#a5487d"),
    "0.25": ("Fixed 25%", "#7455ae"),
    "half-linear": ("Half-linear", "#008175"),
}


def plot_demo(out):
    import matplotlib.pyplot as plt
    import figures as f
    from vortex_check import style_axis

    fig = f.page(
        "Height dependence in the southeast streets",
        "The first panel shows the imposed strength. The next two show solved horizontal flow across all three building gaps.",
        (15, 7.6),
    )
    left, middle, right = fig.subplots(
        1,
        3,
        gridspec_kw=dict(
            left=0.065, right=0.965, top=0.695, bottom=0.21, wspace=0.38, width_ratios=(1, 1.15, 1.3)
        ),
    )
    for ax in (left, middle, right):
        style_axis(ax)
    left.set_title("Imposed vortex profile", loc="left", weight="bold", pad=12)
    middle.set_title("Mean cross-street flow · signed", loc="left", weight="bold", pad=12)
    right.set_title("Vector RMSE across heights", loc="left", weight="bold", pad=12)
    comp = read(out, "components")
    pooled = read(out, "pooled")
    eta = np.linspace(0, 1, 201)
    middle.axvline(0, color="#b8bec0", lw=1)
    for name, (label, color) in STYLES.items():
        factor = np.full_like(eta, float(name)) if name[0].isdigit() else taper(name, eta)
        lw = 3 if name == "half-linear" else 1.7
        left.plot(100 * factor, eta, color=color, lw=lw, label=label)
        rows = [r for r in comp if r["region"] == "gaps" and r["arm"] == "signed" and r["scale"] == name]
        heights = [float(r["height_m"]) for r in rows]
        middle.plot([float(r["cross_qes"]) for r in rows], heights, color=color, lw=lw, marker="o", ms=5)
    middle.plot(
        [float(r["cross_sim"]) for r in rows],
        heights,
        color=f.INK,
        lw=2,
        ls="--",
        marker="D",
        ms=6,
        label="dtcc-sim",
    )
    handles = left.get_lines() + [middle.get_lines()[-1]]
    fig.legend(
        handles,
        [h.get_label() for h in handles],
        frameon=False,
        ncol=len(handles),
        loc="center left",
        bbox_to_anchor=(0.047, 0.79),
        fontsize=11,
    )
    left.set(
        xlabel="Retained strength (%)",
        ylabel="Fraction of canyon height",
        ylim=(-0.02, 1.02),
        xticks=[0, 25, 50, 75, 100],
    )
    middle.set(xlabel="Cross-street velocity (m/s)", ylabel="Height (m)", yticks=heights, ylim=(1, 10.6))
    middle.set_yticklabels(["1.75", "5", "10"])
    for i, (name, (label, _)) in enumerate(STYLES.items()):
        errors = [
            float(
                next(
                    r for r in pooled if r["region"] == "gaps" and r["scale"] == name and r["arm"] == arm
                )["vector_rmse"]
            )
            for arm in ("original", "signed")
        ]
        right.plot(errors, [i, i], color="#b3bec2", lw=2)
        for val, color in zip(errors, (f.ORANGE, f.TEAL)):
            right.scatter(val, i, color=color, s=50, zorder=3)
            right.text(val, i - 0.17, f"{val:.2f}", color=color, ha="center", weight="bold", fontsize=9)
    right.set_yticks(range(len(STYLES)), [v[0] for v in STYLES.values()])
    right.set(ylim=(len(STYLES) - 0.55, -0.58), xlim=(0.76, 2.52), xlabel="Horizontal vector RMSE (m/s)")
    right.text(0.22, -0.23, "Signed", color=f.TEAL, transform=right.transAxes, weight="bold")
    right.text(0.57, -0.23, "Original", color=f.ORANGE, transform=right.transAxes, weight="bold")
    f.note(
        fig,
        "Negative cross-street velocity points toward the upstream block. Lines connect the three sampled heights. Each height has equal weight in the combined error.",
    )
    fig.savefig(out / "profiles.png", dpi=160)
    plt.close(fig)
    plot_maps(out)


def plot_maps(out, *, panels=None, caption=None):
    panels = panels or (
        ("sim", "dtcc-sim"),
        ("original_100", "QES original"),
        ("signed_25", "Signed · fixed 25%"),
        ("signed_half-linear", "Signed · half-linear"),
    )
    import json
    from matplotlib.colors import Normalize
    import matplotlib.pyplot as plt
    import figures as f

    case = json.loads((out.parent / "case.json").read_text())
    fig = f.page(
        "Flow in the southeast gaps",
        "Blue shows westward flow and orange shows eastward flow. Arrows show direction where speed reaches 0.5 m/s.",
        (15, 10.8),
    )
    axes = fig.subplots(
        3, 4, gridspec_kw=dict(left=0.068, right=0.96, top=0.784, bottom=0.12, wspace=0.04, hspace=0.06)
    )
    norm = Normalize(-3, 3)
    with np.load(out / "fields.npz") as data:
        for i, k in enumerate((2, 1, 0)):
            height = data["heights"][k]
            mask = data["shared"][k]
            for j, (key, label) in enumerate(panels):
                ax = axes[i, j]
                uv = data[key][k]
                speed = np.linalg.norm(uv, axis=-1)
                unit = np.full_like(uv, np.nan)
                np.divide(
                    uv, speed[..., None], out=unit, where=(mask & (speed >= data["calm"]))[..., None]
                )
                f.map_image(
                    ax, case, np.where(mask, uv[..., 0], np.nan), height, f.DIFF, norm, bounds=f.ZOOM
                )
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
                    width=0.005,
                    headwidth=4,
                )
                if i == 0:
                    ax.set_title(label, loc="left", weight="bold", color=f.INK, pad=8)
                if j == 0:
                    ax.set_ylabel(f"{height:g} m", weight="bold", fontsize=13, labelpad=10)
    f.scale_bar(axes[-1, 0], f.ZOOM, 20)
    f.colorbar(
        fig,
        [0.085, 0.067, 0.37, 0.014],
        f.DIFF,
        norm,
        [-3, -2, -1, 0, 1, 2, 3],
        "Eastward velocity (m/s)",
        extend="both",
    )
    fig.text(
        0.53,
        0.052,
        caption
        or "Both signed profiles have the same depth-average strength.\nThe half-linear profile shifts circulation toward the ground.",
        color=f.MUTED,
    )
    fig.savefig(out / "flow.png", dpi=160)
    plt.close(fig)


def plot_aij(out, *, profiles=PROFILES, styles=STYLES, mode="2m"):
    from matplotlib import pyplot as plt
    from matplotlib.colors import Normalize
    import figures as f
    from vortex_check import style_axis

    fig = f.page(
        "AIJ speed and direction checks",
        "2 m grid   /   speed across all development directions and Case D vector measurements at 0° inflow",
        (14, 7.6),
    )
    left, right = fig.subplots(
        1, 2, gridspec_kw=dict(left=0.105, right=0.955, top=0.695, bottom=0.245, wspace=0.31)
    )
    benefit = read(out, mode + "-benefit")
    vectors = read(out, mode + "-vectors")
    profiles = [str(p) for p in profiles]
    row_labels = [styles[p][0] for p in profiles]
    style_axis(left)
    left.axvline(0, color=f.INK, lw=1)
    left.set_title("Change in speed hit rate", loc="left", weight="bold", pad=12)
    for arm, offset, c in (("original", -0.12, f.ORANGE), ("signed", 0.12, f.TEAL)):
        records = {r["scale"]: r for r in benefit if r["score"] == "q" and r["arm"] == arm}
        x, lo, hi = (
            np.array([[float(records[p][k]) for p in profiles] for k in ("point", "low", "high")]) * 100
        )
        left.errorbar(
            x,
            np.arange(len(profiles)) + offset,
            xerr=[x - lo, hi - x],
            capsize=3,
            color=c,
            marker="o",
            ls="none",
            label=arm.capitalize(),
        )
    left.set_yticks(range(len(profiles)), row_labels)
    left.set_ylim(len(profiles) - 0.5, -0.5)
    left.set_xlabel("Change from full-strength original (percentage points)", labelpad=9)
    left.legend(ncol=2, frameon=False, bbox_to_anchor=(0, 1.10), loc="lower left", borderaxespad=0)

    error = {(r["scale"], int(r["id"])): float(r["angle_deg"]) for r in vectors if r["arm"] == "signed"}
    ids = (5, 6, 15, 16)
    matrix = np.array([[error[p, i] for i in ids] for p in profiles])
    right.set_title("Direction error at four probes · signed", loc="left", weight="bold", pad=12)
    right.imshow(matrix - matrix[0], cmap=f.DIFF, norm=Normalize(-40, 40), aspect="auto")
    right.set_yticks(range(len(profiles)), row_labels)
    right.set_xticks(range(len(ids)), [f"Probe {i}" for i in ids])
    right.tick_params(length=0, pad=7)
    for spine in right.spines.values():
        spine.set_visible(False)
    for (i, j), val in np.ndenumerate(matrix):
        right.text(
            j,
            i,
            f"{val:.1f}°",
            ha="center",
            va="center",
            weight="bold",
            color=f.INK if abs(val - matrix[0, j]) < 28 else "white",
        )
    f.colorbar(
        fig,
        [0.6, 0.168, 0.32, 0.016],
        f.DIFF,
        Normalize(-40, 40),
        [-40, -20, 0, 20, 40],
        "Change from signed full strength (°)",
    )
    f.note(
        fig,
        "Intervals use 2,000 paired resamples over probes. The speed score weights Case D thermistors and both states of E equally.\n"
        "The four Case D probes were identified in the fixed-strength study. Blue indicates a smaller direction error and orange a larger one.",
    )
    fig.savefig(out / "aij.png", dpi=160)
    plt.close(fig)
