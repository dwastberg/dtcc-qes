"""Limit differences of the edge potential at actual canyon boundaries."""

PROFILES = (1.0, "off", "loop50", "loop50-2x", "loop50-1x", "skew25", "skew25-2x", "skew25-1x")
AUDIT_FIELDS = ("changed", "faces_w", "above2", "p99_w", "p999_w", "rms_h")


def collect_w(out, save):
    """Measure the final cell-centred wind, independently of the face audit."""
    import numpy as np

    rows = []
    off = {}
    maps = {}

    def record(variant, result):
        arm, scale = variant
        mask = result.solid_mask
        w = np.where(mask, 0.0, result.velocity[..., 2])
        x = result.x + np.float64(result.origin[0])
        y = result.y + np.float64(result.origin[1])
        k, j, i = np.unravel_index(np.abs(w).argmax(), w.shape)
        if not np.all(np.isfinite(w)):
            raise ValueError("Nonfinite solved vertical velocity")
        if scale == "off":
            off[arm] = w
        row = dict(
            arm=arm,
            scale=scale,
            cells=np.count_nonzero(~mask),
            peak_x=x[i],
            peak_y=y[j],
            peak_z=result.z[k],
            max_w=np.max(np.abs(w)),
            above2=int(np.sum(np.abs(w) > 2)),
            max_delta=None,
            above2_delta=None,
            delta_x=None,
            delta_y=None,
            delta_z=None,
        )
        if arm in off:
            delta = np.abs(w - off[arm])
            k, j, i = np.unravel_index(delta.argmax(), delta.shape)
            row.update(
                max_delta=delta.max(),
                above2_delta=int(np.sum(delta > 2)),
                delta_x=x[i],
                delta_y=y[j],
                delta_z=result.z[k],
            )
            maps[f"{arm}_{scale}"] = delta.max(axis=0)
            if arm == "signed" and scale == PROFILES[-1]:
                np.savez_compressed(out / "vertical.npz", x=x, y=y, **maps)
        rows.append(row)
        save("solved-w.csv", rows)

    return record


def check_demo(out):
    import numpy as np
    from height_vortex import read

    path = out.parent / "mass-vortex/fields.npz"
    if path.is_file():
        with np.load(path) as old, np.load(out / "fields.npz") as current:
            for name in ("case_id", "x", "y", "heights", "shared", "sim", "gaps", "calm"):
                np.testing.assert_equal(current[name], old[name])
            for arm in ("original", "signed"):
                for key in ("100", "off", "skew25", "loop50"):
                    name = f"{arm}_{key}"
                    np.testing.assert_equal(current[name], old[name])
    audit = read(out, "audit-demo")
    for row in audit:
        raw = next(
            r for r in audit if r["arm"] == row["arm"] and r["scale"] == row["scale"].split("-")[0]
        )
        check_support(row, raw)


def check_support(row, raw):
    for key in ("loops", "cells", "faces_w"):
        if float(row[key]) != float(raw[key]):
            raise ValueError(f"Smoothing changed {key}")
    if not float(row["max_div"]) < 1e-5:
        raise ValueError("Nonconservative loop")


def ideal(select_variant, audit, save):
    """Trace whole columns at 1 m and two cross sections at three resolutions."""
    import mass_vortex

    mass_vortex.ideal(select_variant, audit, save, profiles=PROFILES)
    grid_test(select_variant, audit, save)


def grid_test(select_variant, audit, save):
    from itertools import product
    import numpy as np
    import sign_check as sign

    rows, sections = [], []
    for dx in (1.0, 2.0, 0.5):
        west = 74 if dx == 2 else 75
        # The two horizontal planes intersect the peak potential of each profile.
        # Include both integer levels at the coarse resolution for the skew profile.
        levels = sorted({round(8 / dx), int(9.25 / dx), int(np.ceil(9.25 / dx))})
        cells = list(
            product(
                range(int(west / dx), int((west + 20) / dx)), [int(99.5 / dx), int(153.5 / dx)], levels
            )
        )
        for profile in PROFILES[1:]:
            select_variant("signed", profile)
            trace = sign.street_trace(20, 30, cells=cells, resolution=dx, decisions=False)
            stats = audit()
            faces = {f["stage"]: np.asarray(f["faces"], float) for f in trace["frames"]}
            if profile == "off":
                projected = faces["projection"]
                base = faces["tall_buildings"]
            np.testing.assert_equal(faces["tall_buildings"], base)
            inc = faces["curl"] - base
            div = np.abs(np.diff(inc.reshape(-1, 3, 2), axis=-1).sum(axis=1) / dx).max()
            post = faces["projection"] - projected
            residual = np.abs(post - inc).max()
            print("Grid", dx, profile, stats["peak_w"], div, residual, flush=True)
            # Apply the same divergence criterion as the whole-domain native audit.
            assert div < 1e-5
            # A different stopping checkpoint changes the residual at 0.5 m.
            # Compare at the default velocity tolerance there, retaining the tighter
            # trace criterion on the coarser grids.
            np.testing.assert_allclose(post, inc, rtol=0, atol=2e-4 if dx >= 1 else 1e-3)
            rows.append(
                dict(dx=dx, scale=profile, max_cell_div=div, max_projection_change=residual, **stats)
            )
            for (i, j, k), w, w_post in zip(cells, inc[:, 4], post[:, 4], strict=True):
                sections.append(
                    dict(
                        dx=dx,
                        scale=profile,
                        x=(i + 0.5) * dx - west,
                        y=(j + 0.5) * dx,
                        z=k * dx,
                        w=w,
                        solved_delta=w_post,
                    )
                )
    save("grid.csv", rows)
    save("sections.csv", sections)


def check_scores(mode, out, run_path, measurements, save):
    """Match unsmoothed probes and isolate smoothing at each fixed sign and amplitude."""
    from dataclasses import asdict
    import json
    from aij import gates
    import sign_check as sign

    effects, audits = [], []
    for dx, specs in sign.plans(mode):
        for arm in sign.ARMS:
            controls = {}
            for scale in PROFILES:
                base = str(scale).split("-")[0]
                for spec in specs:
                    path = run_path(spec, arm, scale, out)
                    record = json.loads(path.read_text())
                    stats = record["curl"]
                    old = run_path(spec, arm, scale, out.parent / "mass-vortex")
                    matched = None
                    if old.is_file():
                        prior = json.loads(old.read_text())
                        matched = all(
                            record[k] == prior[k] for k in ("spec", "probes", "profile", "converged")
                        )
                        if not matched:
                            raise ValueError(f"Unmatched control {old}")
                    if scale == 1:
                        stats = dict.fromkeys(
                            ("loops", "cells", "max_div", "rms_div", "peak_h", "peak_w", *AUDIT_FIELDS)
                        )
                    else:
                        if scale == base:
                            controls[base, spec.key] = stats
                        check_support(stats, controls[base, spec.key])
                    audits.append(
                        dict(
                            dx=dx,
                            case=spec.case,
                            state=spec.state,
                            angle=spec.label,
                            arm=arm,
                            scale=scale,
                            matched=matched,
                            converged=record["converged"],
                            **stats,
                        )
                    )
                if scale in (1, "off") or mode == "velocity-d":
                    continue
                rows, _, _ = measurements(specs, arm, scale, record["fingerprint"], out)
                if scale == base:
                    controls[base] = rows
                    continue
                dev = [
                    (gates.instrument_view(controls[base][name]), gates.instrument_view(candidate))
                    for name, candidate in rows.items()
                    if candidate.case in ("D", "E") and candidate.instrument == "thermistor"
                ]
                assert len(dev) == 3
                delta = gates.benefit(dev)
                for key in ("q", "abs_bias"):
                    effects.append(dict(dx=dx, arm=arm, scale=scale, base=base, **asdict(delta[key])))
    save(f"{mode}-audit.csv", audits)
    if effects:
        save(f"{mode}-vs-raw.csv", effects)


def plot(out):
    if (out / "grid.csv").is_file():
        plot_grid(out)
    if (out / "vertical.npz").is_file():
        plot_vertical(out)
    if (out / "velocity-2m-benefit.csv").is_file():
        from height_vortex import plot_aij

        names = ["Legacy", "Off", "Loop raw", "Loop 2×", "Loop 1×", "Skew raw", "Skew 2×", "Skew 1×"]
        styles = {str(p): (name, None) for p, name in zip(PROFILES, names, strict=True)}
        plot_aij(out, profiles=PROFILES, styles=styles, mode="velocity-2m")


def plot_grid(out):
    import matplotlib.pyplot as plt
    import figures as f
    from height_vortex import read
    from vortex_check import style_axis

    fig = f.page(
        "Closing the vortex at a partial street end",
        "Two 16 m buildings, 20 m apart   /   signed projection   /   wind 30° north of east   /   skewed vortex",
        (14, 7.3),
    )
    left, right = fig.subplots(
        1, 2, gridspec_kw=dict(left=0.09, right=0.94, top=0.685, bottom=0.22, wspace=0.31)
    )
    sections = read(out, "sections")
    grid = read(out, "grid")
    for ax in (left, right):
        style_axis(ax)
    left.axhline(0, color=f.MUTED, lw=0.8)
    left.set_title("Vertical increment near the north end", loc="left", weight="bold", pad=12)
    right.set_title("Peak magnitude across the entire domain", loc="left", weight="bold", pad=12)
    for name, color, label in (
        ("skew25", f.ORANGE, "Unsmoothed"),
        ("skew25-2x", "#4768b1", "2× slope limit"),
        ("skew25-1x", f.TEAL, "1× slope limit"),
    ):
        subset = [
            r
            for r in sections
            if float(r["dx"]) == 1
            and float(r["y"]) == 153.5
            and float(r["z"]) == 9
            and r["scale"] == name
        ]
        left.plot(
            [float(r["x"]) for r in subset],
            [float(r["w"]) for r in subset],
            "o-",
            ms=4,
            lw=2,
            c=color,
            label=label,
        )
        maxima = {float(r["dx"]): float(r["peak_w"]) for r in grid if r["scale"] == name}
        y = [maxima[k] for k in (2, 1, 0.5)]
        right.plot(range(3), y, "o-", lw=2, ms=6, c=color)
        right.text(2.07, y[-1], f"{y[-1]:.2f}", color=color, weight="bold", va="center")
    left.set(
        xlim=(0, 20),
        xticks=[0, 5, 10, 15, 20],
        ylabel="Added vertical velocity (m/s)",
        xlabel="Distance from west wall (m)",
    )
    right.set_xticks(range(3), ["2", "1", "0.5"])
    right.set(xlim=(-0.12, 2.4), ylim=(0, 16), xlabel="Grid spacing (m)", ylabel="Maximum |Δw| (m/s)")
    fig.legend(
        *left.get_legend_handles_labels(),
        loc="center left",
        bbox_to_anchor=(0.075, 0.776),
        ncol=3,
        frameon=False,
    )
    f.note(
        fig,
        "The left section is 9 m above ground and 6.5 m from the north end on the 1 m grid. Positive values indicate upward flow.\nThe 1× taper spreads the updraft across several cells. Its peak stays near 1.3 m/s as the grid is refined.",
    )
    fig.savefig(out / "grid.png", dpi=160)
    plt.close(fig)


def plot_vertical(out):
    import json
    import numpy as np
    from matplotlib import pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from height_vortex import read
    import figures as f

    case = json.loads((out.parent / "case.json").read_text())
    fig = f.page(
        "Where smoothing changes the vertical wind",
        "Flat LOD1 demo   /   signed skewed vortex   /   maximum absolute change from vortex off in each column after projection",
        (14.5, 7.6),
    )
    axes = fig.subplots(
        1, 3, gridspec_kw=dict(left=0.05, right=0.95, top=0.745, bottom=0.22, wspace=0.045)
    )
    cmap = LinearSegmentedColormap.from_list(
        "vertical", ["#f5f4ed", "#97d3c9", "#337a89", "#193b5e", "#be4931", "#f19333"]
    )
    norm = Normalize(0, 3)
    records = {r["scale"]: r for r in read(out, "solved-w") if r["arm"] == "signed"}
    with np.load(out / "vertical.npz") as data:
        x, y = data["x"], data["y"]
        case["roi"] = [x[0] - 0.5, y[0] - 0.5, x[-1] + 0.5, y[-1] + 0.5]
        for ax, scale, label in zip(
            axes,
            ("skew25", "skew25-2x", "skew25-1x"),
            ("Unsmoothed", "2× slope limit", "1× slope limit"),
            strict=True,
        ):
            f.map_image(ax, case, data["signed_" + scale], 0, cmap, norm)
            r = records[scale]
            ax.set_title(label, loc="left", weight="bold", pad=10)
            ax.set_xlabel(
                f"{int(r['above2_delta']):,} cells above 2 m/s    ·    peak {float(r['max_delta']):.2f} m/s",
                labelpad=9,
            )
    f.scale_bar(axes[0], (x[0], x[-1], y[0], y[-1]), 50)
    f.colorbar(
        fig,
        [0.065, 0.118, 0.355, 0.014],
        cmap,
        norm,
        [0, 0.5, 1, 1.5, 2, 2.5, 3],
        "Peak |Δw| in the column (m/s)",
    )
    fig.text(
        0.49,
        0.082,
        "Each map covers the full 290 × 290 m domain. Counts use all fluid cells.\nThe colours isolate the vortex’s contribution to the solved vertical wind.",
        color=f.MUTED,
        linespacing=1.5,
    )
    fig.savefig(out / "vertical.png", dpi=160)
    plt.close(fig)
