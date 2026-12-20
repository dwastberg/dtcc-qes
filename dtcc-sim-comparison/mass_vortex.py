"""Experimental closed circulation on the native staggered grid. Flat ground only."""

import os
from pathlib import Path

PROFILES = (1.0, "off", "loop25", "loop50", "skew25")


def select(profile):
    os.environ["QES_CURL"] = {"off": "0", "loop25": "0.25", "loop50": "0.5", "skew25": "0.25"}[profile]
    if profile == "skew25":
        os.environ["QES_SKEW"] = "1"


def replace_once(text, marker, replacement):
    if text.count(marker) != 1:
        raise RuntimeError(f"Check temporary patch location {marker}")
    return text.replace(marker, replacement)


def prepare_copy(core):
    """Instrument the temporary copy only. Collect the last value on each face."""
    header = core / "winds/WINDSGeneralData.h"
    anchor = "  std::vector<float> canyonWidthU"
    header.write_text(
        "#include <map>\n"
        + replace_once(
            header.read_text(),
            anchor,
            "  struct ExperimentEdge { double psi, w, h, limit; };\n  std::map<long, ExperimentEdge> experimentEdges;\n"
            + anchor,
        )
    )
    street = core / "winds/StreetCanyon.cpp"
    source = street.read_text()
    anchor = "            const float cos_along = std::cos(along_dir);"
    source = replace_once(
        source,
        anchor,
        """
            const char *amplitude = std::getenv("QES_CURL");
            const double speed = cross_vel_mag;
            if (amplitude) cross_vel_mag = 0.f;
            const auto collect = [&](long f, int axis, double normal, double r) {
              if (!amplitude) return;
              const double H = WGD->domain.z_face[k_ref];
              const double t = WGD->domain.z_face[k] / H;
              const double shape = t * (1.-t) * (std::getenv("QES_SKEW") ? 1.+t : 1.);
              const double lateral = std::max(0., 4.*r*(1.-r));
              const double size = std::atof(amplitude) * speed * normal;
              const double mag = std::abs(size) * std::min(H, double(s));
              const double psi = size * lateral * std::min(H, double(s)) * shape;
              // Maximum derivatives of the continuous lateral and vertical profiles.
              WGD->experimentEdges[2*f+axis] = {psi, 4.*mag*shape/s,
                  mag*(std::getenv("QES_SKEW") ? 2. : 1.)/H, 0.};
            };
"""
        + anchor,
    )
    for axis, component in enumerate("uv"):
        anchor = f"                if (!WGD->canyonWidth{component.upper()}.empty())"
        source = replace_once(
            source,
            anchor,
            f"                collect(icell_face,{axis},cos_cross,x_norm);\n" + anchor
            if not axis
            else f"                collect(icell_face,{axis},sin_cross,x_norm);\n" + anchor,
        )
    street.write_text("#include <algorithm>\n" + source)
    runner = core / "dtcc/wind_runner.cpp"
    source = runner.read_text()
    anchor = "  data.applyParametrizations([&](const char *name) {"
    source = replace_once(source, anchor, "  data.experimentEdges.clear();\n" + anchor)
    anchor = "  const solver::LayerRange centered_layers = extract_layer >= 0"
    source = replace_once(
        source,
        anchor,
        """
  if (std::getenv("QES_CURL")) {
    apply_curl(data,*state.poisson);
    if (trace_recorder) trace_recorder->frame("curl");
    data.experimentEdges.clear();
  }
"""
        + anchor,
    )
    anchor = "namespace dtcc_qes {"
    runner.write_text(replace_once(source, anchor, '#include "experimental_curl.h"\n' + anchor))
    for name in ("experimental_curl.h", "smooth_edges.h"):
        (core / "dtcc" / name).write_text(Path(__file__).with_name(name).read_text())


def check_increment(delta):
    """Independent 1 m grid flux checks on whole columns of staggered face data."""
    import numpy as np

    div = np.diff(delta, axis=-1).sum(axis=-2)
    through = delta[:, :, :2].sum(axis=1)
    np.testing.assert_allclose(div, 0, atol=2e-6)
    np.testing.assert_allclose(through, 0, atol=2e-6)
    np.testing.assert_equal(delta[:, 0, 2, 0], 0)
    np.testing.assert_equal(delta[:, -1, 2, 1], 0)
    np.testing.assert_allclose(delta[:, :, 1], 0, atol=2e-6)
    return np.abs(div).max(), np.abs(through).max()


def ideal(select_variant, audit, save, profiles=PROFILES):
    """Compare the increment before and after projection against the paired off run."""
    import numpy as np
    from itertools import product
    import sign_check as sign

    cells = list(product(range(83, 87), range(97, 103), range(16)))

    rows = []
    for angle in (30, -30, 0):
        for arm in sign.ARMS:
            for profile in profiles[1:]:
                select_variant(arm, profile)
                trace = sign.street_trace(20, angle, cells=cells)
                stats = audit()
                faces = {
                    f["stage"]: np.asarray(f["faces"], float).reshape(-1, 16, 3, 2)
                    for f in trace["frames"]
                }
                if profile == "off":
                    base = faces["tall_buildings"]
                    projected = faces["projection"]
                    np.testing.assert_equal(base, faces["curl"])
                    assert stats["loops"] == 0
                np.testing.assert_equal(base, faces["tall_buildings"])
                delta = faces["curl"] - base
                div, through = check_increment(delta)
                after = faces["projection"] - projected
                residual = np.max(np.abs(after - delta))
                if profile != "off":
                    assert stats["loops"] > 0
                    assert delta[:, 1, 0].mean() < 0 < delta[:, 10, 0].mean()
                print(angle, arm, profile, div, through, residual, flush=True)
                np.testing.assert_allclose(after, delta, rtol=0, atol=1e-4)
                for z in (1.75, 5, 10):

                    def at_height(field):
                        levels = field.mean(axis=(0, 3))
                        return [np.interp(z, np.arange(16) + 0.5, v) for v in levels.T]

                    rows.append(
                        dict(
                            angle=angle,
                            arm=arm,
                            scale=profile,
                            height_m=z,
                            delta_u=at_height(delta)[0],
                            delta_u_solved=at_height(after)[0],
                            u=at_height(faces["projection"])[0],
                            v=at_height(faces["projection"])[1],
                            max_cell_div=div,
                            max_column_flux=through,
                            max_projection_change=residual,
                            **stats,
                        )
                    )
    save("ideal.csv", rows)


def section(select_variant, audit, save):
    """Trace the peak vertical increment near mid-height across the entire ideal street."""
    import numpy as np
    from itertools import product
    import sign_check as sign

    rows = []
    for angle in (30, 0):
        for profile, level in (("skew25", 9), ("loop50", 8)):
            select_variant("signed", profile)
            block = []
            for x in range(75, 95, 4):
                cells = list(product(range(x, x + 4), range(40, 160), [level]))
                trace = sign.street_trace(20, angle, cells=cells)
                stats = audit()
                faces = {f["stage"]: np.asarray(f["faces"], float) for f in trace["frames"]}
                delta = faces["curl"] - faces["tall_buildings"]
                for (i, j, k), w in zip(cells, delta[:, 4], strict=True):
                    block.append(dict(angle=angle, scale=profile, x=i + 0.5, y=j + 0.5, z=k, w=w))
            peak = max(block, key=lambda row: abs(row["w"]))
            print(peak, stats, flush=True)
            np.testing.assert_allclose(abs(peak["w"]), stats["peak_w"], atol=2e-6)
            rows.extend(block)
    save("section.csv", rows)


def audit_runs(mode, out, run_path, save):
    """Report support, mass balance and matching archived controls for each run."""
    import json
    import sign_check as sign

    rows = []
    for dx, specs in sign.plans(mode):
        for spec in specs:
            for arm in sign.ARMS:
                for scale in PROFILES:
                    record = json.loads(run_path(spec, arm, scale, out).read_text())
                    stats = record["curl"]
                    if scale == "off":
                        assert not any(stats.values())
                    if stats:
                        assert stats["max_div"] < 1e-5
                    fixed_match = archived = None
                    if scale in (1, "off"):
                        fixed = run_path(spec, arm, 1 if scale == 1 else 0, out.parent / "vortex-check")
                        if fixed.is_file():
                            old = json.loads(fixed.read_text())
                            fixed_match = all(
                                record[k] == old[k] for k in ("spec", "arm", "probes", "profile")
                            )
                            if not fixed_match:
                                raise ValueError(f"Different control in {fixed}")
                    if scale == 1 and arm == "original":
                        path = (
                            sign.HERE.parent
                            / "validation/output/defaults/runs"
                            / spec.case
                            / (spec.key + ".json")
                        )
                        if path.is_file():
                            old = json.loads(path.read_text())
                            archived = record["probes"]["velocity"] == old["probes"]["velocity"]
                            if not archived:
                                raise ValueError(f"Different production velocities in {path}")
                    row = dict(
                        case=spec.case,
                        state=spec.state,
                        angle=spec.label,
                        dx=dx,
                        arm=arm,
                        scale=scale,
                        converged=record["converged"],
                        fixed_match=fixed_match,
                        archived=archived,
                    )
                    for key in ("loops", "cells", "max_div", "rms_div", "peak_h", "peak_w"):
                        row[key] = stats.get(key)
                    rows.append(row)
    save(f"{mode}-audit.csv", rows)


def compare_demo(out, save):
    """Check earlier controls and compare direction with the taper on a shared mask."""
    import numpy as np
    from report import direction_from

    fixed = out.parent / "vortex-check/fields.npz"
    height = out.parent / "height-vortex/fields.npz"
    rows = []
    with np.load(out / "fields.npz") as data:
        if fixed.exists():
            with np.load(fixed) as control:
                np.testing.assert_equal(control["case_id"], data["case_id"])
                for arm in ("original", "signed"):
                    for new, old in (("100", "100"), ("off", "0")):
                        np.testing.assert_equal(data[f"{arm}_{new}"], control[f"{arm}_{old}"])
        if not height.exists():
            return
        with np.load(height) as previous:
            for k in (
                "case_id",
                "x",
                "y",
                "heights",
                "shared",
                "sim",
                "gaps",
                "calm",
                "signed_100",
                "original_100",
            ):
                np.testing.assert_equal(previous[k], data[k])
            taper = previous["signed_half-linear"]
        fields = {key: data[key] for key in ("original_100", "signed_off", "signed_skew25")}
        fields["signed_half-linear"] = taper
        sim = data["sim"]
        ok = data["shared"] & (data["gaps"] > 0)
        moving = ok.copy()
        for field in (sim, *fields.values()):
            moving &= np.linalg.norm(field, axis=-1) >= data["calm"]
        for key, field in fields.items():
            angles = np.abs((direction_from(field) - direction_from(sim) + 180) % 360 - 180)
            for k, z in enumerate(data["heights"]):
                a = angles[k, moving[k]]
                q, s = field[k, ok[k]], sim[k, ok[k]]
                rows.append(
                    dict(
                        variant=key,
                        height_m=z,
                        n=len(a),
                        median_deg=np.median(a),
                        p90_deg=np.percentile(a, 90),
                        vector_rmse=np.sqrt(np.mean(np.sum((q - s) ** 2, axis=1))),
                        speed_mae=np.mean(np.abs(np.linalg.norm(q, axis=1) - np.linalg.norm(s, axis=1))),
                    )
                )
    save("taper-comparison.csv", rows)


def plot(out):
    from height_vortex import plot_maps, plot_aij

    plot_maps(
        out,
        panels=[
            ("sim", "dtcc-sim"),
            ("original_100", "QES production"),
            ("signed_off", "Signed · vortex off"),
            ("signed_skew25", "Signed · skew 0.25"),
        ],
        caption="The two right panels isolate the closed circulation.\nThe strongest changes occur at 1.75 and 5 m.",
    )
    if (out / "section.csv").exists():
        plot_section(out)
    for mode in ("velocity-2m", "2m"):
        if (out / (mode + "-benefit.csv")).exists():
            plot_aij(out, profiles=PROFILES, styles=STYLES, mode=mode)
            break


STYLES = {
    "1.0": ("Legacy", "#777777"),
    "off": ("Off", "#637485"),
    "loop25": ("Loop 0.25", "#7b5199"),
    "loop50": ("Loop 0.50", "#3266a0"),
    "skew25": ("Skew 0.25", "#00766f"),
}


def plot_section(out):
    from matplotlib import pyplot as plt
    import figures as f
    from height_vortex import read
    from vortex_check import style_axis
    import numpy as np

    fig = f.page(
        "Where the circulation closes",
        "Two 16 m buildings, 20 m apart   /   signed projection   /   wind 30° north of east   /   1 m grid",
        (14, 7.2),
    )
    left, right = fig.subplots(
        1, 2, gridspec_kw=dict(left=0.095, right=0.944, top=0.72, bottom=0.275, wspace=0.31)
    )
    for ax in (left, right):
        style_axis(ax)
    left.axvline(0, lw=1, color=f.INK)
    left.set_title("Eastward increment at street centre", loc="left", weight="bold", pad=14)
    ideal = read(out, "ideal")
    for profile in PROFILES[2:]:
        data = [
            r for r in ideal if r["angle"] == "30" and r["arm"] == "signed" and r["scale"] == profile
        ]
        name, c = STYLES[profile]
        heights = [float(r["height_m"]) for r in data]
        left.plot(
            [float(r["delta_u"]) for r in data],
            heights,
            "o-",
            ms=10,
            markerfacecolor="none",
            lw=2,
            c=c,
            label=name,
        )
        left.scatter([float(r["delta_u_solved"]) for r in data], heights, s=13, color=c)
    left.set(
        yticks=[1.75, 5, 10],
        ylabel="Height (m)",
        xlabel="Eastward velocity change (m/s)",
        ylim=(0.7, 11),
    )
    left.legend(ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.305), frameon=False)
    right.axhline(0, lw=1, color=f.INK)
    right.set_title("Vertical increment at 9 m · skew 0.25", loc="left", weight="bold", pad=14)
    section = read(out, "section")
    for y, c, name in [(153.5, f.ORANGE, "6.5 m from north end"), (99.5, f.TEAL, "Mid-street")]:
        d = np.array(
            [
                [float(r["x"]) - 75, float(r["w"])]
                for r in section
                if r["angle"] == "30" and r["scale"] == "skew25" and float(r["y"]) == y
            ]
        )
        right.plot(*d.T, "o-", lw=2, ms=5, c=c, label=name)
        j = np.argmax(d[:, 1])
        if y > 100:
            right.annotate(
                f"+{d[j, 1]:.2f} m/s",
                d[j],
                xytext=(12, -2),
                textcoords="offset points",
                weight="bold",
                c=c,
                va="center",
            )
    right.set(
        xlim=(0, 20),
        xticks=[0, 5, 10, 15, 20],
        ylim=(-2, 8.5),
        ylabel="Vertical velocity change (m/s)",
        xlabel="Distance from west wall (m)",
    )
    right.legend(ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.305), frameon=False)
    f.note(
        fig,
        "Circles show the added flow before projection. Dots show the difference from the solved no-vortex control. Both coincide at this scale.\nNear the north end, the active region starts partway across the street. The circulation closes through a single column there.",
    )
    fig.savefig(out / "conservation.png", dpi=160)
    plt.close(fig)
