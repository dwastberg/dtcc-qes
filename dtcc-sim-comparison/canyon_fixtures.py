"""Freeze prototype outputs as test fixtures for the integrated canyon package (plan phase 1).

Builds the prototype from the pinned revision (canyon_components.PROTOTYPE_REVISION), runs
the idealized street at 2 m for the four combinations of tangent and circulation, and
writes four cell-centre layers around the gap to tests/fixtures/reference/canyon_package/.
From the repository root:

    .venv/bin/python dtcc-sim-comparison/canyon_fixtures.py
"""

import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = HERE.parent / "tests" / "fixtures" / "reference" / "canyon_package"

# (prototype arm, prototype scale) -> (along_street_projection, canyon_vortex)
COMBINATIONS = {
    ("original", 1.0): ("legacy", "legacy"),
    ("signed", 1.0): ("signed", "legacy"),
    ("original", "skew25-1x"): ("legacy", "closed_loop_v1"),
    ("signed", "skew25-1x"): ("signed", "closed_loop_v1"),
}
ANGLES = (30.0, 0.0)
RESOLUTION = 2.0
LAYERS = (1.0, 5.0, 9.0, 13.0)  # cell centres on the uniform 2 m grid
X_RANGE = (104.0, 136.0)
Y_RANGE = (50.0, 190.0)


def window(result):
    """Cell-centre velocity on the fixture layers and the gap window, in world metres."""
    x = result.x + float(result.origin[0])
    y = result.y + float(result.origin[1])
    i = np.flatnonzero((x > X_RANGE[0]) & (x < X_RANGE[1]))
    j = np.flatnonzero((y > Y_RANGE[0]) & (y < Y_RANGE[1]))
    k = np.array([int(np.argmin(np.abs(result.z - z))) for z in LAYERS])
    np.testing.assert_allclose(result.z[k], LAYERS, atol=1e-6)
    velocity = np.asarray(result.velocity)[np.ix_(k, j, i)]
    return x[i], y[j], result.z[k], velocity.astype(np.float32)


def run(case, extension):
    from dtcc_qes import wind

    from case import flat_city
    from solvers import qes_profile

    with wind.prepare(
        flat_city(case),
        qes_profile(case, resolution=RESOLUTION),
        resolution=RESOLUTION,
        bounds=tuple(case["domain"]),
        terrain=case["domain"][2],
        footprints=wind.Footprints(fallback="tallest"),
        height_policy="allow_estimated",
        solver=wind.Solver(raise_on_failure=True),
    ) as model:
        result = model.run(qes_profile(case, resolution=RESOLUTION))
        if not result.diagnostics.converged:
            raise RuntimeError("Unconverged fixture run")
        return result


def main():
    import canyon_components
    import mass_vortex
    import reference_cases as rc
    import sign_check as sign
    from solvers import qes_profile
    from vortex_check import audit, select

    arrays, audits, axes, cases = {}, {}, None, {}
    with tempfile.TemporaryDirectory(prefix="qes-fixture-") as temp:
        extension = canyon_components.build_experiment(Path(temp), prepare_copy=mass_vortex.prepare_copy)
        os.environ["QES_CURL_AUDIT"] = str(Path(temp) / "audit.txt")
        sign.load_extension(extension)
        for angle in ANGLES:
            case = rc.street_case(angle)
            profile = qes_profile(case, resolution=RESOLUTION)
            cases[f"{angle:+g}"] = dict(
                domain=case["domain"],
                buildings=case["buildings"],
                profile=profile.to_dict(),
            )
            for (arm, scale), (along, vortex) in COMBINATIONS.items():
                select(arm, scale)
                result = run(case, extension)
                x, y, z, velocity = window(result)
                if axes is None:
                    axes = dict(x=x, y=y, z=z)
                name = f"a{angle:+g}_{along}_{vortex}"
                arrays[name] = velocity
                audits[name] = audit()
                print(name, velocity.shape, audits[name].get("loops", ""), flush=True)
    TARGET.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(TARGET / "street_2m.npz", **axes, **arrays)
    provenance = dict(
        source="dtcc-sim-comparison/canyon_fixtures.py",
        prototype_revision=canyon_components.PROTOTYPE_REVISION,
        case="reference_cases.street_case(angle)",
        resolution=RESOLUTION,
        layers_m=list(LAYERS),
        x_range=list(X_RANGE),
        y_range=list(Y_RANGE),
        cases=cases,
        combinations={f"{a}/{s}": list(v) for (a, s), v in COMBINATIONS.items()},
        audits=audits,
    )
    (TARGET / "street_2m.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("Saved", TARGET)


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
