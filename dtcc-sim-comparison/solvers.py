"""Generate full velocity volumes. Each entry point imports only its own solver."""

from dataclasses import asdict
import json

import numpy as np

from case import HEIGHTS, case_id, flat_city, inlet_speed, save_npz


def qes_profile(case, *, resolution=1.0):
    from dtcc_qes import wind

    settings = case["wind"]
    depth = case["domain"][5] - case["domain"][2]
    centres = np.arange(resolution / 2, depth, resolution)
    heights = np.unique(np.r_[centres, HEIGHTS, settings["reference_height"], depth])
    return wind.MeasuredProfile(
        heights,
        inlet_speed(heights, settings),
        direction=settings["direction"],
        reference_height=settings["reference_height"],
        roughness_length=settings["roughness_length"],
        above="error",
    )


def run_qes(case, directory):
    from dtcc_qes import wind

    result = wind.run(
        flat_city(case),
        qes_profile(case),
        resolution=1.0,
        bounds=tuple(case["domain"]),
        terrain=case["domain"][2],
        footprints=wind.Footprints(fallback="tallest"),
        height_policy="allow_estimated",
        solver=wind.Solver(raise_on_failure=True),
    )
    save_npz(
        directory / "qes.npz",
        case_id=case_id(case),
        x=result.x + np.float64(result.origin[0]),
        y=result.y + np.float64(result.origin[1]),
        z=result.z,
        velocity=result.velocity,
        fluid=~result.solid_mask,
        diagnostics=json.dumps(asdict(result.diagnostics), allow_nan=False),
    )


def run_sim(case, directory, mesh_size):
    from export_dtcc_sim import export_sim

    export_sim(case, directory, mesh_size, solver_output=str(directory / "sim-solver"))
