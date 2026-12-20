#!/usr/bin/env python3
"""Solve the shared flat-ground wind case and export sim.npz for the QES comparison."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np


def case_id(case):
    return hashlib.sha256(json.dumps(case, sort_keys=True).encode()).hexdigest()


def flat_city(case):
    from dtcc_core.model import Bounds, Building, City, GeometryType, Raster, Surface, Transform

    city = City(transform=Transform(srs=case["crs"]))
    xmin, ymin, ground, xmax, ymax, _ = case["domain"]
    # DTCC mesh generation obtains its outer rectangle from the terrain raster.
    raster = Raster(
        data=np.full((ymax - ymin, xmax - xmin), ground, dtype=np.float32),
        crs=case["crs"],
        nodata=-9999.0,
    )
    raster.set_bounds(Bounds(xmin=xmin, ymin=ymin, xmax=xmax, ymax=ymax))
    city.add_terrain(raster)
    for i, solid in enumerate(case["buildings"]):
        height = solid["height"]
        building = Building(id=f"solid-{i}")
        building.estimated_height = height
        building.ground_height = ground
        # Core uses the LOD0 surface elevation as the roof when building the shell.
        rings = [np.column_stack((ring, np.full(len(ring), ground + height))) for ring in solid["rings"]]
        building.add_geometry(Surface(vertices=rings[0], holes=rings[1:]), GeometryType.LOD0)
        city.add_building(building)
    return city


def save_npz(path, **arrays):
    # Publish only complete volumes, including when a prior run already exists.
    with NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        np.savez_compressed(tmp_path, **arrays)
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)


def export_sim(case, directory, mesh_size=12.5, *, solver_output=None, petsc_options=None):
    from dtcc_core import datasets
    from dtcc_sim import NavierStokesParameters, NavierStokesSolver

    if not np.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("The maximum mesh size must be positive and finite.")
    directory.mkdir(parents=True, exist_ok=True)
    xmin, ymin, ground, xmax, ymax, top = case["domain"]
    wind = case["wind"]
    city = flat_city(case)
    mesh = datasets.city_volume_mesh.build_from_city(
        city,
        bounds=[xmin, ymin, xmax, ymax],
        lod="lod1",
        domain_height=top - ground,
        max_mesh_size=mesh_size,
        min_building_detail=0.5,
        min_building_area=0.0,
        boundary_face_markers=True,
    )
    # This city was constructed in projected coordinates with a synthetic flat base.
    vertices = np.asarray(mesh.vertices, dtype=np.float64)
    if not (
        np.allclose(vertices.min(axis=0), [xmin, ymin, ground], rtol=0, atol=1e-4)
        and np.allclose(vertices.max(axis=0), [xmax, ymax, top], rtol=0, atol=1e-4)
    ):
        raise ValueError("Generated mesh extents differ from the shared domain.")
    ground_faces = mesh.boundary_faces[np.asarray(mesh.boundary_markers) == -1]
    if not len(ground_faces) or not np.allclose(vertices[ground_faces, 2], ground, rtol=0, atol=1e-4):
        raise ValueError("Generated mesh is missing the prescribed flat ground.")
    params = NavierStokesParameters(
        wind_speed=wind["speed"],
        wind_dir_deg=wind["direction"],
        u_ref_height=wind["reference_height"],
        z0=wind["roughness_length"],
        wall_function_height=wind["wall_function_height"],
        turbulence_model="mixing_length",
        wall_model="log_law",
        inlet_profile="log_law",
        side_top_boundary="slip",
        grad_div_gamma=3.0,
        backflow_beta=2.0,
        # Only passed when set: any value disables dtcc-sim's adaptive Newton linear tolerance.
        **({"petsc_options": dict(petsc_options)} if petsc_options else {}),
    )
    solver = NavierStokesSolver(mesh=mesh, mesh_crs=case["crs"], params=params, output_dir=solver_output)
    result = solver.simulate()
    velocity = next(field for field in result.fields if field.name == "velocity")
    if velocity.association != "vertex" or velocity.dim != 3:
        raise ValueError("Expected three velocity components at mesh vertices.")
    path = directory / "sim.npz"
    diagnostics = dict(getattr(result, "simulation_diagnostics", None) or {})
    diagnostics["petsc_options_override"] = dict(petsc_options) if petsc_options else None
    save_npz(
        path,
        case_id=case_id(case),
        vertices=result.vertices,
        cells=result.cells,
        velocity=np.asarray(velocity.values).reshape(len(vertices), 3),
        mesh_max_size=mesh_size,
        diagnostics=json.dumps(diagnostics, default=str),
    )
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "case",
        type=Path,
        nargs="?",
        default=Path(__file__).with_name("case.json"),
        help="Shared case snapshot (default: case.json beside this script)",
    )
    parser.add_argument(
        "--output-dir", type=Path, help="Where to write sim.npz (default: beside the case file)"
    )
    parser.add_argument(
        "--mesh-size",
        type=float,
        default=12.5,
        help="Maximum tetrahedral mesh size in metres (default: 12.5)",
    )
    args = parser.parse_args()
    case_path = args.case.expanduser().resolve()
    if not case_path.is_file():
        parser.error(f"Missing {case_path}. Copy case.json from the QES comparison work directory.")
    directory = args.output_dir.expanduser().resolve() if args.output_dir else case_path.parent
    case = json.loads(case_path.read_text())
    path = export_sim(case, directory, args.mesh_size)
    print(f"Exported {path}. Copy this file back to the QES work directory containing case.json.")


if __name__ == "__main__":
    main()
