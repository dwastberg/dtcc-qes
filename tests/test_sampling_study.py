"""Archived study parity: the public sampler against the native vertical-grid study (needs docs/data)."""
import gzip
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pytest

from dtcc_qes import _qes, wind

pytestmark = [pytest.mark.archive, pytest.mark.evidence]


@pytest.mark.usefixtures("dtcc_logger")
@pytest.mark.parametrize("spacing", ["0.5", "stretched"])
def test_public_sampler_matches_current_native_study(spacing):
    from dtcc_core.model import Building, City, GeometryType, Surface

    archive = Path(__file__).parents[1] / "docs/data/vertical-grid-gate/raw.json.gz"
    runs = json.loads(gzip.decompress(archive.read_bytes()))["runs"]
    reference = next(r for r in runs if r["geometry"] == "tower" and r["direction"] == 270
                     and r["grid"] == spacing)
    root = Path(__file__).parents[1]
    executable = Path(os.environ.get("DTCC_QES_STUDY_EXECUTABLE",
        root/"build"/("openmp" if _qes.openmp_enabled else "serial")/"vertical_grid_study"))
    if not executable.exists():
        pytest.skip("Build the native vertical_grid_study target for sampler parity")
    # Sampling parity needs the same finite iterate, not a converged reference.
    # Compare the current red/black trajectory in both builds; retain archived
    # grid operands without claiming its old lexicographic field is unchanged.
    current = json.loads(subprocess.check_output([str(executable),"tower",spacing,"270","8"],
        env=os.environ | {"DTCC_QES_STUDY_ORDER": "red_black"}, text=True, timeout=30))
    assert current["backend"] == ("openmp_red_black" if _qes.openmp_enabled else "serial_red_black")
    np.testing.assert_array_equal(current["z_faces"],reference["z_faces"])
    checkpoint = current["checkpoints"][0]
    city = City()
    for y in (22, 42):
        for x in (22, 42):
            b = Building(id=f"{x}-{y}")
            b.measured_height = 24 if x == y == 42 else 8
            b.add_geometry(Surface(vertices=np.array([[x,y,0], [x,y+12,0],
                [x+12,y+12,0], [x+12,y,0]], dtype=float)), GeometryType.LOD0)
            city.add_building(b)
    result = wind.run(city, speed=5, direction=270, resolution=2, bounds=(0,0,0,80,80,64), vertical_grid=wind.VerticalGrid.from_faces(reference["z_faces"]), solver=wind.Solver(tolerance=float(np.finfo(np.float32).eps), max_iterations=checkpoint["iterations"]))
    assert result.diagnostics.iterations == checkpoint["iterations"]
    sample = result.sample(1.5, method="linear")
    expected = np.array([v if v is not None else [np.nan]*3 for v in checkpoint["velocity"]])
    np.testing.assert_array_equal(sample.valid[1:-1,1:-1].ravel(), np.isfinite(expected).all(axis=1))
    np.testing.assert_allclose(sample.velocity[1:-1,1:-1].reshape(-1,3), expected,
                               rtol=0, atol=6e-10, equal_nan=True)
