"""Integrity of the embedded-physics turbulence fixtures (audited-physics/), the regression pins of
test_turbulence.py."""
import json
import hashlib
from dataclasses import asdict

import numpy as np
import pytest

from fixtures.turbulence_cases import CASES
from fixtures.turbulence_reference import DIRECTORY


@pytest.mark.parametrize("backend", ["serial", "openmp"])
@pytest.mark.parametrize("spec", CASES.values(), ids=CASES)
def test_physics_reference_provenance(backend, spec):
    path = DIRECTORY / "audited-physics" / backend / f"{spec.case.name}.npz"
    metadata = json.loads(path.with_suffix(".json").read_text())
    assert metadata["schema_version"] == 2
    assert metadata["baseline"] == "audited-physics"
    assert metadata["generator"] == "embedded WindRunner"
    assert metadata["case_definition"] == json.loads(json.dumps(asdict(spec)))
    assert not metadata.get("solver_policy_build_supported")  # archives from before pedestrian-v1's removal
    assert not metadata["grid_relaxation"]
    assert metadata["stop_rule"] == "multiplier_change"
    assert metadata["toolchain"]["openmp_enabled"] == (backend == "openmp")
    assert metadata["solver_summary"]["converged"]
    assert metadata["archive_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert len(metadata["executable_sha256"]) == 64
    # The recorded source hashes are provenance, not a gate: comparing them with the checkout would fail on
    # every native edit, even one that leaves the fields unchanged.
    assert metadata["sources"] and len(metadata["native_identity"]) == 64
    with np.load(path) as reference:
        computed = reference["computed"].astype(bool)
        np.testing.assert_array_equal(computed, reference["state"] > 0)
        for name in ("stress", "tke", "co_eps", "mixing_length"):
            assert reference[name].dtype == np.float32
            assert np.isfinite(reference[name]).all()
            assert np.all(reference[name][~computed] == 0)
