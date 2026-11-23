"""Archived turbulence-domain regeneration control (needs docs/data)."""
import hashlib
import json
from pathlib import Path

import pytest

pytestmark = [pytest.mark.archive, pytest.mark.evidence]


def test_regeneration_control_has_archived_sources_and_converged_runs():
    study = Path(__file__).resolve().parents[1]/"docs/data/turbulence-domain"
    record = json.loads((study/"control.json").read_text())
    assert record["passed"] and record["fine_band_operands_identical"]
    assert record["preserved_control_prefix_identical"]
    for name,digest in record["source_sha256"].items():
        assert hashlib.sha256((study/"sources"/name).read_bytes()).hexdigest() == digest
    assert all(run["converged"] for run in record["runs"].values())
    for comparison in record["comparisons"]:
        assert comparison["fluid_points"] > 1000
        assert comparison["p95_abs_delta_K"] <= record["targets"]["p95_abs_delta_K"]
        assert comparison["peak_relative_difference"] <= record["targets"]["peak_relative_difference"]
