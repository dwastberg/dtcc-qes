"""Archived research witnesses for the geometry check (needs research/unified_v2)."""
import json
from pathlib import Path

import numpy as np
import pytest

from dtcc_qes.geometry import _raster_labels

pytestmark = pytest.mark.archive


def test_prior_e_coarsening_witnesses_are_preserved():
    patches=json.loads((Path(__file__).parents[1]/'research/unified_v2/prior_geometry_witnesses.json').read_text())
    for witness in patches:
        actual=_raster_labels(np.asarray(witness['fine_fluid_patch'],bool))
        assert actual.max() == witness['components']
        assert actual.max() > 1  # one represented coarse-fluid cell joins these fine components
