"""Evidence stays deterministic for NumPy and immutable metadata."""
from dataclasses import dataclass
import json
from types import MappingProxyType

import numpy as np

from tools.experiment_tools.evidence import clean, digest, file_hash, write_json


def test_dataclass_and_numpy_evidence_is_canonical_and_hashable(tmp_path):
    @dataclass(frozen=True)
    class Capture:
        values: np.ndarray
        metadata: object

    value = Capture(np.array([1., np.nan]), MappingProxyType({'valid': np.bool_(True)}))
    expected = dict(values=[1., None], metadata=dict(valid=True))
    assert clean(value) == expected and digest(value) == digest(expected)
    path = tmp_path / 'evidence.json'
    write_json(path, value)
    assert json.loads(path.read_text()) == expected
    original = file_hash(path)
    write_json(path, dict(metadata=expected['metadata'], values=expected['values']))
    assert file_hash(path) != original
    assert digest(json.loads(path.read_text())) == digest(value)
