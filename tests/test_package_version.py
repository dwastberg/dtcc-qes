"""The version recorded in results must be the version the package declares."""
import tomllib

import dtcc_qes

from fixtures.support import ROOT


def test_module_version_matches_pyproject():
    # __version__ is written into dataset provenance and run metadata, so a
    # release that bumps only pyproject.toml mislabels every result it produces.
    declared = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    assert dtcc_qes.__version__ == declared
