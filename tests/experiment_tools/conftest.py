import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "tests"), str(ROOT / "validation")]


def pytest_collection_modifyitems(config, items):
    """Every test here exercises the archived experiment tools."""
    import pytest
    for item in items:
        if "experiment_tools" in str(item.fspath):
            item.add_marker(pytest.mark.archive)
