import logging
from pathlib import Path

import pytest

# Shared pytest fixtures, available to every test module without importing them.
from fixtures.datasets import fetched, source_city  # noqa: F401
from fixtures.weather import weather  # noqa: F401

# Qualification evidence ships in git, not in the sdist (pyproject sdist.exclude).
EVIDENCE = Path(__file__).resolve().parents[1] / "docs" / "data"


def pytest_configure(config):
    config.addinivalue_line("markers", "evidence: reads the qualification evidence in docs/data")
    config.addinivalue_line("markers", "archive: tests a study tool or archived evidence, not the package")


def pytest_collection_modifyitems(config, items):
    """Skip tests marked ``evidence`` when docs/data is absent, as in an unpacked sdist."""
    if EVIDENCE.is_dir():
        return
    skip = pytest.mark.skip(reason="needs the qualification evidence in docs/data (git checkout only)")
    for item in items:
        if item.get_closest_marker("evidence"):
            item.add_marker(skip)


@pytest.fixture
def dtcc_logger():
    from dtcc_core.common import get_python_logger

    logger = get_python_logger("dtcc-qes")
    handlers, level, propagate = logger.handlers[:], logger.level, logger.propagate
    logger.handlers = [logging.NullHandler()]
    logger.setLevel(logging.DEBUG)
    logger.propagate = True
    yield logger
    logger.handlers, logger.level, logger.propagate = handlers, level, propagate
