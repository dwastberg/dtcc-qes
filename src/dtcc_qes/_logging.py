"""Forward buffered diagnostics through DTCC's ordinary Python logger.

Called only after native work has released its mutex and reacquired the GIL.
The callback API from ``init_logging`` is unsuitable: its error callback raises.
"""

from dtcc_core.common import get_python_logger

LOGGER_NAME = "dtcc-qes"


def logger():
    return get_python_logger(LOGGER_NAME)


def _forward_native_messages(messages):
    log = logger()
    for level, message in messages:
        log.log(level, message.rstrip())


def _log_solve(result):
    _, ny, nx, _ = result["velocity"].shape
    nz = len(result["z"])
    diagnostics = result["diagnostics"]
    logger().info(
        "Wind grid %d x %d x %d, %d buildings: %d iterations, converged=%s, max_divergence=%s s^-1",
        nx, ny, nz, result["building_count"], diagnostics["iterations"], diagnostics["converged"],
        diagnostics["max_divergence"],
    )
