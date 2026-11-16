"""Optional out-of-band observations; never callback into Python from a sweep."""
from contextlib import contextmanager
import os
import threading

from .workers import configure_worker_diagnostics, event


def python_phase(operation):
    if os.environ.get("QES_NATIVE_PROGRESS")=="1":
        event("progress",python_operation=operation,native=None)


@contextmanager
def observe_runner(runner, operation):
    if os.environ.get("QES_NATIVE_PROGRESS") != "1":
        yield
        return
    configure_worker_diagnostics()
    stop = threading.Event()

    def sample():
        event("progress", python_operation=operation, native=runner._progress)

    def poll():
        while not stop.wait(.25):
            try:
                sample()
            except Exception as error:
                event("diagnostic_error", error=str(error))
                return

    sample()
    thread = threading.Thread(target=poll, name="qes-progress", daemon=True)
    thread.start()
    try:
        yield
    finally:
        stop.set()
        thread.join()
        sample()
