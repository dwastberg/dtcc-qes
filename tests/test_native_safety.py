"""The extension stays silent when its native validation rejects input.

The native programs' own silence is checked by CTest (FAIL_REGULAR_EXPRESSION in CMakeLists.txt)."""

import subprocess
import sys




def test_private_extension_failure_survives_silently():
    script = """
from dtcc_qes import _qes
for shape in [(0, 3, 2), (10000, 10000, 10000)]:
    try:
        _qes._core_grid_shape(*shape)
    except ValueError:
        pass
    else:
        raise AssertionError('Native validation did not reject the input')
assert _qes._core_grid_shape(4, 3, 2) == [4, 3, 2]
"""
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, timeout=30)
    assert result.returncode == 0, result.stderr.decode(errors="replace")
    assert result.stdout == result.stderr == b""
