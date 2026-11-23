"""DTCC integration with QES-Winds.

Use ``from dtcc_qes import wind`` for the in-memory city wind solver. Importing
the package also registers ``qes_wind`` and ``qes_wind_comfort`` with DTCC Core.
"""

__version__ = "0.1.0b7"

import dtcc_qes.datasets  # noqa: F401  (registers qes_wind and qes_wind_comfort)
