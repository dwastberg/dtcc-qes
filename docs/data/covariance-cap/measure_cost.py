"""Small alternating-package regression check, not a throughput benchmark."""
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests"))
from dtcc_qes import _qes, wind
from fixtures.cases import ONE_BUILDING
from fixtures.cities import city_case

city, condition, grid, _ = city_case(ONE_BUILDING)
solver = wind.Solver(stop="fixed", max_iterations=64)
result = wind.run(city, **condition, **grid, solver=solver, turbulence=wind.Turbulence())
operations = {
    "wind-only": lambda: wind.run(city, **condition, **grid, solver=solver),
    "combined": lambda: wind.run(city, **condition, **grid, solver=solver, turbulence=wind.Turbulence()),
    "export": result.to_dtcc,
}
rows = {}
for name, call in operations.items():
    call()
    times = []
    for _ in range(7):
        start = perf_counter()
        value = call()
        times.append(perf_counter() - start)
        del value
    rows[name] = dict(seconds=times, median=float(np.median(times)))
Path(sys.argv[1]).write_text(json.dumps(dict(module=_qes.__file__, identity=_qes.solver_policy_revision,
                                            measurements=rows), indent=2) + "\n")
