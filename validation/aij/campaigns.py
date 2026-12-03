"""Baseline AIJ run matrices and case factories used by full validation.

Optional smoke, convergence, sensitivity and model-option campaigns live in
experiments.validation.campaigns. Baseline keys and fixed iteration budgets
retain the original validation settings.
"""
from dataclasses import replace

from .conventions import (
    AB_DIRECTION, AB_LABEL, C_ANGLES, C_STATES, D_ANGLES, D_LABELS, E_LABELS,
    E_STATES, c_direction, d_direction, e_direction,
)
from .runspec import AB_DOMAIN, RunSpec

ITERATIONS = {8.0: 1000, 4.0: 1000, 2.0: 2000, 1.0: 6000, 0.5: 16000}
FIXED_WORK_TOLERANCE = 1.2e-7
FINE_MAX_CELLS = 200_000_000
AB_CASES = ("A", "B")
AB_RESOLUTION = 1.0


def case_d(angle: float, **options) -> RunSpec:
    return RunSpec("D", D_LABELS[D_ANGLES.index(angle)], d_direction(angle), **options)


def case_e(label: str, state: str = "after", **options) -> RunSpec:
    options.setdefault("min_detail", 0.1)
    return RunSpec("E", label, e_direction(label), state=state, **options)


def case_ab(case: str, **options) -> RunSpec:
    """Case A or B at its single direction, with the A/B domain unless overridden."""
    for name, value in AB_DOMAIN.items():
        options.setdefault(name, value)
    return RunSpec(case, AB_LABEL, AB_DIRECTION, **options)


def fixed_work(spec: RunSpec) -> RunSpec:
    """``spec`` with the Phase 2 solver work for its resolution."""
    return replace(spec, tolerance=FIXED_WORK_TOLERANCE, max_iterations=ITERATIONS[spec.resolution])


def baseline(resolution: float = 2.0, **options) -> list[RunSpec]:
    """Every measured direction and state of both cases, with the baseline settings."""
    specs = [case_d(a, resolution=resolution, **options) for a in D_ANGLES]
    specs += [case_e(label, state, resolution=resolution, **options) for state in E_STATES for label in E_LABELS]
    return [fixed_work(s) for s in specs]


def ab_baseline(resolution: float = AB_RESOLUTION, **options) -> list[RunSpec]:
    """Cases A and B with the baseline settings; above 20 M cells (0.5 m) with a raised cell cap."""
    if resolution < AB_RESOLUTION:
        options.setdefault("max_cells", FINE_MAX_CELLS)
    return [fixed_work(case_ab(case, resolution=resolution, **options)) for case in AB_CASES]


def case_c(angle: float = 0.0, state: str = "1H", **options) -> RunSpec:
    """Symmetric domain for all directions, shared top for all centre heights."""
    options.setdefault("padding", 120.0)
    options.setdefault("clearance", 160.0)
    return RunSpec("C", f"{angle:g} deg.", c_direction(angle), state=state, **options)


def c_baseline(resolution: float = 1.0, **options) -> list[RunSpec]:
    """All three centre heights and measured directions."""
    if resolution < 1.0:
        options.setdefault("max_cells", FINE_MAX_CELLS)
    return [fixed_work(case_c(a, s, resolution=resolution, **options)) for s in C_STATES for a in C_ANGLES]
