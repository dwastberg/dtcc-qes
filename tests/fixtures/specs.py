"""Shared solver, parameterization and turbulence specifications, including the reference (earlier) model."""

from dtcc_qes import wind, _qes


def pedestrian_solver(**changes):
    monitor = wind.MonitorSpec(
        (0, 80, 0, 80),
        history_limit=8,
        receptors=tuple(wind.Receptor(f"h{h}", 27, 21, h) for h in (1.5, 1.75)),
    )
    return wind.Solver(
        **(
            dict(
                tolerance=1e-5,
                max_solve_seconds=5,
                monitor=monitor,
                policy="pedestrian-v1",
            )
            | changes
        )
    )


def native_turbulence(method=0, enabled=True):
    value = _qes.TurbulenceSettings()
    value.enabled = enabled
    value.mixing_length_method = method
    return value


# The model of earlier releases: the code-2 zones without the default package (docs/validation.md,
# "Default model package"). Tests of one mechanism, of stored references and of pedestrian-v1 use it.
REFERENCE_PACKAGE = dict(tall_buildings=0, edge_diffusion=0.0, edge_diffusion_keep_far_wake=False,
                         district_background=False, lee_cavity="legacy", along_street_projection="legacy",
                         canyon_search="legacy", along_street_profile="legacy")


def reference_parameterizations(**changes):
    """wind.Parameterizations of the earlier model with ``changes`` on top."""
    return wind.Parameterizations(**(REFERENCE_PACKAGE | changes))


def reference_turbulence(**changes):
    """wind.Turbulence with the local gradient of earlier releases."""
    return wind.Turbulence(**(dict(horizontal_gradient="local") | changes))
