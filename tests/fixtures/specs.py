"""Shared solver, parameterization and turbulence specifications, including the reference (earlier) model."""

from dtcc_qes import wind, _qes


def native_turbulence(method=0, enabled=True):
    value = _qes.TurbulenceSettings()
    value.enabled = enabled
    value.mixing_length_method = method
    return value


# The model of earlier releases: the code-2 zones without the default package (docs/validation.md,
# "Default model package"). Tests of one mechanism and of stored references use it.
REFERENCE_PACKAGE = dict(tall_buildings=0, edge_diffusion=0.0, edge_diffusion_keep_far_wake=False,
                         district_background=False, lee_cavity="legacy", along_street_projection="legacy",
                         canyon_search="legacy", along_street_profile="legacy")


def reference_parameterizations(**changes):
    """wind.Parameterizations of the earlier model with ``changes`` on top."""
    return wind.Parameterizations(**(REFERENCE_PACKAGE | changes))


def reference_turbulence(**changes):
    """wind.Turbulence with the local gradient of earlier releases."""
    return wind.Turbulence(**(dict(horizontal_gradient="local") | changes))
