"""Qualified QES mixing-length choices for optional turbulence output."""

from dataclasses import dataclass
from copy import deepcopy
from numbers import Real
from typing import Literal

import numpy as np

from ._validation import construct, finite_float, versioned_mapping
from ._statistics import _STRESS_RELATIVE_TOLERANCE, _velocity_magnitude

__all__ = ["Turbulence", "HorizontalGradient", "NUMERICS_VERSION"]

HorizontalGradient = Literal["local", "fixed_8m"]
NUMERICS_VERSION = "dtcc-qes-turbulence-v4"


@dataclass(frozen=True)
class Turbulence:
    """Algebraic turbulence model; height is the provisional default.

    ``horizontal_gradient`` defaults to ``"fixed_8m"``: an 8 m horizontal
    derivative span. Where a wall blocks the centred span, each axis
    differences one-sided into the fluid over the clear run, at most 8 m and
    at least 4 m, so a stair-step wall does not raise the gust estimate as the
    grid is refined. Shorter runs and grids coarser than 4 m fall back to the
    local derivative. Mean velocities are unaffected. On the AIJ cases it
    improves the turbulence-inclusive speed sqrt(|U|² + 2k) against the cell-size
    derivative (``"local"``, the default of earlier releases) with no harm at 1 m or
    2 m (``docs/validation.md``, "Default model package"). A stored dataset request
    from an earlier release records the local numerics version, so it is refused
    and must be re-created rather than silently changing method.

    Two options make the approach-flow turbulence consistent with the inflow
    (experimental). Both are off by default, and
    the defaults are bit-identical to earlier releases. Without them, QES-Turb's
    k comes only from local shear with the mixing length κ d: in wind-tunnel
    approach flows it is 0.2-0.3 of the inflow k near the ground (validation
    P1a, AIJ Cases D and E), and for a non-log profile it grows with height (16
    times the inflow k at 90 m in AIJ Case A).

    ``mixing_length_bound`` (λ, metres) bounds the local mixing length in the
    Blackadar (1962) form κ d / (1 + κ d / λ), so it saturates at λ away from
    walls. For a boundary layer of depth δ the outer-layer value is λ ≈ 0.09 δ
    (Escudier 1966; Pope 2000, §10.4).

    ``inflow_tke`` is the ambient turbulence the approach flow brings in, in
    m²/s² at this run's inflow speed (it scales with speed squared like the rest
    of the result): a constant, or ``(heights, values)`` with heights in metres
    above flat ground, strictly increasing, interpolated linearly in log height
    and held constant beyond the ends. QES-Turb's k is floored so that the
    half-trace of the stress is at least this k where the strain's diagonal is
    small; the eddy viscosity follows the model's own k-ν_T relation, and the
    energy cap still applies. Locally produced k above the floor is unchanged.
    A measured profile's k table is the natural value; for a neutral surface
    layer, about 5.5 u*² (the ``wake=3`` convention).
    """
    mixing_length: Literal["height", "wall_distance"] = "height"
    mixing_length_bound: float | None = None
    inflow_tke: float | tuple | None = None
    horizontal_gradient: HorizontalGradient = "fixed_8m"

    def __post_init__(self):
        if self.horizontal_gradient not in ("local", "fixed_8m"):
            raise ValueError("horizontal_gradient must be local or fixed_8m")
        if not isinstance(self.mixing_length, str) or self.mixing_length not in ("height", "wall_distance"):
            raise ValueError("mixing_length must be 'height' or 'wall_distance'")
        if self.mixing_length_bound is not None:
            message = "mixing_length_bound must be None or a finite positive length in metres"
            bound = finite_float(self.mixing_length_bound, message)
            if bound <= 0:
                raise ValueError(message)
            object.__setattr__(self, "mixing_length_bound", bound)
        object.__setattr__(self, "inflow_tke", _inflow_tke_spec(self.inflow_tke))

    @property
    def qes_method(self):
        """Native methods qualified by the rotation and wall-distance repairs."""
        return 0 if self.mixing_length == "height" else 1

    @property
    def numerics_version(self):
        if self.horizontal_gradient == "fixed_8m":
            return NUMERICS_VERSION + "-experimental-horizontal-span-8m-v2"
        return NUMERICS_VERSION

    def to_dict(self):
        out = dict(schema_version=1, mixing_length=self.mixing_length, horizontal_gradient=self.horizontal_gradient)
        if self.mixing_length_bound is not None:
            out["mixing_length_bound"] = self.mixing_length_bound
        if self.inflow_tke is not None:
            out["inflow_tke"] = (self.inflow_tke if isinstance(self.inflow_tke, float)
                                 else [list(self.inflow_tke[0]), list(self.inflow_tke[1])])
        return out

    def _native_table(self):
        """(heights, values) for the native floor; empty lists when there is none."""
        if self.inflow_tke is None:
            return [], []
        if isinstance(self.inflow_tke, float):
            return [1.0], [self.inflow_tke]  # constant beyond the ends: constant everywhere
        return list(self.inflow_tke[0]), list(self.inflow_tke[1])

    @classmethod
    def from_dict(cls, payload):
        return construct(cls, versioned_mapping(payload, "turbulence"), "Invalid turbulence fields")


def _inflow_tke_spec(value):
    """None, a float, or ((heights...), (values...)) as validated float tuples."""
    if value is None:
        return None
    if isinstance(value, Real) and not isinstance(value, (bool, np.bool_)):
        if not np.isfinite(value) or value < 0:
            raise ValueError("inflow_tke must be finite and nonnegative (m²/s²)")
        return float(value)
    if isinstance(value, str) or not hasattr(value, "__len__") or len(value) != 2:
        raise ValueError("inflow_tke must be None, a number, or (heights, values)")
    try:
        heights, values = (np.asarray(a, dtype=np.float64).ravel() for a in value)
    except (TypeError, ValueError) as error:
        raise ValueError("inflow_tke must be None, a number, or (heights, values)") from error
    if len(heights) != len(values) or not len(heights):
        raise ValueError("inflow_tke heights and values must be nonempty and of the same length")
    if not np.isfinite(heights).all() or (heights <= 0).any():
        raise ValueError("inflow_tke heights must be finite and positive")
    if (np.diff(heights) <= 0).any():
        raise ValueError("inflow_tke heights must be strictly increasing")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("inflow_tke values must be finite and nonnegative")
    return tuple(map(float, heights)), tuple(map(float, values))


def _resolve_turbulence(value):
    if value is None or isinstance(value, Turbulence):
        return value
    raise ValueError("turbulence must be a Turbulence specification or None; boolean shorthand was removed")


def _turbulence_metadata(spec, native, domain_top, velocity, has_buildings):
    """Snapshot solve diagnostics; mutable result arrays never rewrite counts."""
    upper,friction = np.float32(native["upper_bound"]),np.float32(native["friction_velocity"])
    bound = float(upper*friction*friction)  # Match QES's float32 operation order.
    computed = native["state"] > 0
    fixes = ["orthogonal_stress_rotation", "nearest_fluid_column_direction_fallback",
             "declared_height_vector_reference", "float64_reference_mean",
             "spectral_radius_stress_bound", "recorded_limiter_activity",
             "consistent_energy_covariance_cap",
             "shifted_log_ground_derivatives"]
    if spec.qes_method == 1:
        fixes += ["bounded_exposed_voxel_face_distances", "minimum_distance_preservation",
                  "physical_3H_to_3.6H_transition"]
    caveats = []
    if spec.inflow_tke is None:
        caveats.append("Approach-flow k comes only from local shear; near the ground it is 0.2-0.3 of a "
                       "wind-tunnel inflow k (validation P1a). Set Turbulence(inflow_tke=...) for an inflow floor")
    if spec.mixing_length_bound is None:
        caveats.append("The mixing length kappa d is unbounded, so k grows with height for non-log profiles "
                       "(up to 16 times the inflow k at 90 m in AIJ Case A). Set Turbulence(mixing_length_bound=...)")
    consistency = dict(mixing_length_bound=spec.mixing_length_bound,
                       inflow_tke=spec.to_dict().get("inflow_tke"),
                       ambient_floor_cells=int(native.get("ambient_floor_cells", 0)))
    return dict(model="QES-Turb algebraic mixing-length model",mixing_length=spec.mixing_length,caveats=caveats,
        inflow_consistency=consistency,
        qes_method=spec.qes_method,numerics_version=spec.numerics_version,audited_fixes=fixes,
        upstream_parity="Audited embedded physics; rotation, wall distances, spectral bound and ground derivatives differ from pristine QES",
        stress_components=("txx","txy","txz","tyy","tyz","tzz"),
        units=dict(stress="m^2/s^2",tke="m^2/s^2",co_eps="m^2/s^3",mixing_length="m"),
        tke_definition="QES kinetic energy before stress anisotropy scaling",
        constants=dict(von_karman=.4,c_pope=.55,sigma_over_ustar=(2.5,2.,1.3),c0=5.7,
            upper_bound=native["upper_bound"],building_wall_flag=2,terrain_wall_flag=2,
            non_local_mixing=False,background_mixing=0.,rotation_reference_height=15.),
        reference=dict(height=native["reference_height"],speed=native["reference_speed"],
            friction_velocity=native["friction_velocity"],roughness_length=native["roughness_length"],
            displacement_height=native["displacement_height"],
            sampling=dict(method="cell_centre_vector_linear", accumulation="float64", scalar_export="float32",
                support_policy="all positive-weight source cells fluid; nonfinite fluid velocities and empty support rejected",
                **native["reference_sampling"]),
            basis="3 × mean building height" if has_buildings else "100 × roughness_length"),
        cap=dict(value=bound,computed_cells=native["computed_cells"],capped_cells=native["capped_cells"],
            spectral_limited_cells=native["spectral_limited_cells"],
            energy_capped_cells=native["energy_capped_cells"],
            policy="Energy cap scales k and eddy viscosity together; stress tensor then scaled to spectral radius B; zero bound in calm flow is uncapped"),
        validity=dict(policy="raw_and_mask",relative_tolerance=_STRESS_RELATIVE_TOLERANCE,
            tolerance_definition="lambda_min >= -32 * float32_epsilon * max(abs(eigenvalues)); finite zero is valid",
            invalid_stress_cells=native["invalid_stress_cells"],
            zero_speed_cells=int(np.count_nonzero(computed & (_velocity_magnitude(velocity) == 0))),
            counts_basis="original computed cells; covariance validity is independent of capping",
            rotation_direction_fallback_policy="Nearest physical fluid centre with finite nonzero horizontal wind; higher tie wins; Cartesian +x if none",
            rotation_fallback_columns=native["rotation_fallback_columns"]),
        domain_top=deepcopy(domain_top),
        speed_scaling=dict(stress_and_tke="speed squared",co_eps="speed cubed",streamwise_std="speed",
            turbulence_intensity="speed invariant",mixing_length="geometry only",
            qualification="fixed grid and zero background mixing; finite precision and solver tolerance affect comparisons"),
        limitations=["Algebraic mixing-length screening model; not validated for pedestrian gusts",
            "Height remains a provisional default; numerical acceptance does not validate pedestrian gusts",
            "Raw stress can be indefinite; derived statistics are masked without changing raw tensors",
            "Morphometric friction velocity differs from the inflow log profile and sets the cap",
            "Grid choice and automatic domain growth can change the solved wind"])
