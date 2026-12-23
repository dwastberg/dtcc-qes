"""Run specifications (AIJ_VALIDATION_PLAN.md, Runs); the campaign matrices are in ``campaigns``.

A RunSpec fixes everything that changes a result. Its canonical JSON hashes to
the run key, so a stored record is reused only for an identical request.
Fields added after runs were stored (``LATER_FIELDS``) are left out of the
JSON at their defaults, so earlier runs keep their keys. Building
parameterizations are stored as their changes from the dtcc-qes defaults.
"""

import hashlib
import json
from dataclasses import asdict, dataclass

from dtcc_qes import wind

SCHEMA = "aij-runspec-v1"
FINE_TOP = {"D": 24.0, "E": 36.0, "A": 64.0, "B": 64.0, "C": 80.0}  # m: uniform layers up to 2.4 x the 10 m blocks (D),
# 1.2 x the 30 m existing roofs (E), 2 H in Cases A and B (every probe lies below 1.75 H)
# Cases A and B (H = 32 m): 3 H upwind and to the sides, 8 H behind the building, the top at 5 H.
AB_DOMAIN = dict(padding=96.0, downstream=256.0, clearance=128.0)
CASE_DEFAULTS = {"A": AB_DOMAIN, "B": AB_DOMAIN}  # settings the run name leaves out, per case
MAX_ASPECT = 4.0  # stretched layers grow to at most this multiple of the probe-layer thickness
CITIES = ("exact", "qes_ready", "slabs_filled")
INFLOWS = ("measured", "power_law", "log", "canopy", "canopy_exp", "district")
LATER_FIELDS = dict(parameterizations=(), canopy_roughness=None, blending_height=None, canopy_attenuation=None,
                    district_weight=None,
                    ground_roughness=None,
                    downstream=None, relaxation=None, stop="multiplier_change", velocity_tolerance=1e-3,
                    turbulence_inflow=False, horizontal_gradient="local", method="sor")
STOPS = ("multiplier_change", "velocity", "fixed")
METHODS = ("sor", "mgcg")
# The fixed reference every RunSpec's parameterizations are relative to: the QES-Winds model of the
# releases before the default package (CASE_D_PLAN.md section 13), so run keys and arm names keep their
# meaning when the package defaults change. The package itself is an explicit arm (run_full_validation.PRODUCT).
REFERENCE_PARAMETERIZATIONS = dict(tall_buildings=0, edge_diffusion=0.0, edge_diffusion_keep_far_wake=False,
                                   district_background=False, lee_cavity="legacy",
                                   along_street_projection="legacy", canyon_search="legacy",
                                   along_street_profile="legacy")


@dataclass(frozen=True)
class RunSpec:
    case: str  # "A", "B", "D" or "E"
    label: str  # the AIJ direction label
    direction: float  # meteorological degrees
    state: str = "-"  # Case E: "before" or "after"
    city: str = "exact"  # Case E: "exact", "qes_ready" (merged envelopes) or "slabs_filled" (slabs down to the ground)
    resolution: float = 2.0  # m, horizontal spacing
    layer: float | None = None  # m, probe-layer and fine-region thickness; None: min(resolution, 4)
    vertical: str = "stretched"  # "stretched" or "uniform"
    inflow: str = "measured"  # "measured", "power_law", "log" or "canopy" (measured, with an in-canopy log law)
    interpolation: str = "log_height"  # measured-profile interpolation
    min_detail: float | None = None  # wind.Footprints cleaning detail; None = strict footprints
    padding: float = 20.0  # m, horizontal padding around the footprints (D); upwind and lateral (A, B)
    clearance: float = 20.0  # m above the tallest roof
    tolerance: float = 1e-4
    max_iterations: int = 1000
    precision: str = "float32"
    monitor: bool = False  # bounded run recording probe histories (same iterates as legacy)
    checkpoint_interval: int = 25
    turbulence: bool = True
    max_cells: int = 20_000_000
    # wind.Parameterizations fields that differ from REFERENCE_PARAMETERIZATIONS, as sorted (name, value) pairs;
    # a mapping is accepted and normalised.
    parameterizations: tuple = ()
    canopy_roughness: float | None = None  # m, z0 of the in-canopy log law (inflow "canopy")
    blending_height: float | None = None  # m, where the in-canopy law meets the approach profile
    canopy_attenuation: float | None = None  # a of the exponential in-canopy law (inflow "canopy_exp")
    district_weight: float | None = None  # w of the district background (inflow "district")
    ground_roughness: float | None = None  # m, replaces the profile's tail z0 (QES-Turb wall model, lower tail)
    downstream: float | None = None  # m, Cases A and B: domain length behind the building
    # wind.Solver options of SOLVER_STOP_RULE.md: SOR factor (None: 1.78), stop rule and its tolerance.
    relaxation: float | str | None = None  # a number, "grid" (2 - 16/N, decision D7) or None
    stop: str = "multiplier_change"
    velocity_tolerance: float = 1e-3
    # P1b (TRANSPORT_FIELD_PLAN.md): QES-Turb with the inflow table's k as an ambient floor and the
    # Blackadar bound 0.09 delta (``inflow.turbulence_options``). Cases with an inflow k table only.
    turbulence_inflow: bool = False
    # wind.Turbulence horizontal_gradient: "local" (default) or "fixed_8m", the comfort gust setting.
    horizontal_gradient: str = "local"
    # wind.Solver method: "sor" (red-black SOR, every campaign before 2026-12-22) or "mgcg"
    # (multigrid-preconditioned CG; benchmarking/README.md). Left out of the key at "sor".
    method: str = "sor"

    def __post_init__(self):
        object.__setattr__(self, "parameterizations", parameterization_changes(dict(self.parameterizations)))
        if self.case == "C" and self.state not in ("0H", "1H", "2H"):
            raise ValueError("Case C state must be 0H, 1H or 2H")
        if self.city not in CITIES or self.inflow not in INFLOWS:
            raise ValueError(f"city must be one of {CITIES} and inflow one of {INFLOWS}")
        canopy = (self.canopy_roughness, self.blending_height)
        if self.inflow == "canopy_exp":
            if self.canopy_roughness is not None or not (self.canopy_attenuation or 0) > 0 or not (self.blending_height or 0) > 0:
                raise ValueError("The canopy_exp inflow needs canopy_attenuation > 0 and blending_height > 0, no canopy_roughness")
        elif self.canopy_attenuation is not None:
            raise ValueError("canopy_attenuation requires inflow='canopy_exp'")
        elif self.inflow == "district":
            if None in canopy or not 0 < self.canopy_roughness < self.blending_height \
                    or not (self.district_weight is not None and 0 < self.district_weight <= 1):
                raise ValueError("The district inflow needs 0 < canopy_roughness < blending_height and 0 < district_weight <= 1")
        elif self.district_weight is not None:
            raise ValueError("district_weight requires inflow='district'")
        elif self.inflow == "canopy":
            if None in canopy or not 0 < self.canopy_roughness < self.blending_height:
                raise ValueError("The canopy inflow needs 0 < canopy_roughness < blending_height")
        elif canopy != (None, None):
            raise ValueError("canopy_roughness and blending_height require inflow='canopy'")
        if self.ground_roughness is not None and not (self.ground_roughness > 0 and self.inflow in ("measured", "canopy")):
            raise ValueError("ground_roughness must be positive and needs a measured or canopy inflow")
        if (self.case in ("A", "B")) != (self.downstream is not None):
            raise ValueError("downstream is required for Cases A and B, and only for them")
        if self.stop not in STOPS:
            raise ValueError(f"stop must be one of {STOPS}")
        if self.method not in METHODS:
            raise ValueError(f"method must be one of {METHODS}")
        if self.horizontal_gradient not in ("local", "fixed_8m"):
            raise ValueError("horizontal_gradient must be 'local' or 'fixed_8m'")
        if self.horizontal_gradient != "local" and not self.turbulence:
            raise ValueError("horizontal_gradient needs turbulence")
        if self.turbulence_inflow and (not self.turbulence or self.case == "C" or self.inflow != "measured"):
            raise ValueError("turbulence_inflow needs turbulence, a measured inflow and a case with an inflow k "
                             "table (A, B, D or E)")

    def parameterization_spec(self) -> "wind.Parameterizations":
        return wind.Parameterizations(**{**REFERENCE_PARAMETERIZATIONS, **dict(self.parameterizations)})

    @property
    def probe_layer(self) -> float:
        return min(self.resolution, 4.0) if self.layer is None else self.layer

    def to_dict(self) -> dict:
        payload = dict(schema=SCHEMA, **asdict(self))
        for name, default in LATER_FIELDS.items():
            if payload[name] == default:
                del payload[name]
        if self.parameterizations:
            payload["parameterizations"] = dict(self.parameterizations)
        return payload

    @property
    def key(self) -> str:
        text = json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(text.encode()).hexdigest()[:16]

    @property
    def name(self) -> str:
        defaults = CASE_DEFAULTS.get(self.case, {})
        parts = [self.case, self.state if self.case in ("C", "E") else None, self.label.replace(" deg.", "deg"),
                 f"r{self.resolution:g}", self.inflow, self.precision,
                 f"it{self.max_iterations}", "mon" if self.monitor else None, None if self.turbulence else "noturb"]
        parts += [None if self.city == "exact" else self.city,
                  f"delta{self.min_detail:g}" if self.case == "E" and self.min_detail not in (None, 0.1) else None,
                  f"pad{self.padding:g}" if self.padding != defaults.get("padding", 20.0) else None,
                  f"down{self.downstream:g}" if self.downstream != defaults.get("downstream") else None,
                  f"top{self.clearance:g}" if self.clearance != defaults.get("clearance", 20.0) else None,
                  None if self.vertical == "stretched" else self.vertical,
                  None if self.interpolation == "log_height" else self.interpolation,
                  None if self.ground_roughness is None else f"z0g{self.ground_roughness:g}"]
        if self.inflow == "canopy":
            parts.append(f"z0u{self.canopy_roughness:.3g}-zb{self.blending_height:.3g}")
        if self.inflow == "district":
            parts.append(f"z0u{self.canopy_roughness:.3g}-zb{self.blending_height:.3g}-w{self.district_weight:.3g}")
        if self.inflow == "canopy_exp":
            parts.append(f"a{self.canopy_attenuation:.3g}-H{self.blending_height:.3g}")
        parts += [f"{name}{value}" if isinstance(value, str) else f"{name}{value:g}" for name, value in self.parameterizations]
        parts += [None if self.relaxation is None else
                  f"w{self.relaxation}" if isinstance(self.relaxation, str) else f"w{self.relaxation:g}",
                  {"multiplier_change": None, "fixed": "fixed"}.get(self.stop, f"velocity{self.velocity_tolerance:.0e}"),
                  "turbinflow" if self.turbulence_inflow else None,
                  None if self.horizontal_gradient == "local" else self.horizontal_gradient.replace("_", ""),
                  None if self.method == "sor" else self.method]
        return "-".join(p for p in parts if p)

    @classmethod
    def from_dict(cls, payload: dict) -> "RunSpec":
        payload = dict(payload)
        if payload.pop("schema", None) != SCHEMA:
            raise ValueError(f"RunSpec schema must be {SCHEMA}")
        return cls(**payload)


def parameterization_changes(values: dict) -> tuple:
    """Validated wind.Parameterizations settings that differ from the reference, sorted by name."""
    spec = wind.Parameterizations(**{**REFERENCE_PARAMETERIZATIONS, **values}).to_dict()
    default = wind.Parameterizations(**REFERENCE_PARAMETERIZATIONS).to_dict()
    return tuple(sorted((name, value) for name, value in spec.items() if value != default[name]))
