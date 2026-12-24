"""Settings for the QES-Winds empirical building parameterizations."""

from dataclasses import asdict, dataclass

__all__ = ["Parameterizations"]

from ._validation import construct, integer, real, versioned_mapping

# Highest supported code per model; the native bridge enforces the same ranges
# (model_inputs.cpp). Field names map to the native ``<name>_flag`` settings.
_FLAG_MAXIMA = dict(rooftop=2, upwind_cavity=3, street_canyon=1, wake=3, high_rise=1, sidewall=1, tall_buildings=1)

# The default package (CASE_D_PLAN.md sections 12-13, validated with wake=2 on AIJ Cases A-E; the gated lee
# cavity from OBLIQUE_CAVITY_PLAN.md phases 3-5; the signed tangent with the along-street bound from
# CANYON_CAVITY_OPTIONS.md option 5): the settings left as None resolve to these with wake=2 and to off
# otherwise. Each part selects itself from the buildings: the tall-building zone acts only beside buildings much
# taller than their neighbours, the district background only where the frontal area index exceeds 0.2, the
# gated lee cavity only behind faces turned more than 22.5 degrees from the wind, and the canyon settings only
# inside the street canyons the search finds (they also need street_canyon=1 and no canyon_end_fade).
_PACKAGE = dict(tall_buildings=1, edge_diffusion=0.072, edge_diffusion_keep_far_wake=True, district_background=True,
                lee_cavity="reflected_gated_v1", along_street_projection="signed", canyon_search="street_axis_v1",
                along_street_profile="mw_cap_v1")
_OFF = dict(tall_buildings=0, edge_diffusion=0.0, edge_diffusion_keep_far_wake=False, district_background=False,
            lee_cavity="legacy", along_street_projection="legacy", canyon_search="legacy",
            along_street_profile="legacy")
_CANYON_PACKAGE = ("along_street_projection", "canyon_search", "along_street_profile")
# What a payload without these fields meant when it was written: these settings did not exist or were off.
_ABSENT = dict(_OFF, canyon_end_fade=False, edge_diffusion_floor=0.0, canyon_vortex="legacy")
# Named selections and their native codes.
_CHOICES = dict(
    canyon_vortex=dict(legacy=0, closed_loop_v1=1),
    along_street_projection=dict(legacy=0, signed=1),
    canyon_search=dict(legacy=0, street_axis_v1=1),
    along_street_profile=dict(legacy=0, mw_v1=1, mw_cap_v1=2),
    lee_cavity=dict(legacy=0, reflected_v1=1, reflected_gated_v1=2))
# Upper limits of the nonnegative reals, with the unit used in messages.
_LIMITS = dict(angle_fade=(10.0, " degrees"), wake_blend=(0.5, ""), edge_diffusion=(0.5, ""),
               edge_diffusion_floor=(1.0, " cell"))
_BOOLS = ("edge_diffusion_keep_far_wake", "canyon_end_fade", "district_background")
# Settings the native ModelSettings stores under the same name and value.
_PLAIN = ("wall_roughness", *_LIMITS, *_BOOLS)
NATIVE_NAMES = (*(f"{name}_flag" for name in _FLAG_MAXIMA), *_PLAIN, *_CHOICES)
"""Every ModelSettings attribute these settings write."""


@dataclass(frozen=True)
class Parameterizations:
    """Empirical building models that shape the initial QES-Winds field.

    ``docs/parameterizations.md`` describes each model, its evidence and its limits.
    Settings left at ``None`` resolve to the validated default package with
    ``wake=2`` and no ``wake_blend``, and to off (``0``, ``False`` or
    ``"legacy"``) otherwise. The package parts select themselves from the buildings.

    Zones (QES codes)
        ``rooftop`` 0 none, 1 log profile, 2 vortex; ``upwind_cavity`` 0 none,
        1 Röckle, 2 MVP, 3 HMVP; ``street_canyon`` 0 none, 1 Röckle with Fackrell;
        ``wake`` 0 none, 1 Röckle, 2 modified Röckle, 3 modified Röckle cavity
        with a spreading far wake and wake turbulence (experimental);
        ``high_rise`` and ``sidewall`` 0 off, 1 on. Rooftop, street-canyon and
        sidewall models require ``wake > 0``. ``wall_roughness`` is in metres.

    Default package
        ``tall_buildings=1``: faster air beside, and reversed flow in front of,
        buildings much taller than their neighbours (also usable with ``wake=3``).
        ``edge_diffusion=0.072``: zone edges spread like a shear layer, by this
        width per metre along the wind; ``edge_diffusion_keep_far_wake=True``
        leaves the far wake's own profile alone.
        ``district_background=True``: slower initial wind inside dense districts.
        ``lee_cavity="reflected_gated_v1"``: cavity flow continues along lee faces
        turned more than 22.5 degrees from the wind.
        ``along_street_projection="signed"``: along-street wind follows the wind's
        own sense. ``canyon_search="street_axis_v1"`` with
        ``along_street_profile="mw_cap_v1"`` caps the along-street speed. These
        three need ``street_canyon=1`` and exclude ``canyon_end_fade``.

    Experimental, off by default
        ``angle_fade`` (degrees) fades the sidewall and upwind-cavity zones with
        the wind angle; ``wake_blend`` spreads wake edges;
        ``edge_diffusion_floor`` (cells) is a minimum spreading width;
        ``canyon_end_fade`` fades canyon ends in open air;
        ``canyon_vortex="closed_loop_v1"`` is a divergence-free canyon circulation;
        ``lee_cavity="reflected_v1"`` and ``along_street_profile="mw_v1"`` are
        research variants.
    """

    rooftop: int = 1
    upwind_cavity: int = 2
    street_canyon: int = 1
    wake: int = 2
    high_rise: int = 0
    sidewall: int = 1
    wall_roughness: float = 0.001
    angle_fade: float = 0.0
    tall_buildings: int | None = None
    wake_blend: float = 0.0
    edge_diffusion: float | None = None
    edge_diffusion_floor: float = 0.0
    edge_diffusion_keep_far_wake: bool | None = None
    canyon_end_fade: bool = False
    district_background: bool | None = None
    canyon_vortex: str = "legacy"
    along_street_projection: str | None = None
    canyon_search: str | None = None
    along_street_profile: str | None = None
    lee_cavity: str | None = None

    def __post_init__(self):
        self._resolve_package()
        for name, maximum in _FLAG_MAXIMA.items():
            object.__setattr__(self, name, integer(getattr(self, name), name, minimum=0, maximum=maximum))
        object.__setattr__(self, "wall_roughness",
                           real(self.wall_roughness, "wall_roughness", positive=True, float32=True))
        for name, (limit, unit) in _LIMITS.items():
            value = real(getattr(self, name), name, nonnegative=True)
            if value > limit:
                raise ValueError(f"{name} must be at most {limit:g}{unit}")
            object.__setattr__(self, name, value)
        for name in _BOOLS:
            if type(getattr(self, name)) is not bool:
                raise ValueError(f"{name} must be a bool")
        for name, codes in _CHOICES.items():
            value = getattr(self, name)
            if not isinstance(value, str) or value not in codes:
                *first, last = codes
                raise ValueError(f"{name} must be {', '.join(first)} or {last}")
        self._check_combinations()

    def _check_combinations(self):
        """Reject settings that do not work together, with the messages of the native ParameterizationFlags
        (WindModelInputs.h) where it checks the same rule."""
        other_wake = self.wake == 3 or self.wake_blend > 0
        if self.wake_blend > 0 and self.wake != 2:
            raise ValueError("wake_blend requires wake=2")
        if self.edge_diffusion == 0:
            for name in ("edge_diffusion_floor", "edge_diffusion_keep_far_wake"):
                if getattr(self, name):
                    raise ValueError(f"{name} requires edge_diffusion")
        elif other_wake:
            raise ValueError("edge_diffusion cannot be combined with wake=3 or wake_blend")
        if self.canyon_end_fade and self.street_canyon != 1:
            raise ValueError("canyon_end_fade requires street_canyon=1")
        if self.along_street_profile == "mw_cap_v1" and self.canyon_search != "street_axis_v1":
            raise ValueError("along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1")
        for pair in (("canyon_vortex", "along_street_projection"), ("canyon_search", "along_street_profile")):
            if all(getattr(self, name) == "legacy" for name in pair):
                continue
            label = " and ".join(pair)
            if self.street_canyon != 1:
                raise ValueError(f"{label} require street_canyon=1")
            if self.canyon_end_fade:
                raise ValueError(f"{label} cannot be combined with canyon_end_fade")
            if other_wake:
                raise ValueError(f"{label} cannot be combined with wake=3 or wake_blend")
        if self.lee_cavity != "legacy" and (self.wake != 2 or self.wake_blend > 0):
            raise ValueError("lee_cavity requires wake=2 without wake_blend")
        if self.tall_buildings and self.wake not in (2, 3):
            raise ValueError("tall_buildings requires wake=2 or wake=3")
        if self.wake == 0 and (self.rooftop or self.street_canyon or self.sidewall):
            raise ValueError("wake must be nonzero when rooftop, street_canyon or sidewall is enabled")

    def _resolve_package(self):
        """Settings left as None take the default package with wake=2 and off otherwise."""
        package = self.wake == 2 and self.wake_blend == 0
        for name in ("tall_buildings", "edge_diffusion", "district_background", "lee_cavity"):
            if getattr(self, name) is None:
                object.__setattr__(self, name, (_PACKAGE if package else _OFF)[name])
        # The canyon parts need the street-canyon zone and exclude canyon_end_fade; the bound needs the
        # street-axis search, so an explicit legacy search leaves the profile legacy too.
        canyon = package and self.street_canyon == 1 and self.canyon_end_fade is False
        for name in _CANYON_PACKAGE:
            if getattr(self, name) is None:
                value = (_PACKAGE if canyon else _OFF)[name]
                if name == "along_street_profile" and self.canyon_search != "street_axis_v1":
                    value = "legacy"
                object.__setattr__(self, name, value)
        if self.edge_diffusion_keep_far_wake is None:
            diffusion = self.edge_diffusion
            on = package and not isinstance(diffusion, bool) and isinstance(diffusion, (int, float)) and diffusion > 0
            object.__setattr__(self, "edge_diffusion_keep_far_wake", bool(on))

    def to_dict(self):
        return dict(schema_version=1, **asdict(self))

    @classmethod
    def from_dict(cls, payload):
        """Read a payload as it was written: ``to_dict`` writes every field, so a package setting the
        payload lacks predates it and was off (not the current default)."""
        fields = versioned_mapping(payload, "parameterizations")
        fields = {**{k: v for k, v in _ABSENT.items() if k not in fields}, **fields}
        return construct(cls, fields, "Invalid parameterizations fields")

    def _apply(self, model):
        """Write these settings into a prepared native ModelSettings."""
        for name in _FLAG_MAXIMA:
            setattr(model, f"{name}_flag", getattr(self, name))
        for name in _PLAIN:
            setattr(model, name, getattr(self, name))
        for name, codes in _CHOICES.items():
            setattr(model, name, codes[getattr(self, name)])

    @classmethod
    def _from_model(cls, model):
        """The settings a native ModelSettings carries."""
        choices = {name: {code: choice for choice, code in codes.items()} for name, codes in _CHOICES.items()}
        return cls(**{name: getattr(model, f"{name}_flag") for name in _FLAG_MAXIMA},
                   **{name: getattr(model, name) for name in _PLAIN},
                   **{name: names[getattr(model, name)] for name, names in choices.items()})
