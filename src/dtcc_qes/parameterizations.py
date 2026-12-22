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
_ABSENT = dict(_OFF, canyon_end_fade=False, edge_diffusion_floor=0.0, canyon_vortex="legacy",
               along_street_projection="legacy", canyon_search="legacy", along_street_profile="legacy",
               lee_cavity="legacy")
# Named selections and their native codes.
_CANYON_VORTEX = ("legacy", "closed_loop_v1")
_ALONG_STREET = ("legacy", "signed")
_CANYON_SEARCH = ("legacy", "street_axis_v1")
_ALONG_PROFILE = ("legacy", "mw_v1", "mw_cap_v1")
_LEE_CAVITY = ("legacy", "reflected_v1", "reflected_gated_v1")


@dataclass(frozen=True)
class Parameterizations:
    """Empirical building models that shape the initial QES-Winds field.

    Codes follow QES: ``rooftop`` 0 none, 1 log profile, 2 vortex;
    ``upwind_cavity`` 0 none, 1 Röckle, 2 MVP, 3 HMVP; ``street_canyon`` 0 none,
    1 Röckle with Fackrell; ``wake`` 0 none, 1 Röckle, 2 modified Röckle,
    3 modified Röckle cavity with a spreading far wake and wake turbulence
    (experimental; see below); ``high_rise`` and ``sidewall`` 0 off, 1 on. ``wall_roughness`` is the wall
    roughness length in metres. Rooftop, street-canyon and sidewall models use
    the wake geometry, so they require ``wake > 0``.

    The zone codes default to the QES-Winds defaults. On top of them, with the
    default ``wake=2``, eight settings left at ``None`` resolve to the validated
    default package: ``tall_buildings=1``, ``edge_diffusion=0.072`` with
    ``edge_diffusion_keep_far_wake=True``, ``district_background=True``,
    ``lee_cavity="reflected_gated_v1"`` and, with ``street_canyon=1`` and no
    ``canyon_end_fade``, ``along_street_projection="signed"``,
    ``canyon_search="street_axis_v1"`` and ``along_street_profile="mw_cap_v1"``
    (``docs/validation.md``, "Default model package"). Each part selects itself
    from the buildings, so there is nothing to choose for a given city. With any
    other wake code (or with ``wake_blend``) they resolve to off (``"legacy"``),
    the combinations the package was not validated with. Set them explicitly to
    override; ``tall_buildings=0, edge_diffusion=0, district_background=False,
    lee_cavity="legacy", along_street_projection="legacy", canyon_search="legacy",
    along_street_profile="legacy"`` gives the QES-Winds model of earlier releases. ``pedestrian-v1`` qualifies only
    that earlier model, so the package makes an adaptive run
    ``unqualified_model_settings`` until the policy is re-qualified. QES's street
    intersection model is not implemented, so it is not offered.

    ``wake=3`` keeps the code-2 cavity but replaces its far wake: each
    building's shadow, widened by its separation bubble, spreads across the
    wind and in height (width 0.2 x behind the building), shelters the
    buildings behind it, and adds a wake turbulence 0.08 U_H² G. The result
    then carries ``result.wake`` (deficit and turbulence) and
    ``result.scalar_speed()``. It sets no far-wake cell flag (5).

    ``wake_blend`` (experimental, requires ``wake=2``) gives cavity and far-wake
    edges a Gaussian lateral spread per metre of downwind fetch. Zero keeps the
    original zones. The primary experimental value 0.072 is motivated by the
    plane mixing-layer growth measured by Brown and Roshko (1974).

    ``edge_diffusion`` (default 0.072 with ``wake=2``) spreads the hard edges of every zone like a
    shear layer. After all zones are written, the change they made to each layer's
    horizontal wind is spread by a Gaussian of width ``edge_diffusion`` times the
    distance along the wind to the nearest building, up- or downstream, at most
    150 m. Spreading stops at buildings, so the field next to a wall is kept. The
    default 0.072 is the plane mixing-layer growth measured by Brown and Roshko
    (1974). ``edge_diffusion_floor`` (cells, at most 1) keeps a
    minimum width that vanishes under refinement. Zero keeps the original
    zones. ``edge_diffusion_keep_far_wake=True`` leaves the code-2 far wake's own
    lateral profile alone: no across-wind spread between two far-wake cells, so its
    centreline stays the empirical one. It cannot be combined with ``wake=3`` or
    ``wake_blend``. See ``docs/edge-diffusion.md``.

    ``canyon_end_fade=True`` (experimental, needs ``street_canyon=1``) fades the
    street-canyon zone towards the field it replaced where the canyon region ends
    in open air, over half the canyon width with the canyon vortex's own profile.
    Without it the field steps from the canyon vortex straight back to the
    neighbouring wake. Cell flags are unchanged. See ``docs/edge-diffusion.md``.

    ``canyon_search`` and ``along_street_profile`` (default ``"street_axis_v1"`` and ``"mw_cap_v1"`` in the
    package, ``"legacy"`` otherwise; ``mw_v1`` is experimental; same requirements as the two settings
    below, and flat ground; an explicit ``canyon_search="legacy"`` leaves the profile ``"legacy"``). ``canyon_search="street_axis_v1"`` searches
    for the facing wall along each face's own outward normal, from every face at most 90 degrees from
    the wind (streets parallel to the wind included), as far as the wake length for wind normal to that
    face; the street width is measured normal to the face and the along-street wind is signed as with
    ``along_street_projection="signed"``. ``along_street_profile="mw_v1"`` writes the along-street speed
    with the profile of Wang (2012) as parameterized by Maison et al. (2022a), which slows the flow in
    streets within 45 degrees of the wind and is the log profile otherwise.
    ``along_street_profile="mw_cap_v1"`` (requires ``canyon_search="street_axis_v1"``) keeps production's
    canyon stage and then uses the street-axis search only to cap the along-street part of the existing
    field at that profile, on faces production's canyons did not write; it only moves a face component
    of the initial field toward zero, never raising or reversing it, and writes no vertical velocity or
    cell flag (the solve then redistributes the flow, so cells beside capped streets can get faster).
    See ``docs/SKEWED_VORTEX_PLAN.md`` (phases 5 and 5b) and
    ``docs/ALONG_STREET_PROFILE_PLAN.md``.

    ``canyon_vortex`` (experimental, default ``"legacy"``) and ``along_street_projection`` (default
    ``"signed"`` in the package, ``"legacy"`` otherwise) change the street-canyon zone (``street_canyon=1``) inside the canyons its search finds.
    ``along_street_projection="signed"`` writes the along-street wind as f (U.t) t for the street
    tangent t, the reference wind U and the log-profile height factor f. QES takes the magnitude of
    a quantity that is always -|sin|, so ``"legacy"`` always points the along-street wind against
    U.t. ``canyon_vortex="closed_loop_v1"`` replaces the cross-street vortex by a closed,
    divergence-free circulation, added after every other building model: on each face the search
    writes, a stream function psi = 0.25 U min(H, s) max(0, 4r(1 - r)) eta(1 - eta^2) for the
    signed cross-street reference speed U, roof reference height H, canyon width s, fractional
    position r across the street and edge height eta = z/H. The horizontal increment reverses at
    eta = 1/sqrt(3). psi is limited to the profile's own largest slopes (4 M g / s across, 2 M / H in
    height, M = 0.25 |U| min(H, s), the 1x bound), so the circulation ends no faster at the end of
    a canyon than at its walls or roof. Both scale with the inflow speed. Neither changes the
    cell flags. Neither can be combined with ``canyon_end_fade``, ``wake=3`` or ``wake_blend``,
    and the circulation needs flat ground. ``closed_loop_v1`` is validated only together with
    ``signed``. The constants and their provenance are in ``docs/SKEWED_VORTEX_PLAN.md`` and
    ``dtcc-sim-comparison/SMOOTH_VORTEX.md``; ``result.metadata["canyon_circulation"]`` reports the
    loops, the limited loops, the peak increments and the local conservation check.

    ``lee_cavity`` (default ``"reflected_gated_v1"`` with ``wake=2``, ``"legacy"`` otherwise; any other
    value requires ``wake=2`` without ``wake_blend``) sets the direction of the code-2 wake cavity. ``"legacy"`` writes the reversed incident wind -U
    behind every lee face. ``"reflected_v1"`` writes the incident wind reflected in the lee face,
    -(U.n) n + (U.t) t for the face's outward normal n and tangent t: the recirculation across the
    face is kept, and the flow along the face continues in the wind's own sense. The speed, the
    extent and the cell flags of the cavity are unchanged, and with the wind normal to a face the two
    are identical. ``"reflected_gated_v1"`` reflects only on lee faces turned more than 22.5 degrees from
    the wind (plus 0.01 degrees, so a face on the boundary is legacy) and keeps the legacy cavity on the
    rest, where the reflected direction did not match dtcc-sim. It is part of the default package: on
    held-out dtcc-sim cases it turns the cavity's direction robustly closer to the reference, with no harm on
    AIJ; its accepted cost is AIJ Case D at 45 degrees (``docs/validation.md``). ``"reflected_v1"`` stays
    opt-in. See ``OBLIQUE_CAVITY_PLAN.md``.

    ``district_background`` (default on with ``wake=2``) slows the initial wind inside
    dense districts, where no building zone reaches: per neighbourhood (200 m)
    the frontal area index lambda_f for the wind direction sets a weight that
    rises from 0 at lambda_f = 0.2 to 1 at 0.3, and below 1.8 times the mean
    building height the approach profile is blended towards an urban log law
    (roughness 0.05 H). Sparse districts are unchanged. The roughness was chosen
    on AIJ Case E and no validation case lies inside the lambda_f band; see
    ``docs/district-background.md``.

    ``angle_fade`` (degrees, experimental) replaces the on/off test of the sidewall
    zone and the upwind cavity. QES applies both to a wall only within 10 degrees
    of its aligned direction, so a whole zone appears between two wind
    directions. With a half-width h the zone has full strength up to 10 - h
    degrees and fades to nothing at 10 + h. ``0`` keeps the switch; ``2.5`` is
    the validated value (``docs/angle-fade.md``). Cell flags keep the switch.

    ``tall_buildings=1`` (default with ``wake=2``; opt-in with ``wake=3``) gives a
    building much taller than its neighbours a zone of faster air near the
    ground beside it and reversed flow in front of it, from published speed
    ratios; part of that rise is carried as turbulence in ``result.wake.tke``.
    With ``wake=3`` the far-wake deficits also combine by the root sum of
    squares instead of the largest, so that weak wakes that overlap add up in
    a dense fabric. With ``wake=2`` there is no deficit field: ``result.wake``
    has a zero deficit and the zone's turbulence, and cavity cells are left
    alone. It is a model of the scalar speed (``result.scalar_speed()``): the
    direction of the mean flow near a tall building is not reliable. Heights
    must be full-scale metres. See ``docs/tall-buildings.md``.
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
        fade = real(self.angle_fade, "angle_fade", nonnegative=True)
        if fade > 10.0:
            raise ValueError("angle_fade must be at most 10 degrees")
        object.__setattr__(self, "angle_fade", fade)
        blend = real(self.wake_blend, "wake_blend", nonnegative=True)
        if blend > 0.5:
            raise ValueError("wake_blend must be at most 0.5")
        if blend > 0 and self.wake != 2:
            raise ValueError("wake_blend requires wake=2")
        object.__setattr__(self, "wake_blend", blend)
        diffusion = real(self.edge_diffusion, "edge_diffusion", nonnegative=True)
        if diffusion > 0.5:
            raise ValueError("edge_diffusion must be at most 0.5")
        floor = real(self.edge_diffusion_floor, "edge_diffusion_floor", nonnegative=True)
        if floor > 1:
            raise ValueError("edge_diffusion_floor must be at most 1 cell")
        if floor > 0 and diffusion == 0:
            raise ValueError("edge_diffusion_floor requires edge_diffusion")
        if diffusion > 0 and (self.wake == 3 or blend > 0):
            raise ValueError("edge_diffusion cannot be combined with wake=3 or wake_blend")
        object.__setattr__(self, "edge_diffusion", diffusion)
        object.__setattr__(self, "edge_diffusion_floor", floor)
        keep = self.edge_diffusion_keep_far_wake
        if type(keep) is not bool:
            raise ValueError("edge_diffusion_keep_far_wake must be a bool")
        if keep and diffusion == 0:
            raise ValueError("edge_diffusion_keep_far_wake requires edge_diffusion")
        if type(self.canyon_end_fade) is not bool:
            raise ValueError("canyon_end_fade must be a bool")
        if self.canyon_end_fade and self.street_canyon != 1:
            raise ValueError("canyon_end_fade requires street_canyon=1")
        if self.canyon_vortex not in _CANYON_VORTEX:
            raise ValueError("canyon_vortex must be legacy or closed_loop_v1")
        if self.along_street_projection not in _ALONG_STREET:
            raise ValueError("along_street_projection must be legacy or signed")
        if self.canyon_vortex != "legacy" or self.along_street_projection != "legacy":
            # Same messages as the native ParameterizationFlags (WindModelInputs.h).
            if self.street_canyon != 1:
                raise ValueError("canyon_vortex and along_street_projection require street_canyon=1")
            if self.canyon_end_fade:
                raise ValueError("canyon_vortex and along_street_projection cannot be combined with canyon_end_fade")
            if self.wake == 3 or blend > 0:
                raise ValueError("canyon_vortex and along_street_projection cannot be combined with wake=3 or wake_blend")
        if self.canyon_search not in _CANYON_SEARCH:
            raise ValueError("canyon_search must be legacy or street_axis_v1")
        if self.along_street_profile not in _ALONG_PROFILE:
            raise ValueError("along_street_profile must be legacy, mw_v1 or mw_cap_v1")
        if self.along_street_profile == "mw_cap_v1" and self.canyon_search != "street_axis_v1":
            raise ValueError("along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1")
        if self.canyon_search != "legacy" or self.along_street_profile != "legacy":
            # Same messages as the native ParameterizationFlags (WindModelInputs.h).
            if self.street_canyon != 1:
                raise ValueError("canyon_search and along_street_profile require street_canyon=1")
            if self.canyon_end_fade:
                raise ValueError("canyon_search and along_street_profile cannot be combined with canyon_end_fade")
            if self.wake == 3 or blend > 0:
                raise ValueError("canyon_search and along_street_profile cannot be combined with wake=3 or wake_blend")
        if self.lee_cavity not in _LEE_CAVITY:
            raise ValueError("lee_cavity must be legacy, reflected_v1 or reflected_gated_v1")
        if self.lee_cavity != "legacy" and (self.wake != 2 or blend > 0):
            # Same message as the native ParameterizationFlags (WindModelInputs.h).
            raise ValueError("lee_cavity requires wake=2 without wake_blend")
        if type(self.district_background) is not bool:
            raise ValueError("district_background must be a bool")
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
        model.wall_roughness = self.wall_roughness
        model.angle_fade = self.angle_fade
        model.wake_blend = self.wake_blend
        model.edge_diffusion = self.edge_diffusion
        model.edge_diffusion_floor = self.edge_diffusion_floor
        model.edge_diffusion_keep_far_wake = self.edge_diffusion_keep_far_wake
        model.canyon_end_fade = self.canyon_end_fade
        model.district_background = self.district_background
        model.canyon_vortex = _CANYON_VORTEX.index(self.canyon_vortex)
        model.along_street_projection = _ALONG_STREET.index(self.along_street_projection)
        model.canyon_search = _CANYON_SEARCH.index(self.canyon_search)
        model.along_street_profile = _ALONG_PROFILE.index(self.along_street_profile)
        model.lee_cavity = _LEE_CAVITY.index(self.lee_cavity)

    @classmethod
    def _from_model(cls, model):
        """The settings a native ModelSettings carries."""
        return cls(**{name: getattr(model, f"{name}_flag") for name in _FLAG_MAXIMA},
                   wall_roughness=model.wall_roughness, angle_fade=model.angle_fade, wake_blend=model.wake_blend,
                   edge_diffusion=model.edge_diffusion, edge_diffusion_floor=model.edge_diffusion_floor,
                   edge_diffusion_keep_far_wake=bool(model.edge_diffusion_keep_far_wake),
                   canyon_end_fade=bool(model.canyon_end_fade),
                   district_background=bool(model.district_background),
                   canyon_vortex=_CANYON_VORTEX[model.canyon_vortex],
                   along_street_projection=_ALONG_STREET[model.along_street_projection],
                   canyon_search=_CANYON_SEARCH[model.canyon_search],
                   along_street_profile=_ALONG_PROFILE[model.along_street_profile],
                   lee_cavity=_LEE_CAVITY[model.lee_cavity])
