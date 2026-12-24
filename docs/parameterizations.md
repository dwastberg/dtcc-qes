# Building parameterizations

Reference for `wind.Parameterizations`, the settings of the empirical building models.

Empirical building models that shape the initial QES-Winds field.

Codes follow QES: `rooftop` 0 none, 1 log profile, 2 vortex;
`upwind_cavity` 0 none, 1 Röckle, 2 MVP, 3 HMVP; `street_canyon` 0 none,
1 Röckle with Fackrell; `wake` 0 none, 1 Röckle, 2 modified Röckle,
3 modified Röckle cavity with a spreading far wake and wake turbulence
(experimental; see below); `high_rise` and `sidewall` 0 off, 1 on. `wall_roughness` is the wall
roughness length in metres. Rooftop, street-canyon and sidewall models use
the wake geometry, so they require `wake > 0`.

## Default package

The zone codes default to the QES-Winds defaults. On top of them, with the
default `wake=2`, eight settings left at `None` resolve to the validated
default package: `tall_buildings=1`, `edge_diffusion=0.072` with
`edge_diffusion_keep_far_wake=True`, `district_background=True`,
`lee_cavity="reflected_gated_v1"` and, with `street_canyon=1` and no
`canyon_end_fade`, `along_street_projection="signed"`,
`canyon_search="street_axis_v1"` and `along_street_profile="mw_cap_v1"`
([validation.md](validation.md), "Default model package"). Each part selects itself
from the buildings, so there is nothing to choose for a given city. With any
other wake code (or with `wake_blend`) they resolve to off (`"legacy"`),
the combinations the package was not validated with. Set them explicitly to
override; `tall_buildings=0, edge_diffusion=0, district_background=False,
lee_cavity="legacy", along_street_projection="legacy", canyon_search="legacy",
along_street_profile="legacy"` gives the QES-Winds model of earlier releases. QES's street
intersection model is not implemented, so it is not offered.

## Spreading wake

`wake=3` keeps the code-2 cavity but replaces its far wake: each
building's shadow, widened by its separation bubble, spreads across the
wind and in height (width 0.2 x behind the building), shelters the
buildings behind it, and adds a wake turbulence 0.08 U_H² G. The result
then carries `result.wake` (deficit and turbulence) and
`result.scalar_speed()`. It sets no far-wake cell flag (5).

## Wake blend

`wake_blend` (experimental, requires `wake=2`) gives cavity and far-wake
edges a Gaussian lateral spread per metre of downwind fetch. Zero keeps the
original zones. The primary experimental value 0.072 is motivated by the
plane mixing-layer growth measured by Brown and Roshko (1974).

## Edge diffusion

`edge_diffusion` (default 0.072 with `wake=2`) spreads the hard edges of every zone like a
shear layer. After all zones are written, the change they made to each layer's
horizontal wind is spread by a Gaussian of width `edge_diffusion` times the
distance along the wind to the nearest building, up- or downstream, at most
150 m. Spreading stops at buildings, so the field next to a wall is kept. The
default 0.072 is the plane mixing-layer growth measured by Brown and Roshko
(1974). `edge_diffusion_floor` (cells, at most 1) keeps a
minimum width that vanishes under refinement. Zero keeps the original
zones. `edge_diffusion_keep_far_wake=True` leaves the code-2 far wake's own
lateral profile alone: no across-wind spread between two far-wake cells, so its
centreline stays the empirical one. It cannot be combined with `wake=3` or
`wake_blend`. See [edge-diffusion.md](edge-diffusion.md).

## Canyon end fade

`canyon_end_fade=True` (experimental, needs `street_canyon=1`) fades the
street-canyon zone towards the field it replaced where the canyon region ends
in open air, over half the canyon width with the canyon vortex's own profile.
Without it the field steps from the canyon vortex straight back to the
neighbouring wake. Cell flags are unchanged. See [edge-diffusion.md](edge-diffusion.md).

## Along-street direction

`along_street_projection` (default `"signed"` in the package, `"legacy"` otherwise; needs
`street_canyon=1` and cannot be combined with `canyon_end_fade`, `wake=3` or `wake_blend`)
sets the sense of the along-street wind inside the canyons the street-canyon zone finds.
`"signed"` writes it as f (U.t) t for the street tangent t, the reference wind U and the
log-profile height factor f. QES takes the magnitude of a quantity that is always -|sin|, so
`"legacy"` always points the along-street wind against U.t. Cell flags are unchanged.

## Along-street speed bound

`canyon_search` and `along_street_profile` (default `"street_axis_v1"` and `"mw_cap_v1"` in the
package, `"legacy"` otherwise; always set together; same requirements as
`along_street_projection`, and flat ground; an explicit `canyon_search="legacy"` leaves the profile
`"legacy"`) bound the along-street speed in streets. After the street-canyon zone, a second search
looks for the facing wall along each face's own outward normal, from every face at most 90 degrees
from the wind (streets parallel to the wind included), as far as the wake length for wind normal to
that face, and caps the along-street part of the existing field at the profile of Wang (2012) as
parameterized by Maison et al. (2022a), on faces the canyon zone did not write. The profile slows the
flow in streets within 45 degrees of the wind and is the log profile otherwise. The bound only moves a
face component of the initial field toward zero, never raising or reversing it, and writes no vertical
velocity or cell flag; the solve then redistributes the flow, so cells beside capped streets can get
faster.

## Lee cavity

`lee_cavity` (default `"reflected_gated_v1"` with `wake=2`, `"legacy"` otherwise; any other
value requires `wake=2` without `wake_blend`) sets the direction of the code-2 wake cavity.
`"legacy"` writes the reversed incident wind -U behind every lee face. `"reflected_gated_v1"`
writes, behind lee faces turned more than 22.5 degrees from the wind (plus 0.01 degrees, so a face on
the boundary is legacy), the incident wind reflected in the face, -(U.n) n + (U.t) t for the face's
outward normal n and tangent t: the recirculation across the face is kept, and the flow along the
face continues in the wind's own sense. The speed, the extent and the cell flags of the cavity are
unchanged. See [validation.md](validation.md) for the evidence and the accepted costs.

## District background

`district_background` (default on with `wake=2`) slows the initial wind inside
dense districts, where no building zone reaches: per neighbourhood (200 m)
the frontal area index lambda_f for the wind direction sets a weight that
rises from 0 at lambda_f = 0.2 to 1 at 0.3, and below 1.8 times the mean
building height the approach profile is blended towards an urban log law
(roughness 0.05 H). Sparse districts are unchanged. The roughness was chosen
on AIJ Case E and no validation case lies inside the lambda_f band; see
[district-background.md](district-background.md).

## Angle fade

`angle_fade` (degrees, experimental) replaces the on/off test of the sidewall
zone and the upwind cavity. QES applies both to a wall only within 10 degrees
of its aligned direction, so a whole zone appears between two wind
directions. With a half-width h the zone has full strength up to 10 - h
degrees and fades to nothing at 10 + h. `0` keeps the switch; `2.5` is
the validated value ([angle-fade.md](angle-fade.md)). Cell flags keep the switch.

## Tall buildings

`tall_buildings=1` (default with `wake=2`; opt-in with `wake=3`) gives a
building much taller than its neighbours a zone of faster air near the
ground beside it and reversed flow in front of it, from published speed
ratios; part of that rise is carried as turbulence in `result.wake.tke`.
With `wake=3` the far-wake deficits also combine by the root sum of
squares instead of the largest, so that weak wakes that overlap add up in
a dense fabric. With `wake=2` there is no deficit field: `result.wake`
has a zero deficit and the zone's turbulence, and cavity cells are left
alone. It is a model of the scalar speed (`result.scalar_speed()`): the
direction of the mean flow near a tall building is not reliable. Heights
must be full-scale metres. See [tall-buildings.md](tall-buildings.md).
