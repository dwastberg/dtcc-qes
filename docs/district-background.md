# District background

Part of the default model package: with `wake=2`, `wind.Parameterizations()` resolves to
`district_background=True` (see "Default model package" in [validation](validation.md)). It selects
itself from the buildings: sparse districts are bitwise unchanged. `district_background=False` turns it
off; with other wake codes it resolves to off.

## What it changes

QES-Winds starts from the approach profile everywhere. Building zones (cavities, wakes, canyons,
sidewalls) then shape the flow near buildings, but a street no zone reaches keeps the approach speed.
In AIJ Case E (a dense low-rise district) such streets read 0.65–0.68 of the reference speed in the
model and 0.37–0.48 in the wind tunnel; in Case D (low blocks along wide straight streets) the model
and the measurements agree there. The difference is the flow regime: in a dense district the wind skims
over the roofs and the streets are sheltered as a whole; in a sparse one they are not.

Per neighbourhood (a disk of 200 m around each point):

- H is the area-weighted mean building height and λf the frontal area index for the wind direction
  (frontal area of the buildings, from their cross-wind extent times their height, over the disk area).
- The weight w = smoothstep((λf − 0.2) / 0.1) is 0 below λf = 0.2 and 1 above 0.3: the band where the
  roughness length peaks and wake interference gives way to skimming flow (Grimmond and Oke 1999;
  Macdonald et al. 1998).
- Below z_b = 1.8 H (the roughness-sublayer depth of regular arrays, Cheng, Hayden, Robins and Castro)
  the initial speed becomes (1 − w) U_a(z) + w U_c(z), where U_c is a shifted log law of roughness
  0.05 H matched to the approach profile U_a at z_b: U_c(z) = U_a(z_b) ln(1 + z/z0) / ln(1 + z_b/z0).
  The direction is unchanged.

The background is applied before any zone, so the zones and the edge diffusion see it. The
tall-building zone keeps the undisturbed approach flow as its reference, as its published ratios are
defined (corner streams bring down air from above the canopy).
Buildings are binned by centroid on a 10 m grid; the cost is negligible.

## Limits

These were accepted with the default package.

- The λf band and both shape constants come from the literature; **no validation case lies inside the
  band** (D: λf 0.13–0.18, E: 0.30–0.36, C: below 0.05). Only the two ends are tested.
- Published canopy profiles are spatial averages that include the wakes; this law is applied under the
  zones and was chosen on Case E (z0 = 0.05 H against 0.1 H). Section 9 of `CASE_D_PLAN.md` lists every
  variant tried, including the exponential canopy law, which was far too slow.
- At the edge of a dense district each neighbourhood includes open ground, so the weight rises over
  about 200 m. In Case E's 400 m model city the probes get a median weight of 0.5–0.8.

## What it does

In the default package (full AIJ campaign; `CASE_D_PLAN.md` sections 12–13), it is what separates the
package that passes from the one that fails: without it the tall-building zone and edge diffusion harm
Case E after construction (hit rate −0.034 at 1 m) and show no benefit; with it, Case E's thermistor hit
rate rises by 0.05–0.06 in both states and |bias| falls by 0.03–0.05, with no harm on the windiest
observations (after construction their relative bias improves by 0.02). Cases A–D are identical with and
without it.

An earlier package (section 10.2) took the tall-building zone's reference speed from this slowed
background, which over-slowed E's windiest observations (−0.118 → −0.210); the zone now uses the
undisturbed approach flow.
