"""Frozen mechanism cases of the E5a momentum pilot, self-contained.

Copied on 2026-11-17 from the git-ignored local archive, unchanged in content:
experiments/tools/cases.py (add_block, mechanism), experiments/e1a/cases.py (the eight canopies),
experiments/e0e/mechanisms.py (tower mechanisms) and experiments/e5a/cases.py (the E5a names).
Each `arguments(...)` returns the inputs of one dtcc-qes run: city, profile, probes, reference_speed and
the keyword arguments of wind.run (`run`).
"""
from types import SimpleNamespace

import numpy as np
from dtcc_core.model import Building, City, GeometryType, Surface
from dtcc_qes import wind


def add_block(city, name, x, y, width, depth, height):
    building = Building(id=name)
    building.measured_height = height
    building.add_geometry(Surface(vertices=np.array([
        [x, y, 0.], [x, y + depth, 0.], [x + width, y + depth, 0.], [x + width, y, 0.]
    ])), GeometryType.LOD0)
    city.add_building(building)


def mechanism(name="blocked", resolution=2., direction=270., *, iterations=4000, precision="float64"):
    """Small numerical controls: blocked, stretched, empty and the 6 x 6 tower canopies (towerH)."""
    city = City(id=f"mechanism-{name}")
    if name in ("blocked", "stretched"):
        add_block(city, "block", 16., 16., 8., 8., 10.)
    elif name.startswith("tower"):
        spacing = 50.  # (20/50)^2 = 0.16 plan density
        for j in range(6):
            for i in range(6):
                height = float(name.removeprefix("tower")) if (i, j) == (3, 3) else 10.
                add_block(city, f"block-{i}-{j}", 50. + spacing * i, 50. + spacing * j, 20., 20., height)
    elif name != "empty":
        raise ValueError(f"Unknown mechanism {name}")
    tower = name.startswith("tower")
    bounds = (0., 0., 0., 400., 400., 100.) if tower else (0., 0., 0., 40., 40., 40.)
    grid = None
    if name == "stretched":
        lower = np.arange(0., 12. + resolution / 2, resolution)
        grid = wind.VerticalGrid.from_faces(np.r_[lower, 16., 22., 32., 40.])
    probes = np.array([[x, y, 2.] for y in (8., 20., 32.) for x in (8., 20., 32.)])
    if tower:
        probes = np.array([[x, y, z] for z in (2., 12., 32., 62.)
                           for y in (140., 190., 240.) for x in (140., 190., 240.)])
    return dict(city=city, profile=wind.LogProfile(5., direction),
                probes=SimpleNamespace(ids=np.arange(1, len(probes) + 1), xyz=probes), reference_speed=5.,
                run=dict(resolution=resolution, bounds=bounds, vertical_grid=grid,
                         solver=wind.Solver(precision=precision, tolerance=1e-12 if precision == "float64" else 1.2e-7,
                                            max_iterations=iterations), turbulence=None, footprints=None,
                         max_cells=20_000_000))


def canopy_matrix():
    """E1a/E1b's eight canopies: 6 x 6 blocks of 20 x 20 x 10 m, plan density 0.16 or 0.36, aligned or staggered, 0 or 45 deg."""
    cases = [dict(name=f"canopy-{density:g}-{layout}-{angle}", density=density, layout=layout, angle=angle,
                  direction=270. - angle, resolution=2., wake_mode="default")
             for density in (.16, .36) for layout in ("aligned", "staggered") for angle in (0, 45)]
    cases.extend(dict(cases[0], name=f"wake-audit-{wake}", wake_mode=wake) for wake in ("off", "only"))
    return cases


def canopy_arguments(d):
    city = City(id=d["name"])
    pitch = 20 / np.sqrt(d["density"])
    for j in range(6):
        for i in range(6):
            add_block(city, f"block-{i}-{j}", 50 + i * pitch + (pitch / 2 if d["layout"] == "staggered" and j % 2 else 0),
                      50 + j * pitch, 20, 20, 10)
    # Approach, row-by-row street interiors, roof and downstream profiles.
    xs = np.unique(np.r_[20., 40., 50 + np.arange(6) * pitch + 25., 50 + 5 * pitch + 35., 370.])
    ys = np.unique(np.r_[30., 50 + np.arange(5) * pitch + 25., 370.])
    xyz = np.array([[x, y, z] for z in (2., 5., 8., 9., 10., 11., 12., 16., 20.) for y in ys for x in xs])
    parameters = wind.Parameterizations()
    if d["wake_mode"] != "default":
        parameters = wind.Parameterizations(wake=0 if d["wake_mode"] == "off" else 2,
                                            rooftop=0, street_canyon=0, sidewall=0)
    return dict(city=city, profile=wind.LogProfile(5., d["direction"], roughness_length=.03),
                probes=SimpleNamespace(ids=np.arange(1, len(xyz) + 1), xyz=xyz), reference_speed=5.,
                run=dict(resolution=2., bounds=(0., 0., 0., 400., 400., 60.),
                         solver=wind.Solver(precision="float64", tolerance=1e-12, max_iterations=32000),
                         turbulence=None, footprints=wind.Footprints(min_detail=.1, exposed_faces=True),
                         parameterizations=parameters))


def tower_matrix():
    """E0e's low-density canopy with a centred 30 or 60 m tower (and the canopy alone), 0 and 45 deg; one podium case."""
    cases = []
    for height in (10, 30, 60):
        for angle in (0, 45):
            cases.append(dict(name=f'{"canopy" if height == 10 else "tower" + str(height)}-{angle}deg',
                              mechanism=f"tower{height}", relative_angle=angle, direction=270. - angle,
                              parent=f"canopy-{angle}deg", resolution=2.))
    cases.append(dict(name="podium60-0deg", mechanism="podium60", relative_angle=0, direction=270.,
                      parent="canopy-0deg", resolution=2.))
    return cases


def tower_arguments(descriptor):
    name = descriptor["mechanism"]
    args = mechanism("tower60" if name == "podium60" else name,
                     resolution=descriptor["resolution"], direction=descriptor["direction"], iterations=32000)
    args["run"]["footprints"] = wind.Footprints(min_detail=.1)
    if name == "podium60":
        # Disjoint podium ring and tower footprints represent the stepped solid.
        podium = Building(id="podium-ring")
        podium.measured_height = 10.
        outer = np.array([[190., 190., 0.], [230., 190., 0.], [230., 230., 0.], [190., 230., 0.]])
        hole = np.array([[200., 200., 0.], [200., 220., 0.], [220., 220., 0.], [220., 200., 0.]])
        podium.add_geometry(Surface(vertices=outer, holes=[hole]), GeometryType.LOD0)
        args["city"].add_building(podium)
    return args


def arguments(name):
    """The E5a pilot's named cases: dense-canopy-0 (density 0.36, aligned, 0 deg), tower60-0, wall-0, empty-check."""
    if name == "dense-canopy-0":
        return canopy_arguments(canopy_matrix()[4])
    if name == "tower60-0":
        return tower_arguments(next(d for d in tower_matrix() if d["name"] == "tower60-0deg"))
    if name == "wall-0":
        city = City(id="e5-wall-0")
        add_block(city, "wall", 50., 50., 30., 20., 20.)
        xyz = np.array([[x, y, z] for z in (1., 2., 5., 10., 15., 20., 25., 40.)
                        for y in (40., 50., 60., 70., 80.)
                        for x in (20., 30., 40., 45., 48., 49., 60., 80., 81., 85., 90., 100., 120., 160., 220.)])
        return dict(city=city, profile=wind.LogProfile(5., 270., roughness_length=.03),
                    probes=SimpleNamespace(ids=np.arange(1, len(xyz) + 1), xyz=xyz), reference_speed=5.,
                    run=dict(resolution=2., bounds=(0., 0., 0., 240., 180., 120.),
                             solver=wind.Solver(precision="float64", tolerance=1e-12, max_iterations=32000),
                             turbulence=None, footprints=wind.Footprints(min_detail=.1, exposed_faces=True)))
    if name == "empty-check":
        args = mechanism("empty", iterations=32000)
        args["profile"] = wind.LogProfile(5., 270., roughness_length=.03)
        args["run"]["bounds"] = (0., 0., 0., 32., 32., 32.)
        args["run"]["vertical_grid"] = wind.VerticalGrid.from_faces(np.arange(33.))
        return args
    raise ValueError(name)
