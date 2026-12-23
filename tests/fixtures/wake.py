"""One isolated building for spreading-wake tests."""
from shapely.geometry import box
from dtcc_qes import wind
from fixtures.footprints import building, city

# One 20 x 30 x 20 m building on a 2 m grid: the investigation's wake-edge and direction setup.
SINGLE = dict(resolution=2.0, bounds=(0, 0, 0, 200, 200, 60), solver=wind.Solver(method="sor", stop="multiplier_change", max_iterations=400))


def single():
    return city(building("b", box(90, 85, 110, 115), 20.0))
