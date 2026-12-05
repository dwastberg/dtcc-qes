"""Building and city builders for footprint tests, and the prepare/finalize steps they exercise."""







import numpy as np




from shapely.geometry import box




from dtcc_core.model import (
    Building,
    City,
    GeometryType,
    Surface,
)






from dtcc_qes._footprints import prepare_footprints


from dtcc_qes.footprints import Footprints


def surface(polygon, z=0):
    return Surface(
        vertices=np.c_[
            polygon.exterior.coords, np.full(len(polygon.exterior.coords), z)
        ],
        holes=[np.c_[h.coords, np.full(len(h.coords), z)] for h in polygon.interiors],
    )


def building(name, polygon, height, z=0):
    value = Building(id=name)
    value.measured_height = height
    value.add_geometry(surface(polygon, z), GeometryType.LOD0)
    return value


def city(*buildings):
    value = City()
    value.add_buildings(list(buildings))
    return value


def boxes(blocks):
    """A city of LOD0 boxes from (x0, y0, x1, y1, height) tuples, named b0, b1, ..."""
    return city(*(building(f"b{n}", box(x0, y0, x1, y1), float(height))
                  for n, (x0, y0, x1, y1, height) in enumerate(blocks)))


def prepare(value, **kwargs):
    return prepare_footprints(value, settings=Footprints(min_detail=0.01, **kwargs))


def finalize(prepared, **kwargs):
    from dtcc_qes._footprints import finalize_footprints

    defaults = dict(
        effective_faces=np.arange(0, 41),
        origin=(-20, -20, 0),
        shape=(40, 60, 80),
        resolution=1,
    )
    return finalize_footprints(prepared, **(defaults | kwargs))
