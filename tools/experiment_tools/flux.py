"""Dimensionless net-flux comparison for the assessed native control volume."""
import math

# Same order as the plan's dimensionless RMS-divergence floor; frozen before
# the revised city campaign. One cell's area is not a whole-domain flux scale.
RELATIVE_FLUX_FLOOR = 1e-6


def open_boundary_area(width,depth,height):
    dimensions=(float(width),float(depth),float(height))
    if not all(math.isfinite(v) and v>0 for v in dimensions):
        raise ValueError("Boundary dimensions must be positive and finite")
    x,y,z=dimensions
    return 2*z*(x+y)+x*y  # Four lateral sides and top; ground is impermeable.


def relative_flux_difference(actual,reference,reference_speed,area):
    values=tuple(float(v) for v in (actual,reference,reference_speed,area))
    if not all(math.isfinite(v) for v in values) or min(values[2:])<=0:
        raise ValueError("Flux comparison requires finite values and positive speed/area")
    return abs(values[0]-values[1])/(values[2]*values[3])
