"""Case matrix for checking dtcc-sim as a direction reference. Needs only NumPy.

The study asks two questions before dtcc-sim is used to judge street-canyon changes.

1. Is the dtcc-sim flow **direction** in the street gaps stable under mesh refinement and
   symmetric for mirrored inflow? Speed is reported but not trusted as exactly.
2. With a usable reference, which QES along-street projection and circulation produce
   the right directions, including at oblique street ends and for winds whose
   along-street component has the opposite sign?

Each run is a case (geometry and wind) plus a maximum dtcc-sim mesh size. QES uses
only the case. Runs are listed in priority order so a partial campaign stays useful.
"""

import copy
import math

# Southeast demo rows run along (3, 1) in east-north coordinates and the gaps
# between them along (-1, 3): see gap_attribution.gap_ids. The gap tangent points
# north-northwest and the normal east-northeast.
DEMO_TANGENT = (-1 / math.sqrt(10), 3 / math.sqrt(10))
DEMO_NORMAL = (3 / math.sqrt(10), 1 / math.sqrt(10))
DEMO_NORMAL_BEARING = math.degrees(math.atan2(DEMO_NORMAL[0], DEMO_NORMAL[1]))

# Idealized street: two 10 m wide, 120 m long, 16 m tall blocks with a 20 m gap
# (H/W = 0.8, inside the QES canyon search). The domain is larger than the
# earlier sign check so that dtcc-sim has fetch on every inflow face.
STREET_DOMAIN = [0, 0, 0, 240, 240, 80]
STREET_BLOCKS = ((100, 110), (130, 140))
STREET_SPAN = (60, 180)
STREET_HEIGHT = 16.0
STREET_GAP = (110, 130)
STREET_ROI = (90, 30, 150, 210)
STREET_CENTRE_Y = 0.5 * sum(STREET_SPAN)
STREET_TANGENT = (0.0, 1.0)
STREET_NORMAL = (1.0, 0.0)

DEMO_HEIGHTS = (1.75, 5.0, 10.0)
STREET_HEIGHTS = (1.75, 5.0, 10.0, 14.0)
DEMO_SPACING = 2.0
STREET_SPACING = 1.0
WIND = dict(speed=5.0, reference_height=10.0, roughness_length=0.5, wall_function_height=2.0)

# Default mesh pairs. 12.5 m is the size behind the existing demo reference.
DEMO_MESHES = (12.5, 6.25)
# The street's fine mesh is 6.25/√2 ≈ 4.4 m, not 3.125 m. At 3.125 m the mesh has 2.28 M cells
# (8× 6.25 m). dtcc-sim's serial ILU(2) velocity preconditioner then exceeds 32-bit PETSc
# indices after using 20 GB (2026-12-17). 4.4 m has 0.82 M cells (2.85×).
STREET_MESHES = (6.25, 4.4)


def obliquity(direction):
    """Angle in degrees from the demo gap normal to the flow, positive toward the tangent."""
    toward = (direction + 180.0) % 360.0
    return (DEMO_NORMAL_BEARING - toward + 180.0) % 360.0 - 180.0


def demo_case(base, direction):
    """The saved demo city with a different meteorological wind direction."""
    if base.get("kind", "demo") != "demo":
        raise ValueError("Expected the demo case.json")
    case = copy.deepcopy(base)
    case["wind"]["direction"] = float(direction)
    return case


def street_case(angle):
    """Two parallel blocks. Positive angles turn eastward flow toward north."""
    x0, x1 = STREET_DOMAIN[0], STREET_DOMAIN[3]
    if not (x0 < STREET_BLOCKS[0][0] and STREET_BLOCKS[1][1] < x1):
        raise ValueError("Street blocks must lie inside the domain")
    south, north = STREET_SPAN
    return dict(
        kind="street",
        crs="EPSG:3006",
        roi=list(STREET_ROI),
        domain=list(STREET_DOMAIN),
        buildings=[
            dict(height=STREET_HEIGHT, rings=[[[a, south], [b, south], [b, north], [a, north]]])
            for a, b in STREET_BLOCKS
        ],
        wind=dict(direction=(270.0 - angle) % 360.0, **WIND),
        angle=float(angle),
    )


def case_name(kind, value):
    if kind == "demo":
        return f"demo-{value:g}"
    return f"street{value:+g}"


def mesh_label(size):
    return f"m{size:g}"


# (kind, direction for the demo or angle for the street, mesh size). Demo directions
# are among the 16 used by the comfort product: 225° reverses the along-gap component
# of 270° and 292.5° keeps its sign at larger obliquity. The existing 270° demo
# reference at 12.5 m already lives in output/sim.npz.
RUNS = (
    ("street", 30.0, 6.25),
    ("street", -30.0, 6.25),
    ("demo", 270.0, 6.25),
    ("demo", 225.0, 12.5),
    ("demo", 292.5, 12.5),
    ("street", 30.0, 4.4),
    ("street", 0.0, 6.25),
    ("street", 45.0, 6.25),
    ("demo", 225.0, 6.25),
    ("demo", 292.5, 6.25),
    ("street", 15.0, 6.25),
    ("street", -30.0, 4.4),
) + (
    # Phase 5 held-out cases (SKEWED_VORTEX_PLAN.md, phase 5, declared 2026-12-19): never used to
    # choose or revise the search or the profile. 37.5° is just past the current search limit; 67.5°
    # and demo 337.5° are nearly parallel to the street.
    ("demo", 247.5, 12.5),
    ("demo", 202.5, 12.5),
    ("street", 37.5, 6.25),
    ("street", 67.5, 6.25),
    ("demo", 337.5, 12.5),
    ("demo", 247.5, 6.25),
    ("demo", 202.5, 6.25),
    ("street", 37.5, 4.4),
    ("street", 67.5, 4.4),
    ("demo", 337.5, 6.25),
) + (
    # Oblique cavity phase 0d (OBLIQUE_CAVITY_PLAN.md rev 2): the second mesh for the two development
    # streets that have only one, so that both become mesh-paired before phase 2 is scored.
    ("street", 15.0, 4.4),
    ("street", 45.0, 4.4),
)
PHASE5_HELD_OUT = {("demo", 247.5), ("demo", 202.5), ("street", 37.5), ("street", 67.5), ("demo", 337.5)}
BASELINE = ("demo", 270.0, 12.5)


def runs(*, include_baseline=False):
    """Run identifiers in priority order."""
    listed = ((BASELINE,) if include_baseline else ()) + RUNS
    return [(case_name(kind, value), mesh_label(size), kind, value, size) for kind, value, size in listed]


def build_case(kind, value, base=None):
    if kind == "street":
        return street_case(value)
    if base is None:
        raise ValueError("Demo runs need the demo case.json")
    return demo_case(base, value)
