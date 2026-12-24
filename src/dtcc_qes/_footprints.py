"""Prepare height-preserving footprint cells without invoking the wind solver."""

from copy import copy, deepcopy
from dataclasses import asdict, dataclass, replace
from numbers import Integral

import re

import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from shapely.strtree import STRtree
from shapely.validation import explain_validity

from dtcc_core import builder
from dtcc_core.builder.cleaning.footprints import UnresolvedFootprintCleaningError
from dtcc_core.model import Building, City, GeometryType, MultiSurface, Surface, Transform

from . import _city
from ._city import (BASE_TOLERANCE, CityGeometry, check_extent, check_polygon, extract_city, finite_vertices,
                    flat_base, narrowed_inside, native_arrays, number, repeated_vertex, translate,
                    _frame, _resolve_frame, _validate_city_objects)
from ._grid import MAX_AXIS_CELLS, cell_centres, exceeds_index_limit, spacing_coefficient
from ._validation import is_increasing
from .footprints import Footprints


def _is_collinear_between(a, b, c):
    return (
        (b[0] - a[0]) * (c[1] - b[1]) == (b[1] - a[1]) * (c[0] - b[0])
        and min(a[0], c[0]) <= b[0] <= max(a[0], c[0])
        and min(a[1], c[1]) <= b[1] <= max(a[1], c[1])
    )


def _ring_key(coords, protected=()):
    points = []
    for point in coords:
        value = (0.0 if point[0] == 0 else float(point[0]), 0.0 if point[1] == 0 else float(point[1]))
        if not points or value != points[-1]:
            points.append(value)
    if len(points) > 1 and points[0] == points[-1]:
        points.pop()
    n = len(points)
    if n > 3:
        protected_set = protected if isinstance(protected, (set, frozenset)) else set(protected)
        stack = []
        for idx, c in enumerate(points):
            rem = n - idx
            while (
                len(stack) >= 2
                and len(stack) + rem > 3
                and stack[-1] not in protected_set
                and _is_collinear_between(stack[-2], stack[-1], c)
            ):
                stack.pop()
            stack.append(c)
        lo = 0
        hi = len(stack)
        while hi - lo > 3:
            if stack[lo] not in protected_set and _is_collinear_between(stack[hi - 1], stack[lo], stack[lo + 1]):
                lo += 1
            elif stack[hi - 1] not in protected_set and _is_collinear_between(stack[hi - 2], stack[hi - 1], stack[lo]):
                hi -= 1
            else:
                break
        points = stack[lo:hi]
    # Winding is already fixed. Resolve cyclic shifts without changing edges.
    start = min(range(len(points)), key=lambda i: points[i])
    return tuple(points[start:] + points[:start])


def canonical_polygon(polygon, *, protected=()):
    """Fix winding and traversal, removing exact redundant vertices only."""
    polygon = orient(polygon, sign=-1)
    outer = _ring_key(polygon.exterior.coords, protected)
    holes = sorted(_ring_key(ring.coords, protected) for ring in polygon.interiors)
    return Polygon(outer, holes)


def _polygon_key(polygon):
    return (tuple(polygon.exterior.coords), tuple(tuple(ring.coords) for ring in polygon.interiors))


@dataclass(frozen=True)
class FootprintSource:
    source_id: str
    component_ids: tuple[str, ...]
    polygon: BaseGeometry
    height: float
    height_source: str
    base_range: tuple[float, float]


@dataclass(frozen=True)
class FootprintSolid:
    polygon: Polygon
    height: float
    source_ids: tuple[str, ...]
    building_ids: tuple[str, ...]
    part_ids: tuple[str, ...]
    represented_roof: float | None = None


@dataclass(frozen=True)
class PreparedFootprints:
    sources: tuple[FootprintSource, ...]
    cells: tuple[FootprintSolid, ...]
    anchor: tuple[float, float]
    crs: str | None
    has_terrain: bool
    ignored_objects: dict
    metadata: dict


@dataclass(frozen=True)
class FinalizedFootprints:
    """Canonical solids, native arrays and source accounting on a final grid."""

    solids: tuple[FootprintSolid, ...]
    arrays: dict
    metadata: dict


def _resolved_surfaces(building, city_frame):
    """Yield validated footprint rings in world coordinates without copying other data."""
    label = f"Building {building.id!r}"
    try:
        geometry = building.get_geometry(lod="0")
    except ValueError as error:
        raise ValueError(f"{label}: {error}") from error
    surfaces = geometry.surfaces if isinstance(geometry, MultiSurface) else [geometry]
    if not surfaces:
        raise ValueError(f"{label}: empty MultiSurface footprint")
    for surface in surfaces:
        if not isinstance(surface, Surface):
            raise ValueError(f"{label}: requires LOD0 Surface geometry")
        frames = [city_frame, _frame(building.transform, label)]
        if isinstance(geometry, MultiSurface):
            frames.append(_frame(geometry.transform, label))
        offset, crs = _resolve_frame([*frames, _frame(surface.transform, label)], label)
        rings = []
        for ring in [surface.vertices, *surface.holes]:
            values = np.asarray(ring)
            if not finite_vertices(values):
                raise ValueError(f"{label}: footprint rings must be finite (N, 3) arrays")
            rings.append(translate(values, offset, label))
        local_anchor = rings[0][0, :2]
        with np.errstate(over="ignore", invalid="ignore"):
            check_extent(np.max(np.abs(rings[0][:, :2] - local_anchor)), label)
        check_polygon(Polygon(rings[0][:, :2] - local_anchor, [h[:, :2] - local_anchor for h in rings[1:]]), label)
        yield rings, crs


def _components(city):
    """Expand MultiSurfaces before Core can flatten them to a convex hull.

    A proxy retains nonbuilding objects and children so the existing city
    validator continues to reject unsupported parts and nested buildings.
    All component transforms are resolved before copying into world space.
    """
    _validate_city_objects(city)
    # Only the proxy's containers are mutated. Terrain, point clouds and unused
    # building geometry remain borrowed read-only while validation reads them.
    proxy = copy(city)
    proxy.children = {name: list(group) for name, group in city.children.items()}
    proxy.remove_buildings()
    proxy.transform = Transform(srs=city.transform.srs)
    mappings, holes = {}, {}
    city_frame = _frame(city.transform, "City")
    for source_index, building in enumerate(sorted(city.buildings, key=lambda b: b.id)):
        resolved = []
        for rings, crs in _resolved_surfaces(building, city_frame):
            # Sort components by world geometry, independent of input ordering.
            key = _polygon_key(canonical_polygon(Polygon(rings[0][:, :2], [h[:, :2] for h in rings[1:]])))
            resolved.append((key, rings, crs))
        for component_index, (_, rings, crs) in enumerate(sorted(resolved, key=lambda row: row[0])):
            component_id = f"qes-component-{source_index}-{component_index}"
            component = copy(building)
            component.id = component_id
            component.transform = Transform()
            component.geometry = {}
            component.add_geometry(
                Surface(vertices=rings[0], transform=Transform(srs=crs.to_string() if crs else "")),
                GeometryType.LOD0,
            )
            proxy.add_building(component)
            mappings[component_id] = building.id
            holes[component_id] = rings[1:]
    return proxy, mappings, holes


def _polygons(union):
    """The polygons of a unary_union result."""
    return [union] if isinstance(union, Polygon) else list(union.geoms)


def _indices_by_source(cells):
    """Positions of the cells or solids each source contributes to."""
    indices: dict[str, list[int]] = {}
    for i, cell in enumerate(cells):
        for source_id in cell.source_ids:
            indices.setdefault(source_id, []).append(i)
    return indices


def _validate_partition(cells):
    polygons = [cell.polygon for cell in cells]
    tree = STRtree(polygons)
    for i, polygon in enumerate(polygons):
        if polygon.is_empty or not polygon.is_valid or not np.isfinite(polygon.area) or polygon.area <= 0:
            raise ValueError(f"Invalid cleaned footprint: {explain_validity(polygon)}")
        for j in tree.query(polygon, predicate="intersects"):
            if j > i and polygon.intersection(polygons[j]).area > 0:
                raise ValueError(
                    f"Cleaned footprints share area: {cells[i].source_ids}, {cells[j].source_ids}"
                )


def _sorted_cells(cells):
    return tuple(
        sorted(
            cells,
            key=lambda c: (-c.height, c.polygon.centroid.x, c.polygon.centroid.y, _polygon_key(c.polygon)),
        )
    )


def _node_cells(cells):
    """Keep identical junction vertices on both sides of shared boundaries."""
    if not cells:
        return ()
    polygons = [c.polygon for c in cells]
    polygon_tree = STRtree(polygons)
    vertices = sorted(
        {
            tuple(p)
            for polygon in polygons
            for ring in (polygon.exterior, *polygon.interiors)
            for p in ring.coords[:-1]
        }
    )
    if not vertices:
        return _sorted_cells(cells)
    vertex_coords = np.asarray(vertices, dtype=np.float64)
    pts = shapely.points(vertex_coords)
    point_tree = STRtree(pts)
    touches = polygon_tree.query(pts, predicate="touches")
    is_shared = np.bincount(touches[0], minlength=len(vertices)) >= 2

    cell_rings = []
    edge_chunks = []
    edge_count = 0
    for polygon in polygons:
        ring_specs = []
        for ring in (polygon.exterior, *polygon.interiors):
            coords = list(ring.coords)
            n_edges = len(coords) - 1
            ring_specs.append((coords, edge_count, edge_count + n_edges))
            if n_edges > 0:
                arr = np.asarray(coords, dtype=np.float64)
                chunk = np.empty((n_edges, 2, 2), dtype=np.float64)
                chunk[:, 0, :] = arr[:-1, :2]
                chunk[:, 1, :] = arr[1:, :2]
                edge_chunks.append(chunk)
                edge_count += n_edges
        cell_rings.append(ring_specs)

    if edge_count > 0:
        edge_coords = np.concatenate(edge_chunks, axis=0)
        edges = shapely.linestrings(edge_coords)
        edge_hits = point_tree.query(edges, predicate="intersects")
        e_idx = edge_hits[0]
        v_idx = edge_hits[1]
        if len(e_idx) > 1 and not np.all(e_idx[:-1] <= e_idx[1:]):
            order = np.argsort(e_idx, kind="stable")
            e_idx = e_idx[order]
            v_idx = v_idx[order]
        counts = np.bincount(e_idx, minlength=edge_count)
        starts = np.empty(edge_count + 1, dtype=np.intp)
        starts[0] = 0
        np.cumsum(counts, out=starts[1:])
    else:
        v_idx = np.empty(0, dtype=np.intp)
        starts = np.zeros(1, dtype=np.intp)

    result = []
    for cell, ring_specs in zip(cells, cell_rings):
        rings, protected = [], set()
        for coords, edge_start, edge_end in ring_specs:
            noded = []
            for e, (a, b) in zip(range(edge_start, edge_end), zip(coords[:-1], coords[1:])):
                c_start = int(starts[e])
                c_end = int(starts[e + 1])
                dx = b[0] - a[0]
                dy = b[1] - a[1]
                if c_end - c_start == 2:
                    i0 = int(v_idx[c_start])
                    i1 = int(v_idx[c_start + 1])
                    v0 = vertices[i0]
                    v1 = vertices[i1]
                    if (v0[0] - a[0]) * dx + (v0[1] - a[1]) * dy <= (v1[0] - a[0]) * dx + (v1[1] - a[1]) * dy:
                        noded.append(v0)
                        if is_shared[i0]:
                            protected.add(v0)
                    else:
                        noded.append(v1)
                        if is_shared[i1]:
                            protected.add(v1)
                else:
                    ordered = sorted(
                        (int(i) for i in v_idx[c_start:c_end]),
                        key=lambda i: (vertices[i][0] - a[0]) * dx + (vertices[i][1] - a[1]) * dy,
                    )
                    for vi in ordered[:-1]:
                        vertex = vertices[vi]
                        noded.append(vertex)
                        if is_shared[vi]:
                            protected.add(vertex)
            rings.append(noded)
        polygon = canonical_polygon(Polygon(rings[0], rings[1:]), protected=protected)
        result.append(replace(cell, polygon=polygon))
    return _sorted_cells(result)


def _extract_components(proxy, mappings, height_policy):
    """extract_city on the component proxy, reporting errors with the original source IDs."""
    try:
        return extract_city(proxy, height_policy, _allow_contacts=True)
    except ValueError as error:
        # Replace labels in one pass: an original source ID may itself look
        # like another internal component ID.
        labels = {repr(component): repr(source) for component, source in mappings.items()}
        message = str(error)
        if labels:
            message = re.sub("|".join(map(re.escape, labels)), lambda match: labels[match[0]], message)
        raise ValueError(message) from error


def _clean(flat, settings, remove_holes, source_ids):
    """Core's cleaned and merged footprints; ``source_ids`` follow the order of the buildings."""
    # Core has no lossy MultiSurface conversion to perform: every source is a Surface.
    try:
        return builder.clean_footprints(
            flat,
            min_building_detail=settings.min_detail,
            min_area=0.0,
            lod=GeometryType.LOD0,
            strict=False,
            remove_holes=remove_holes,
        )
    except UnresolvedFootprintCleaningError as error:
        groups = deepcopy(error.diagnostics.get("unresolved_groups", []))
        for group in groups:
            indices = group.get("source_indices", range(len(source_ids)))
            group["source_ids"] = sorted({source_ids[i] for i in indices})
        raise ValueError(f"Unresolved footprint cleaning: {groups!r}") from error


def _envelope_volume(cell, sources):
    """Volume under the (polygon, height) sources inside one output cell.

    Integrates the original upper envelope: overlaps count once, at the tallest height.
    """
    occupied = Polygon()
    volume = 0.0
    for polygon, height in sorted(sources, key=lambda source: -source[1]):
        volume += polygon.intersection(cell).difference(occupied).area * height
        occupied = occupied.union(polygon)
    return volume


def _source_accounting(sources, cells, record, retained_components):
    """What became of each source building and its components."""
    excluded = {value: row["reason"] for row in record.get("excluded", []) for value in row["ids"]}
    source_to_cells = _indices_by_source(cells)
    accounting = []
    for source in sources:
        indices = list(source_to_cells.get(source.source_id, ()))
        reasons = sorted({excluded[c] for c in source.component_ids if c in excluded})
        status = (
            "solid"
            if indices
            else "excluded"
            if all(c in excluded for c in source.component_ids)
            else "covered"
        )
        accounting.append(
            dict(
                source_id=source.source_id,
                height=source.height,
                height_source=source.height_source,
                original_base_range=source.base_range,
                cells=indices,
                status=status,
                components={
                    c: "solid" if c in retained_components else "excluded" if c in excluded else "covered"
                    for c in source.component_ids
                },
                excluded_components={c: excluded[c] for c in source.component_ids if c in excluded},
                reason=None if indices else "; ".join(reasons) or "covered by taller or equal-height sources",
            )
        )
    return accounting


def _courtyard_record(polygons, cells):
    """Areas before and after courtyard filling."""
    original_union = unary_union(polygons)
    filled_union = unary_union([Polygon(p.exterior) for p in _polygons(original_union) if not p.is_empty])
    input_area = float(original_union.area)
    output_area = float(sum(c.polygon.area for c in cells))
    return dict(
        policy="fill_sources_and_cleaned_regions_preserve_partition_holes",
        input_geometry="source_holes_filled",
        input_occupied_area=input_area,
        input_union_void_area=float(filled_union.difference(original_union).area),
        cleaned_occupied_area=output_area,
        net_occupied_area_change=output_area - input_area,
        conditioned_region_filled_area=None,
        area_note="Core does not separately report final region filling area; net area change also includes conditioning and exclusions",
    )


def prepare_footprints(city, height_policy="measured", *, settings=None, remove_holes=False):
    """Clean flat component copies and preserve the original source accounting.

    Coordinates are float64 relative to ``anchor``. Base elevations remain in
    the source records for the domain's subsequent flat-ground validation.
    """
    if type(remove_holes) is not bool:
        raise ValueError("remove_holes must be a bool")
    settings = Footprints() if settings is None else settings
    if not isinstance(settings, Footprints):
        raise TypeError("settings must be Footprints")
    proxy, mappings, holes = _components(city)
    geometry = _extract_components(proxy, mappings, height_policy)
    anchor = np.min(np.concatenate(geometry.rings), axis=0) if geometry.rings else np.zeros(2)
    flat = City()
    components, sources = {}, {}
    for component_id, ring, height, height_source, base_range in zip(
        geometry.source_ids, geometry.rings, geometry.heights, geometry.height_sources, geometry.base_ranges
    ):
        source_id = mappings[component_id]
        polygon = Polygon(ring - anchor, [h[:, :2] - anchor for h in holes[component_id]])
        if not polygon.is_valid or polygon.is_empty or polygon.area <= 0:
            raise ValueError(f"Building {source_id!r}: invalid footprint ({explain_validity(polygon)})")
        polygon = canonical_polygon(polygon)
        if holes[component_id]:
            z = np.concatenate([h[:, 2] for h in holes[component_id]])
            base_range = (min(base_range[0], float(z.min())), max(base_range[1], float(z.max())))
        # Preserve all original elevations before filling the cleaning copy.
        if remove_holes:
            polygon = Polygon(polygon.exterior)
        components[component_id] = (polygon, height)
        sources.setdefault(source_id, []).append((component_id, polygon, height, height_source, base_range))
        building = Building(id=component_id)
        building.estimated_height = height
        building.measured_height = None
        building.add_geometry(
            Surface(
                vertices=np.c_[polygon.exterior.coords, np.zeros(len(polygon.exterior.coords))],
                holes=[np.c_[h.coords, np.zeros(len(h.coords))] for h in polygon.interiors],
            ),
            GeometryType.LOD0,
        )
        flat.add_building(building)
    cleaned = _clean(flat, settings, remove_holes, [mappings[value] for value in components])
    record = deepcopy(cleaned.attributes["footprint_cleaning"])
    blocks = {block.id: block for block in cleaned.buildings}
    fallbacks, cells, retained_components = {}, [], set()
    for cell in builder.building_cells(cleaned):
        if not cell.source_ids or any(value not in mappings for value in cell.source_ids):
            raise ValueError(f"Cleaned cell has unknown source attribution: {cell.source_ids}")
        retained_components.update(cell.source_ids)
        source_ids = tuple(sorted({mappings[value] for value in cell.source_ids}))
        height = cell.height
        wall_record = blocks[cell.building_id].attributes.get("footprint_walls", {})
        if wall_record.get("outcome") == "fallback":
            reason = wall_record.get("detail", "single-cell fallback")
            if settings.fallback == "error":
                raise ValueError(
                    f"Footprint fallback for block {cell.building_id!r}, sources {source_ids}: {reason}"
                )
            height = max(components[value][1] for value in cell.source_ids)
            original_volume = _envelope_volume(cell.polygon, [components[value] for value in cell.source_ids])
            fallback = fallbacks.setdefault(
                cell.building_id,
                dict(
                    building_id=cell.building_id,
                    source_ids=source_ids,
                    reason=reason,
                    height=height,
                    upstream_height=cell.height,
                    reference_volume_within_output=0.0,
                    output_volume=0.0,
                    added_volume=0.0,
                ),
            )
            fallback["reference_volume_within_output"] += original_volume
            fallback["output_volume"] += cell.polygon.area * height
            fallback["added_volume"] = fallback["output_volume"] - fallback["reference_volume_within_output"]
        if height is None or not np.isfinite(height) or height <= 0:
            raise ValueError(f"Invalid cleaned height for sources {source_ids}")
        cells.append(
            FootprintSolid(
                canonical_polygon(cell.polygon),
                float(height),
                source_ids,
                (cell.building_id,),
                () if cell.part_id is None else (cell.part_id,),
            )
        )
    _validate_partition(cells)
    cells = _node_cells(cells)
    source_records = tuple(
        FootprintSource(
            source_id,
            tuple(r[0] for r in rows),
            rows[0][1] if len(rows) == 1 else unary_union([r[1] for r in rows]),
            rows[0][2],
            rows[0][3],
            (min(r[4][0] for r in rows), max(r[4][1] for r in rows)),
        )
        for source_id, rows in sorted(sources.items())
    )
    accounting = _source_accounting(source_records, cells, record, retained_components)
    metadata = dict(
        settings=asdict(settings),
        remove_holes=remove_holes,
        cleaning=record,
        component_sources=mappings,
        buildings=accounting,
        fallbacks=[fallbacks[key] for key in sorted(fallbacks)],
        counts=dict(
            sources=len(source_records),
            components=len(components),
            cells=len(cells),
            covered=sum(r["status"] == "covered" for r in accounting),
            excluded=sum(r["status"] == "excluded" for r in accounting),
            fallbacks=len(fallbacks),
        ),
    )
    if remove_holes:
        metadata["courtyards"] = _courtyard_record([polygon for polygon, _ in components.values()], cells)
    return PreparedFootprints(
        source_records,
        cells,
        tuple(map(float, anchor)),
        geometry.crs,
        geometry.has_terrain,
        geometry.ignored_objects,
        metadata,
    )


def merge_roof_cells(prepared, effective_faces):
    """Union cells in each cleaned block with the same float32 roof index.

    Faces must be the final effective grid faces, including any turbulence
    extension. This does not claim equivalence for arbitrary equal solid masks.
    """
    with np.errstate(over="ignore", invalid="ignore"):
        faces = np.asarray(effective_faces, dtype=np.float32)
    if not is_increasing(faces) or len(faces) < 3 or faces[0] != 0:
        raise ValueError("effective_faces must be finite, increasing faces starting at zero")
    with np.errstate(over="ignore", invalid="ignore"):
        centres = cell_centres(faces)
    if not is_increasing(centres):
        raise ValueError("effective_faces produce collapsed or nonfinite float32 centres")
    groups = {}
    for cell in prepared.cells:
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            height = np.float32(cell.height)
        if not np.isfinite(height) or height <= 0:
            raise ValueError(f"Sources {cell.source_ids}: height must be positive finite float32")
        if height >= centres[-1]:
            raise ValueError(f"Sources {cell.source_ids}: roof needs clearance below the top cell centre")
        roof = int(np.searchsorted(centres, height, side="right"))
        groups.setdefault((cell.building_ids, roof), []).append(cell)
    solids = []
    for (_, roof), cells in groups.items():
        if len(cells) == 1:
            solids.append(replace(cells[0], represented_roof=float(faces[roof])))
            continue
        union = unary_union([c.polygon for c in cells])
        for polygon in _polygons(union):
            contributors = [c for c in cells if polygon.intersection(c.polygon).area > 0]
            solids.append(
                FootprintSolid(
                    canonical_polygon(polygon),
                    max(c.height for c in contributors),
                    tuple(sorted({s for c in contributors for s in c.source_ids})),
                    tuple(sorted({s for c in contributors for s in c.building_ids})),
                    tuple(sorted({s for c in contributors for s in c.part_ids})),
                    float(faces[roof]),
                )
            )
    _validate_partition(solids)
    return _node_cells(solids)


def finalize_footprints(
    prepared, *, effective_faces, origin, resolution, shape, terrain=None, max_cells=20_000_000
):
    """Build arrays on an already planned physical grid without allocating flow.

    ``origin`` is global (x, y, ground); ``shape`` is physical (nz, ny, nx).
    Use final effective faces, including any turbulence extension. Every ring
    is closed explicitly; building and ring offsets share the vertex array.
    """
    spacing = number(resolution, "resolution", positive=True)
    if spacing > np.finfo(np.float32).max or np.float32(spacing) <= 0:
        raise ValueError("resolution must be representable in float32")
    spacing = float(np.float32(spacing))
    squared, coefficient = spacing_coefficient(spacing)
    if not np.isfinite(squared) or squared <= 0 or not np.isfinite(coefficient) or coefficient <= 0:
        raise ValueError("resolution cannot form finite positive float32 solver coefficients")
    if (
        len(shape) != 3
        or any(
            isinstance(v, (bool, np.bool_)) or not isinstance(v, Integral) or not 2 <= v <= MAX_AXIS_CELLS
            for v in shape
        )
        or shape[1] < 3
        or shape[2] < 3
    ):
        raise ValueError("shape must contain physical integer (nz, ny, nx) grid dimensions")
    nz, ny, nx = map(int, shape)
    if (
        isinstance(max_cells, (bool, np.bool_))
        or not isinstance(max_cells, Integral)
        or max_cells < 1
        or nx * ny * nz > max_cells
        or exceeds_index_limit(nx, ny, nz)
    ):
        raise ValueError("Grid exceeds max_cells or the native index limit")
    origin = np.asarray(origin, dtype=np.float64)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("origin must be finite global (x, y, ground) coordinates")
    faces = np.asarray(effective_faces)
    if faces.ndim != 1 or len(faces) != nz + 1:
        raise ValueError("effective_faces must match the physical z dimension")
    if prepared.has_terrain and terrain is None:
        raise ValueError("City has terrain; explicitly request terrain='flat' or a ground elevation")
    if terrain is None:
        for source in prepared.sources:
            if not flat_base(source.base_range, origin[2]):
                raise ValueError(
                    f"Building {source.source_id!r}: incompatible base elevation; explicitly request terrain='flat'"
                )
    elif not (isinstance(terrain, str) and terrain == "flat"):
        ground = number(terrain, "terrain elevation")
        if abs(ground - origin[2]) > BASE_TOLERANCE:
            raise ValueError("Grid origin z must equal the flat ground elevation")
    solids = merge_roof_cells(prepared, effective_faces)
    polygons, rings, offsets, ring_offsets = [], [], [0], [0]
    rows = []
    for index, solid in enumerate(solids):
        local_rings = [
            np.asarray(r.coords) + (np.asarray(prepared.anchor) - origin[:2])
            for r in [solid.polygon.exterior, *solid.polygon.interiors]
        ]
        upper = np.asarray([nx, ny]) * spacing - 2 * spacing
        narrowed_rings = []
        for local in local_rings:
            clearance = f"Sources {solid.source_ids}: footprint needs two cells of clearance"
            narrowed = narrowed_inside(local, spacing, upper, clearance, clearance + " after float32 conversion")
            if repeated_vertex(narrowed):
                raise ValueError(
                    f"Sources {solid.source_ids}: footprint loses valid edges or area at float32 precision"
                )
            narrowed_rings.append(narrowed)
            rings.append(local)
            ring_offsets.append(ring_offsets[-1] + len(local))
        polygon = Polygon(narrowed_rings[0], narrowed_rings[1:])
        if (
            not polygon.is_valid
            or polygon.area <= 0
            or polygon.exterior.is_ccw
            or any(not r.is_ccw for r in polygon.interiors)
        ):
            raise ValueError(
                f"Sources {solid.source_ids}: footprint loses valid edges or area at float32 precision"
            )
        polygons.append(replace(solid, polygon=polygon))
        offsets.append(ring_offsets[-1])
        rows.append(
            dict(
                native_id=index,
                source_ids=list(solid.source_ids),
                building_ids=list(solid.building_ids),
                part_ids=list(solid.part_ids),
                height=solid.height,
                native_height=float(np.float32(solid.height)),
                area=solid.polygon.area,
                native_area=polygon.area,
                represented_roof=solid.represented_roof,
                roof_error=solid.represented_roof - solid.height,
            )
        )
    _validate_partition(polygons)
    arrays = native_arrays(rings, offsets, [c.height for c in solids],
                           ring_offsets=np.asarray(ring_offsets, dtype=np.int64))
    metadata = deepcopy(prepared.metadata)
    metadata["solids"] = rows
    metadata["counts"].update(solids=len(solids), merges=len(prepared.cells) - len(solids))
    metadata["grid"] = dict(
        origin=origin.tolist(),
        shape=[nz, ny, nx],
        resolution=spacing,
        effective_faces=np.asarray(effective_faces, dtype=np.float32).astype(float).tolist(),
    )
    source_to_solids = _indices_by_source(solids)
    for source in metadata["buildings"]:
        source["solids"] = list(source_to_solids.get(source["source_id"], ()))
    return FinalizedFootprints(solids, arrays, metadata)


def prepare_footprint_domain(city, height_policy, settings, **options):
    """Plan and finalize the same solids, including turbulence's mean height.

    Automatic layers can depend on the roof heights that are merged on those
    layers. Iterate until geometry and heights used by the planner agree with
    the final solids; fail explicitly if that dependency cannot stabilize.
    """
    prepared = prepare_footprints(city, height_policy, settings=settings)
    return plan_footprint_domain(prepared, **options)


def plan_footprint_domain(prepared, **options):
    """Plan a cleaned collection to stability without repeating cleaning."""
    if not isinstance(prepared, PreparedFootprints):
        raise TypeError("prepared must be PreparedFootprints")
    solids = prepared.cells
    signatures = set()
    finalize_cache = {}
    for _ in range(16):
        signature = tuple((c.height, c.polygon.wkb) for c in solids)
        if signature in signatures:
            raise ValueError("Footprint/grid planning did not stabilize; use explicit vertical faces")
        signatures.add(signature)
        geometry = CityGeometry(
            tuple(np.asarray(c.polygon.exterior.coords) + prepared.anchor for c in solids),
            tuple(c.height for c in solids),
            tuple((0.0, 0.0) for c in solids),
            tuple(str(i) for i in range(len(solids))),
            tuple("canonical" for c in solids),
            prepared.crs,
            prepared.has_terrain,
            tuple(0 for c in solids),
            prepared.ignored_objects,
        )
        domain = _city.prepare_domain(
            geometry, _footprints=prepared, _finalize_cache=finalize_cache, **options
        )
        final = domain.footprints
        if signature == tuple((c.height, c.polygon.wkb) for c in final.solids):
            return geometry, domain
        solids = final.solids
    raise ValueError("Footprint/grid planning exceeded 16 passes; use explicit vertical faces")
