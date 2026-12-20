"""Portable inputs for the flat LOD1 intercomparison."""

from pathlib import Path

import numpy as np

from export_dtcc_sim import case_id as case_id, flat_city as flat_city, save_npz as save_npz


ROOT = Path(__file__).resolve().parent
ROI = (319845, 6397785, 320095, 6398035)
HEIGHTS = (1.75, 5.0, 10.0)
CRS = "EPSG:3006"


def prepare_case():
    from dtcc_qes._dataset_city import fetch_city, prepare_city
    from dtcc_qes.datasets import QESWindArgs

    args = QESWindArgs(bounds=list(ROI), resolution=1.0)
    city = fetch_city(ROI, args.source, args.strict_live, args.smallest_building_size)
    footprints, bounds, _ = prepare_city(city, args)
    buildings = []
    for cell in footprints.cells:
        rings = [cell.polygon.exterior, *cell.polygon.interiors]
        buildings.append(
            dict(
                height=cell.height,
                sources=list(cell.source_ids),
                rings=[(np.asarray(r.coords)[:-1] + footprints.anchor).tolist() for r in rings],
            )
        )
    if not buildings:
        raise ValueError("The city provider returned no buildings in the demo bounds.")
    domain = [
        int(np.floor(bounds[0])),
        int(np.floor(bounds[1])),
        0,
        int(np.ceil(bounds[3])),
        int(np.ceil(bounds[4])),
        80,
    ]
    return dict(
        crs=CRS,
        roi=ROI,
        domain=domain,
        buildings=buildings,
        source=args.source,
        wind=dict(
            speed=5.0,
            direction=270.0,
            reference_height=10.0,
            roughness_length=0.5,
            wall_function_height=2.0,
        ),
    )


def inlet_speed(z, wind):
    offset = wind["roughness_length"] + wind["wall_function_height"]
    return (
        wind["speed"]
        * np.log((z + offset) / wind["roughness_length"])
        / np.log((wind["reference_height"] + offset) / wind["roughness_length"])
    )
