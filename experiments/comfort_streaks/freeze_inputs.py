"""Freeze the buffered LM city and the paired ERA5 inputs used by the demo."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from dtcc_qes import comfort_dataset as cd

BOUNDS = [319845., 6397785., 320095., 6398035.]
START, END = "2025-10-01", "2026-10-01"
HERE = Path(__file__).resolve().parent


def request(resolution):
    return cd.QESWindComfortArgs(bounds=BOUNDS, resolution=float(resolution), criterion="lawson_2019",
                                 source="LM", weather_source="open_meteo", start=START, end=END,
                                 strict_live=True, max_cells=50_000_000)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze(folder):
    folder.mkdir(parents=True, exist_ok=True)
    if (folder / "manifest.json").exists():
        raise FileExistsError("Inputs are already frozen; select a new output directory")
    args = request(1)
    climate = cd.fetch_climate(args, BOUNDS)
    city, bounds, buffer = cd._buffered_city(args, BOUNDS)
    # These are the complete inputs to prepare_city and climate assessment.
    (folder / "city.dtcc").write_bytes(city.to_proto().SerializeToString())
    np.savez_compressed(folder / "weather.npz", times=climate.times, speeds=climate.speeds,
                        directions=climate.directions)
    (folder / "weather.json").write_text(json.dumps(dict(metadata=climate.metadata,
                                                        warnings=climate.warnings), indent=2))
    manifest = dict(bounds=BOUNDS, fetch_bounds=bounds, buffer_m=buffer, start=args.start, end=args.end,
                    source=args.source, weather_source=args.weather_source,
                    sha256={p: digest(folder / p) for p in ("city.dtcc", "weather.npz", "weather.json")})
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "inputs")
    freeze(parser.parse_args().out)
