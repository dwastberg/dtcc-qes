"""Fetch a city and solve a wind slice. Edit the settings below; the script takes no arguments."""
from time import perf_counter
from dtcc_core import datasets
import dtcc_qes  # Registers the QES dataset.

center_x = 319970.0
center_y = 6397910.0
L = 250.0
BOUNDS = (center_x - L / 2, center_y - L / 2, center_x + L / 2, center_y + L / 2)

RESOLUTION =1.0  # Horizontal cell spacing in metres.
MAX_CELLS = 50_000_000  # Cell limit for the full buffered simulation domain.
WIND_SPEED = 5.0
WIND_DIRECTION = 270


def main():
    start=perf_counter()
    result=datasets.qes_wind(bounds=BOUNDS,speed=WIND_SPEED,direction=WIND_DIRECTION,resolution=RESOLUTION,
        max_cells=MAX_CELLS, product="slice",slice_height=1.75)

    print(f"{perf_counter()-start:.3f} seconds")
    print(result)
    result.plot()
    return result


if __name__=="__main__":
    main()
