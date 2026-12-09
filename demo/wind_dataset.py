"""Fetch and solve a city slice; --no-show runs without an interactive plot."""
import argparse
from time import perf_counter
from dtcc_core import datasets
import dtcc_qes  # Registers the QES dataset.

BOUNDS =  (319845, 6397785, 320095, 6398035)
RESOLUTION =1.0  # Horizontal cell spacing in metres.
MAX_CELLS = 50_000_000  # Cell limit for the full buffered simulation domain.
WIND_SPEED = 5.0
WIND_DIRECTION = 225


def main(argv=None):

    start=perf_counter()
    result=datasets.qes_wind(bounds=BOUNDS,speed=WIND_SPEED,direction=WIND_DIRECTION,resolution=RESOLUTION,
        product="slice",slice_height=1.75)

    print(f"{perf_counter()-start:.3f} seconds")
    print(result)
    result.plot()



if __name__=="__main__":
    main()
