"""A synthetic one-year SMHI-style weather collection for comfort dataset tests."""
import numpy as np
import pytest
from dtcc_core.model import Point, TimeSeries, TimeSeriesCollection


@pytest.fixture
def weather():
    times = np.arange(np.datetime64("2023-01-01", "ns"), np.datetime64("2024-01-01", "ns"),
                      np.timedelta64(1, "h"))
    location = "smhi:42"
    result = TimeSeriesCollection(locations={location: dict(station_id=42,
        station_name="Test station", point=Point(x=15, y=12, z=100), elevation=100)},
        attributes=dict(source="smhi", retrieval_time="2026-11-16T00:00:00Z"))
    for name, values, unit in (("wind_speed", np.tile([0., 2., 8., 12.], len(times)//4), "m/s"),
                                ("wind_direction", np.arange(len(times)) % 360., "degrees")):
        key = (location, name)
        result.series[key] = TimeSeries(name=name, times=times, values=values, unit=unit,
                                       association="sample", role="observed")
        result.series_metadata[key] = dict(height_above_ground_m=10., source="smhi",
            temporal_semantics="10 minute sample, hourly", quality_available=True)
        result.observations[key] = {str(t): {"quality": "G", "source_period": "corrected-archive"} for t in times}
    return result
