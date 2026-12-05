"""comfort.assess_results: comfort assembled from solved runs, with their sampling and provenance checked."""
from copy import deepcopy
from dataclasses import replace
import json

import numpy as np
import pytest
from dtcc_core.model import City
from fixtures.specs import reference_parameterizations
from dtcc_qes import comfort,wind


def results(*,turbulence=None):
    return [wind.run(City(),wind.LogProfile(speed,d),bounds=(0,0,0,24,24,32),
        turbulence=turbulence) for speed,d in ((3,0),(7,90))]


def test_assembly_reference_normalization_and_copied_provenance():
    solved=results()
    actual=comfort.assess_results(solved,[3,7],[0,90])
    samples=[r.sample(1.75,method="linear") for r in solved]
    expected=comfort.assess([3,7],[0,90],np.stack([s.speed for s in samples]),[0,90],[3,7],height=1.75)
    np.testing.assert_array_equal(actual.comfort,expected.comfort)
    np.testing.assert_array_equal(actual.exceedance[5],expected.exceedance[5])
    before=deepcopy(actual.metadata)
    solved[0].velocity[:]=100
    solved[0].metadata["profile"]["caveats"].append("edited")
    assert actual.metadata==before
    json.dumps(actual.metadata,allow_nan=False)
    assert actual.metadata["runs"]["directions"][1]["reference"]["speed"]==7


def test_sampling_height_and_reference_mismatches_are_rejected():
    solved=results()
    with pytest.raises(ValueError,match="actual sampled height"):
        comfort.assess_results([solved[0],replace(solved[1],z=solved[1].z+.5)],[5],[0],method="nearest")
    for edit in ("origin","crs","x"):
        altered=replace(solved[1],**{edit: {"origin":(1,0,0),"crs":"different","x":solved[1].x+1}[edit]})
        with pytest.raises(ValueError,match="share"):
            comfort.assess_results([solved[0],altered],[5],[0])
    with pytest.raises(ValueError,match="distinct"):
        comfort.assess_results([solved[0],solved[0]],[5],[0])
    with pytest.raises(ValueError,match="nonempty"):
        comfort.assess_results([],[5],[0])


def test_unsupported_linear_height_remains_nan_and_gem_provenance_is_separate():
    solved=results(turbulence=wind.Turbulence())
    unsupported=comfort.assess_results(solved,[5],[0],height=.1)
    assert (unsupported.comfort==-1).all()
    assert all(r["sampling"]["sampled_height"] is None for r in unsupported.metadata["runs"]["directions"])
    for criterion in (comfort.NEN8100,comfort.CITY_OF_LONDON):
        actual=comfort.assess_results(solved,[5],[0],criterion,peak_factor=3)
        assert "runs" in actual.metadata
        assert ("gem" in actual.metadata)==criterion.gust_equivalent
        assert actual.metadata["runs"]["directions"][0]["qualification"]["turbulence"]["status"]=="screening"
        json.dumps(actual.metadata,allow_nan=False)
    mean=comfort.assess_results(solved,[5],[0],comfort.CITY_OF_LONDON)
    assert sum("Mean speeds only" in w for w in mean.warnings)==1


def test_scalar_speed_option_on_a_wake_result_pair():
    """speed='scalar' assesses sqrt(|u|² + 2k): never more lenient than the vector speed, it needs the wake
    fields (wake=3 or the default package; the reference model has none) and excludes GEM."""
    from fixtures.footprints import building, city
    from shapely.geometry import box
    value = city(building("b", box(8, 8, 16, 14), 10))
    options = dict(bounds=(0, 0, 0, 40, 30, 32), parameterizations=wind.Parameterizations(wake=3),
                   solver=wind.Solver(stop="multiplier_change", max_iterations=60))
    pair = [wind.run(value, wind.LogProfile(speed, d), **options) for speed, d in ((3, 0), (7, 270))]
    hours, angles = [3, 7, 9, 12], [0, 270, 270, 0]
    vector = comfort.assess_results(pair, hours, angles)
    scalar = comfort.assess_results(pair, hours, angles, speed="scalar")
    samples = [r.sample(1.75, method="linear") for r in pair]
    expected = comfort.assess(hours, angles, np.stack([s.scalar_speed for s in samples]), [0, 270], [3, 7], height=1.75)
    np.testing.assert_array_equal(scalar.comfort, expected.comfort)
    valid = vector.comfort >= 0
    np.testing.assert_array_equal(scalar.comfort >= 0, valid)
    assert np.all(scalar.comfort[valid] >= vector.comfort[valid])
    for threshold, fraction in vector.exceedance.items():
        assert np.all(scalar.exceedance[threshold][valid] >= fraction[valid])
    assert any(np.any(scalar.exceedance[s][valid] > vector.exceedance[s][valid]) for s in vector.exceedance)
    runs = scalar.metadata["runs"]
    assert runs["speed"].startswith("scalar") and len(runs["inflow_tke"]) == 2
    assert vector.metadata["runs"]["speed"].startswith("vector")
    json.dumps(scalar.metadata, allow_nan=False)
    earlier = [wind.run(City(), wind.LogProfile(s, d), bounds=(0, 0, 0, 24, 24, 32),
                        parameterizations=reference_parameterizations()) for s, d in ((3, 0), (7, 90))]
    with pytest.raises(ValueError, match="wake fields"):
        comfort.assess_results(earlier, [3], [0], speed="scalar")
    with pytest.raises(ValueError, match="speed must be"):
        comfort.assess_results(pair, [3], [0], speed="gust")
    with pytest.raises(ValueError, match="already contains the turbulence"):
        comfort.assess_results(pair, [3], [0], comfort.CITY_OF_LONDON, speed="scalar", peak_factor=3)
