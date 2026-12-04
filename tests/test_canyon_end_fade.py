"""The street-canyon zone fades towards the field it replaced at its open ends (canyon_end_fade)."""
import numpy as np
import pytest
from dtcc_qes import _qes, wind
from fixtures.turbulence_domain import blocks
from fixtures.wake import SINGLE, single

ROW = dict(speed=5, direction=270, resolution=2, bounds=(0, 0, 0, 160, 160, 64), solver=wind.Solver(max_iterations=200))


def test_round_trip_and_default():
    assert wind.Parameterizations().canyon_end_fade is _qes.ModelSettings().canyon_end_fade is False
    spec = wind.Parameterizations(canyon_end_fade=True)
    assert wind.Parameterizations.from_dict(spec.to_dict()) == spec
    old = spec.to_dict()
    del old["canyon_end_fade"]
    assert wind.Parameterizations.from_dict(old) == wind.Parameterizations()


@pytest.mark.parametrize("changes, match", [(dict(canyon_end_fade=1), "must be a bool"),
                                            (dict(canyon_end_fade=True, street_canyon=0), "street_canyon=1")])
def test_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        wind.Parameterizations(**changes)


def test_no_canyon_no_change():
    base = wind.run(single(), speed=5, direction=270, **SINGLE)
    faded = wind.run(single(), speed=5, direction=270, **SINGLE,
                     parameterizations=wind.Parameterizations(canyon_end_fade=True))
    np.testing.assert_array_equal(faded.velocity, base.velocity)


def test_canyon_ends_fade_and_flags_stay():
    city = blocks((10, 10, 10, 20), width=8)
    base = wind.run(city, **ROW)
    faded = wind.run(city, **ROW, parameterizations=wind.Parameterizations(canyon_end_fade=True))
    assert (np.asarray(base.cell_flags) == 6).any()
    np.testing.assert_array_equal(faded.cell_flags, base.cell_flags)
    assert not np.array_equal(faded.velocity, base.velocity)
    assert faded.metadata["model"]["canyon_end_fade"] is faded.metadata["model"]["parameterizations"]["canyon_end_fade"] is True
