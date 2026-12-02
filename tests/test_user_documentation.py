"""Execute the documentation snippets and demos with real solves and a mocked city fetch."""
import ast
from pathlib import Path
import re
import runpy

import numpy as np
import pytest
from dtcc_qes import wind,comfort
from fixtures.datasets import source_city,fetched
from fixtures.weather import weather

ROOT=Path(__file__).resolve().parents[1]
pytestmark=pytest.mark.usefixtures("dtcc_logger")
CURRENT_DOCS=["README.md","docs/wind-profiles.md","docs/wind-comfort.md","docs/solver-control.md"]
# Study reports are not distributed; check their snippets where the checkout has them.
CURRENT_DOCS+=[name for name in ("docs/precision-and-horizontal-verification.md",) if (ROOT/name).exists()]


@pytest.mark.parametrize("document",CURRENT_DOCS)
def test_current_python_snippets(document,fetched,caplog,weather,monkeypatch):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    monkeypatch.setattr(plt, 'show', lambda: None)
    from dtcc_core import datasets
    from dtcc_core.model import City, TimeSeries
    # README's comfort example also retrieves weather; keep documentation tests offline.
    historical = datasets.weather_history
    def fetch_weather(**kwargs):
        times = np.arange(np.datetime64(kwargs['start'], 'ns'), np.datetime64(kwargs['end'], 'ns'),
                          np.timedelta64(1, 'h'))
        for key, series in list(weather.series.items()):
            weather.series[key] = TimeSeries(name=series.name, times=times,
                values=np.resize(series.values, len(times)), unit=series.unit,
                association='sample', role='observed')
            weather.observations[key] = {str(t): {'quality': 'G'} for t in times}
        return weather
    fetch_weather.ArgsModel = historical.ArgsModel
    monkeypatch.setattr(datasets, 'weather_history', fetch_weather)
    fetch_city = datasets.city
    def positioned_city(**kwargs):
        from copy import deepcopy
        city = deepcopy(fetch_city(**kwargs))
        bounds = kwargs['bounds']
        if abs(bounds[0]) > 10000:
            city.transform.set_translation(bounds[0], bounds[1], 0)
        return city
    monkeypatch.setattr(datasets, 'city', positioned_city)
    scope=dict(wind=wind,comfort=comfort,city=City(),np=np)
    content=(ROOT/document).read_text().split("## Historical S5–S9 milestone notes")[0]
    for i,code in enumerate(re.findall(r"```python\n(.*?)```",content,re.S)):
        exec(compile(code,f"{document}:snippet-{i+1}","exec"),scope)
    warnings=[r.message for r in caplog.records if r.name=="dtcc-qes" and r.levelname=="WARNING"]
    assert not warnings,warnings


def test_network_demo_uses_current_dataset_request(fetched):
    result=runpy.run_path(str(ROOT/'demo/wind_dataset.py'))["main"](
        ["--bounds","0","0","30","24","--resolution","2","--no-show"])
    assert fetched and result.field("speedup").values.size


def test_live_callers_use_current_python_arguments():
    removed={"wind_speed","wind_direction","reference_height","roughness_length","tolerance",
             "max_iterations","solver_precision","solver_control","raise_on_nonconvergence","raise_on_unaccepted"}
    violations=[]
    for folder in ("src/dtcc_qes","tools","demo"):
        for path in (ROOT/folder).glob('*.py'):
            if path.name=="feature_merge_baseline.py":
                continue  # Explicit old/new archive adapter, exercised separately.
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr in ("run","preview_grid") and isinstance(node.func.value,ast.Name) and node.func.value.id=="wind":
                    bad={k.arg for k in node.keywords}&removed
                    if bad or len(node.args)>2:
                        violations.append((str(path.relative_to(ROOT)),node.lineno,sorted(bad)))
    assert not violations,violations
