"""Execute the documentation snippets and demos with real solves and a mocked city fetch."""
import ast
import inspect
from pathlib import Path
import re
import runpy

import numpy as np
import pytest
from dtcc_qes import wind,comfort

ROOT=Path(__file__).resolve().parents[1]
pytestmark=pytest.mark.usefixtures("dtcc_logger")
# Pages whose Python snippets are complete programs. building-contacts.md, spreading-wake.md and
# SAMPLING_DIAGNOSTICS.md show fragments that continue an earlier example, so they are not executed.
CURRENT_DOCS=["README.md","docs/wind-profiles.md","docs/wind-comfort.md","docs/wind-comfort-dataset.md"]


@pytest.mark.parametrize("document",CURRENT_DOCS)
def test_current_python_snippets(document,fetched,caplog,weather,monkeypatch,tmp_path):
    monkeypatch.chdir(tmp_path)  # snippets write their outputs (comfort.png) to the working directory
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
    content=(ROOT/document).read_text()
    for i,code in enumerate(re.findall(r"```python\n(.*?)```",content,re.S)):
        exec(compile(code,f"{document}:snippet-{i+1}","exec"),scope)
    warnings=[r.message for r in caplog.records if r.name=="dtcc-qes" and r.levelname=="WARNING"]
    assert not warnings,warnings


@pytest.mark.parametrize("demo",["wind_dataset.py","wind_comfort_dataset.py"])
def test_demos_take_no_arguments(demo):
    main=runpy.run_path(str(ROOT/'demo'/demo))["main"]
    assert not inspect.signature(main).parameters
    assert "argparse" not in (ROOT/'demo'/demo).read_text()


def test_network_demo_uses_current_dataset_request(fetched,monkeypatch):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    monkeypatch.setattr(plt,'show',lambda *args,**kwargs:None)
    main=runpy.run_path(str(ROOT/'demo/wind_dataset.py'))["main"]
    # The demo's settings are module constants; point them at the offline test city.
    monkeypatch.setitem(main.__globals__,"BOUNDS",(0,0,30,24))
    monkeypatch.setitem(main.__globals__,"RESOLUTION",2.0)
    result=main()
    assert fetched and list(fetched[0]["bounds"])==[0,0,30,24] and result.field("speedup").values.size


def test_no_tool_or_demo_calls_wind_with_removed_arguments():
    # Tools are not executed by the tests; this keeps them on the current API.
    removed={"wind_speed","wind_direction","reference_height","roughness_length","tolerance",
             "max_iterations","solver_precision","solver_control","raise_on_nonconvergence","raise_on_unaccepted"}
    violations=[]
    for folder in ("src/dtcc_qes","tools","demo"):
        for path in (ROOT/folder).glob('*.py'):
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr in ("run","preview_grid") and isinstance(node.func.value,ast.Name) and node.func.value.id=="wind":
                    bad={k.arg for k in node.keywords}&removed
                    if bad or len(node.args)>2:
                        violations.append((str(path.relative_to(ROOT)),node.lineno,sorted(bad)))
    assert not violations,violations
