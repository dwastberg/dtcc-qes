"""Native input/grid eligibility is shared with runtime float32 narrowing."""
import json

import pytest
from dtcc_core.model import City
from dtcc_qes import _qes,wind
from fixtures.geometry import tower_city
from fixtures.specs import pedestrian_solver, reference_parameterizations

pytestmark=pytest.mark.usefixtures("dtcc_logger")
BOUNDS=(0,0,0,160,160,64)


def test_preview_schema_unknown_inflow_and_nonadaptive_modes():
    city=City();bounds=(0,0,0,24,24,32)
    assert wind.preview_grid(city,bounds=bounds).eligibility is None
    for solver in (wind.Solver(),wind.Solver(max_solve_seconds=1,monitor=wind.MonitorSpec((0,24,0,24)))):
        preview=wind.preview_grid(city,bounds=bounds,solver=solver)
        assert preview.eligibility==dict(mode=solver.mode,policy=None,exclusions=[],pending_runtime_checks=[])
        assert preview.domain["inflow"]=="unknown"
    with pytest.raises(ValueError,match="explicit profile.*grid-only"):
        wind.preview_grid(city,bounds=bounds,solver=pedestrian_solver())


def test_eligibility_does_not_construct_runner_or_invent_execution(monkeypatch):
    monkeypatch.setattr(_qes,"WindRunner",lambda:pytest.fail("allocated native fields"))
    preview=wind.preview_grid(tower_city(),speed=5,direction=270,bounds=BOUNDS,solver=pedestrian_solver(),
                              parameterizations=reference_parameterizations())
    expected=[] if _qes.solver_policy_build_supported else ["unqualified_build"]
    assert preview.eligibility["exclusions"]==expected
    assert preview.eligibility["pending_runtime_checks"]==["actual_thread_team"]
    assert set(preview.eligibility)=={"mode","policy","exclusions","pending_runtime_checks"}
    json.dumps(preview.eligibility,allow_nan=False)


def test_preflight_uses_native_narrowed_grid_and_inflow():
    """Float64 inputs that narrow to the qualified float32 values must not be excluded."""
    profile=wind.LogProfile(5.000000001,270,reference_height=10.000000001,roughness_length=.100000000001)
    preview=wind.preview_grid(tower_city(),profile,bounds=BOUNDS,resolution=2.000000000001,
                               solver=pedestrian_solver(),parameterizations=reference_parameterizations())
    assert preview.eligibility["exclusions"]==([] if _qes.solver_policy_build_supported else ["unqualified_build"])


def with_thread_team(exclusions,record):
    """Add the exclusion the runtime gives a thread team outside pedestrian-v1 (1-4 threads), in policy order."""
    out=list(exclusions)
    if record["actual_threads"]>4:
        at=sum(1 for reason in out[:2] if reason in ("unqualified_build","unqualified_inflow_profile"))
        out.insert(at,"unqualified_thread_team")
    return out


def test_full_exclusions_are_finalized_and_copied_from_native_record():
    solver=pedestrian_solver(precision="float64",max_iterations=3)
    result=wind.run(City(),wind.UniformProfile(5,270),bounds=(0,0,0,80,80,32),
                    solver=solver,turbulence=wind.Turbulence(),parameterizations=reference_parameterizations())
    expected=with_thread_team((["unqualified_build"] if not _qes.solver_policy_build_supported else [])+[
        "unqualified_inflow_profile","unqualified_precision","turbulence_outside_assessment_scope",
        "unqualified_grid","unqualified_geometry"],result.solver["record"])
    # Required heights remain valid monitor inputs on the excluded small grid.
    assert result.solver["record"]["exclusions"]==expected
    assert result.qualification["solver"]["exclusions"]==expected
    assert result.qualification["solver"]["pending_runtime_checks"]==[]
    assert result.solver["record"]["assessment_reason"]==expected[0]
    assert result.qualification["solver"]["mode"]=="adaptive"


def test_known_grid_exclusion_raises_before_native_runner(monkeypatch):
    monkeypatch.setattr(_qes,"WindRunner",lambda:pytest.fail("allocated native fields"))
    solver=pedestrian_solver(raise_on_failure=True)
    with pytest.raises(wind.UnacceptedResultError) as error:
        wind.run(tower_city(),speed=5,direction=270,bounds=(0,0,0,160,160,66),solver=solver)
    assert error.value.diagnostics is None and error.value.record is None
    assert "unqualified_grid" in error.value.exclusions or not _qes.solver_policy_build_supported


@pytest.mark.parametrize("precision,turbulence",[("float32",None),("float64",None),("float32",wind.Turbulence())])
def test_preview_first_reason_matches_runtime_with_actual_team(precision,turbulence):
    solver=pedestrian_solver(precision=precision,max_iterations=3)
    options=dict(bounds=BOUNDS,solver=solver,turbulence=turbulence)
    preview=wind.preview_grid(tower_city(),speed=5,direction=270,**options)
    result=wind.run(tower_city(),speed=5,direction=270,**options)
    # The preview leaves the thread team pending; the runtime adds it right after the build exclusion.
    assert preview.eligibility["pending_runtime_checks"]==["actual_thread_team"]
    record=result.solver["record"]
    assert record["exclusions"]==with_thread_team(preview.eligibility["exclusions"],record)


def test_actual_eight_thread_team_is_finalized_in_fresh_process(tmp_path):
    import os
    import subprocess
    import sys
    script = '''
import json
from dtcc_qes import wind, _qes
from fixtures.geometry import tower_city
from fixtures.specs import pedestrian_solver, reference_parameterizations
options=dict(bounds=(0,0,0,160,160,64),solver=pedestrian_solver(max_iterations=1))
preview=wind.preview_grid(tower_city(),speed=5,direction=270,**options)
result=wind.run(tower_city(),speed=5,direction=270,**options)
record=result.solver["record"]
assert "unqualified_thread_team" not in preview.eligibility["exclusions"]
assert preview.eligibility["pending_runtime_checks"]==["actual_thread_team"]
assert record["actual_threads"] == (8 if _qes.openmp_enabled else 1)
assert ("unqualified_thread_team" in record["exclusions"]) == _qes.openmp_enabled
assert result.qualification["solver"]["pending_runtime_checks"]==[]
'''
    env=os.environ|dict(OMP_NUM_THREADS="8",OMP_DYNAMIC="FALSE")
    env["PYTHONPATH"]=os.pathsep.join(filter(None,[env.get("PYTHONPATH"),str(__import__('pathlib').Path(__file__).parent)]))
    completed=subprocess.run([sys.executable,"-c",script],env=env,capture_output=True,text=True,timeout=30)
    assert completed.returncode==0,completed.stdout+completed.stderr
