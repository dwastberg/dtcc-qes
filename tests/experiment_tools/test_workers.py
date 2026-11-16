"""Process supervision retains events, failures and whole-answer deadlines."""
from pathlib import Path
import sys

from tools.experiment_tools.workers import run_worker


def test_supervised_worker_preserves_events_and_stderr(tmp_path):
    script = ('import json,sys; '
              'print("__QES_EVENT__ " + json.dumps({"kind":"begin","label":"fixture"}),flush=True); '
              'print("diagnostic",file=sys.stderr); '
              'print("__QES_EVENT__ " + json.dumps({"kind":"done","label":"fixture"}),flush=True)')
    result = run_worker([sys.executable, '-S', '-c', script], tmp_path / 'worker.log',
                        deadline=3., rss_limit=64 * 2**30)
    assert result['complete']
    assert [e['kind'] for e in result['events']] == ['begin', 'done']
    assert Path(result['stderr_path']).read_text().strip() == 'diagnostic'


def test_begin_event_cannot_extend_deadline(tmp_path):
    script = ('import time; '
              'print(\'__QES_EVENT__ {"kind":"begin","label":"slow"}\',flush=True); '
              'time.sleep(10)')
    result = run_worker([sys.executable, '-S', '-c', script], tmp_path / 'slow.log',
                        deadline=.1, rss_limit=64 * 2**30)
    assert result['status'] == 'timeout' and not result['complete']
