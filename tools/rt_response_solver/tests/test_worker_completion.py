"""Exit/validation isolation, including real Linux worker subprocesses."""
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from rt_response_solver import execution as E, worker_completion as W
from rt_response_solver.checkpoint import CheckpointError
from test_execution import prepared_case


@pytest.mark.parametrize('failure_first', [True, False])
def test_finished_sibling_is_collected_regardless_of_failure_order(monkeypatch, failure_first):
    monkeypatch.setattr(W, 'require_group_exited', lambda process: None)
    entries = []
    for identifier, code in [('bad', 7), ('good', 0)]:
        entries.append((SimpleNamespace(poll=lambda code=code: code), {'id': identifier},
                        {'id': identifier, 'state': 'running', 'launch_monotonic_seconds': 0}))
    if not failure_first:
        entries.reverse()
    saved = []
    state = {'errors': []}
    count = W.reap_finished(entries, state=state, collect=lambda branch, record: record.update(validated=True),
                            persist=lambda record: saved.append(dict(record)))
    assert count == 2 and entries == []
    by_id = {record['id']: record for record in saved}
    assert by_id['good']['state'] == 'completed' and by_id['good']['validated']
    assert by_id['bad']['state'] == 'failed' and len(state['errors']) == 1


def _slow_coarse(template):
    worker = template.parent / 'mock_worker.py'
    text = worker.read_text()
    text = text.replace('time.sleep(0.15)',
                        "time.sleep(0.8 if request['branch_id'].endswith('h01') else 0.15)")
    worker.write_text(text)


@pytest.mark.parametrize('kind', ['observations', 'checkpoint'])
def test_branch_validation_failure_does_not_kill_independent_branch(prepared_case, monkeypatch, kind):
    _, create = prepared_case
    root, manifest, command = create()
    original = E._collect_branch

    def collect(root, manifest, branch, state, record):
        if branch['id'] == manifest['branches'][0]['id']:
            if kind == 'checkpoint':
                raise CheckpointError('damaged checkpoint fixture')
            raise E.ExecutionError('missing final endpoint fixture')
        original(root, manifest, branch, state, record)

    monkeypatch.setattr(E, '_collect_branch', collect)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    assert [record['state'] for record in result['branches']] == ['failed', 'completed']
    assert result['pending_branch_ids'] == [] and result['not_started_branch_ids'] == []
    assert not (root / 'analysis.json').exists()
    for record in result['branches']:
        receipt = json.loads((root/'control/branch-results'/(record['id']+'.json')).read_text())
        assert receipt['branch']['state'] == record['state']
    assert result['cleanup'] == 'complete' and result['allocation']['released']


def test_global_monitor_failure_retains_already_completed_branch(prepared_case, monkeypatch):
    template, create = prepared_case
    _slow_coarse(template)
    root, _, command = create()
    original = E._monitor_workers

    def monitor(resources, allocation, state, wire_bytes, **kwargs):
        if any(record['state'] == 'completed' for record in state['branches']):
            raise E.AllocationError('persistent live worker memory unavailable fixture')
        original(resources, allocation, state, wire_bytes, **kwargs)

    monkeypatch.setattr(E, '_monitor_workers', monitor)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    assert [record['state'] for record in result['branches']] == ['completed', 'terminated']
    record = result['branches'][0]
    assert (root/record['observation_bundle']).is_file()
    assert json.loads((root/'control/branch-results'/(record['id']+'.json')).read_text())['branch']['state']=='completed'
    assert result['cleanup'] == 'complete' and result['allocation']['released']


def test_persistence_failure_is_global_and_does_not_erase_completed_receipt(prepared_case, monkeypatch):
    template, create = prepared_case
    _slow_coarse(template)
    root, _, command = create()
    original = E._json
    tripped = []

    def write(path, value):
        if (Path(path).name == 'execution.json' and not tripped
                and any(record['state'] == 'completed' for record in value.get('branches', []))):
            tripped.append(True)
            raise OSError('execution index write failure fixture')
        original(path, value)

    monkeypatch.setattr(E, '_json', write)
    result = E.execute(root, backend=command)
    assert tripped and result['state'] == 'failed'
    record = result['branches'][0]
    assert record['state'] == 'completed'
    assert json.loads((root/'control/branch-results'/(record['id']+'.json')).read_text())['branch']['state']=='completed'
    assert result['cleanup'] == 'complete' and result['allocation']['released']


def test_completed_sessions_are_reaped_before_monitoring(prepared_case, monkeypatch):
    template, create = prepared_case
    _slow_coarse(template)
    root, _, command = create()
    original = E._monitor_workers

    def monitor(resources, allocation, state, wire_bytes, **kwargs):
        # If output exists and the launcher has been reaped, it must already
        # have a validated record when the next monitor tick runs.
        for record in state['branches']:
            marker = root/'control'/(record['id']+'.finished')
            if marker.exists() and record.get('state') == 'completed':
                assert (root/'control/branch-results'/(record['id']+'.json')).is_file()
        original(resources, allocation, state, wire_bytes, **kwargs)

    monkeypatch.setattr(E, '_monitor_workers', monitor)
    result = E.execute(root, backend=command)
    assert result['state'] == 'completed_unassessed', result['errors']
    assert all(record['state'] == 'completed' for record in result['branches'])


def test_initial_state_write_failure_still_finalizes_without_starting_worker(prepared_case, monkeypatch):
    _, create = prepared_case
    root, manifest, command = create()
    original = E._json
    tripped = []

    def write(path, value):
        if Path(path).name == 'execution.json' and not tripped:
            tripped.append(True)
            raise OSError('initial write failure fixture')
        original(path, value)

    monkeypatch.setattr(E, '_json', write)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed' and result['owned_sessions'] == []
    assert set(result['not_started_branch_ids']) == {branch['id'] for branch in manifest['branches']}
    assert json.loads((root/'control/execution.json').read_text())['state'] == 'failed'


def test_start_failure_is_recorded_and_other_pending_work_not_silently_lost(prepared_case, monkeypatch):
    _, create = prepared_case
    root, manifest, command = create()
    original = E._launch

    def launch(*args, **kwargs):
        if kwargs['role'] == 'branch':
            raise OSError('branch Popen failure fixture')
        return original(*args, **kwargs)

    monkeypatch.setattr(E, '_launch', launch)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    assert result['branches'][0]['state'] == 'failed_to_start'
    assert len(result['not_started_branch_ids']) == len(manifest['branches'])-1
    assert result['cleanup'] == 'complete' and result['allocation']['released']


def test_local_failure_does_not_discard_pending_second_wave(prepared_case, monkeypatch):
    template, create = prepared_case
    path = template.parent / 'plan.json'
    plan = json.loads(path.read_text())
    candidate = json.loads(json.dumps(plan['direction_candidates'][0]))
    candidate.update(name='xy', unit_cartesian_direction=[0.6, 0.8, 0])
    plan['direction_candidates'].append(candidate)
    plan['chosen']['fields'].append('xy')
    plan['plan_id'] = E.digest({key: value for key, value in plan.items() if key != 'plan_id'})
    path.write_text(json.dumps(plan))
    root, manifest, command = create()
    original = E._collect_branch

    def collect(root, manifest, branch, state, record):
        if branch['id'] == manifest['branches'][0]['id']:
            raise E.ExecutionError('single branch output validation fixture')
        original(root, manifest, branch, state, record)

    monkeypatch.setattr(E, '_collect_branch', collect)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    assert len(result['branches']) == 4
    assert sum(record['state'] == 'completed' for record in result['branches']) == 3
    assert result['pending_branch_ids'] == []
    assert len(result['completed_branch_ids']) == 3
    assert not (root/'analysis.json').exists()


def test_persistent_output_io_failure_stays_global_and_is_not_called_termination(prepared_case, monkeypatch):
    import errno
    _, create = prepared_case
    root, _, command = create()

    def collect(*args):
        raise OSError(errno.EIO, 'persistent branch storage failure fixture')

    monkeypatch.setattr(E, '_collect_branch', collect)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    failed = [record for record in result['branches'] if record['state'] == 'collection_failed']
    assert failed and all(record['exit_code'] == 0 for record in failed)
    assert all('observation_bundle' not in record for record in result['branches'])
    assert not (root/'analysis.json').exists()
    assert result['cleanup'] == 'complete' and result['allocation']['released']
