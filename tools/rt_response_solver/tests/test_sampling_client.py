"""Preparation/serialization gates use stubs and never launch electronic work."""
import copy
import json
import sys
from types import SimpleNamespace

import pytest

from rt_response_solver import cli, execution
from rt_response_solver.execution import BackendNotSupported, ExecutionError, explain, prepare
from rt_response_solver.material import digest
from test_execution import prepared_case


@pytest.fixture
def sampling_case(prepared_case):
    template, _ = prepared_case
    source = (template / 'INPUT').read_text()
    (template / 'INPUT').write_text(source.replace('td_erf_t0 3.25', 'td_erf_t0 1.0'))
    plan_path = template.parent / 'plan.json'
    planned = json.loads(plan_path.read_text())
    planned['duration_fs'] = 2.0
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(planned))
    return template, plan_path


def _prepare(sampling_case, name='run', **kwargs):
    template, plan_path = sampling_case
    root = template.parent / name
    # Isolate sampling capability gates using the legacy predictor choice.
    # Default first-order and its independent capability are tested elsewhere.
    kwargs.setdefault('chg_extrap', 'none')
    return root, prepare(plan_path, template, root, **kwargs)


def test_prepared_id_covers_exact_schedules_and_explain_exposes_actual_clocks(sampling_case):
    root, manifest = _prepare(sampling_case, sampling='segmented')
    assert manifest == json.loads((root / 'prepared.json').read_text())
    assert all(branch['sampling']['schema'] == 'abacus.rt-response.sampling.v1'
               for branch in manifest['branches'])
    assert manifest['prepared_id'] == digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    changed = copy.deepcopy(manifest)
    changed['branches'][0]['sampling']['electronic_steps'][1] += 1
    assert manifest['prepared_id'] != digest({key: value for key, value in changed.items() if key != 'prepared_id'})
    explanation = explain(manifest)
    assert explanation['sampling']['mode'] == 'segmented'
    assert explanation['sampling_schedules'][0]['stages']['middle']['actual_points'] == 5
    assert explanation['sampling_schedules'][0]['stages']['late']['plateau_certified'] is False


def test_request_only_adds_force_steps_to_segmented_branch(sampling_case):
    root, manifest = _prepare(sampling_case, sampling='segmented')
    request = root / 'control' / 'branch.request'
    branch = manifest['branches'][0]
    execution._worker_request(request, manifest, 'branch', branch)
    fields = dict(line.split('=', 1) for line in request.read_text().splitlines())
    assert [int(step) for step in fields['force_sample_steps'].split(',')] == branch['sampling']['electronic_steps']
    assert len(fields) == 14
    execution._worker_request(request, manifest, 'producer')
    assert 'force_sample_steps=' not in request.read_text()
    execution._worker_request(request, manifest, 'cleanup')
    assert 'force_sample_steps=' not in request.read_text()


def test_api_none_keeps_legacy_dense_worker_request(sampling_case):
    root, manifest = _prepare(sampling_case)
    assert manifest['sampling'] == {'mode': 'every_step'}
    assert all('sampling' not in branch for branch in manifest['branches'])
    request = root / 'control' / 'branch.request'
    execution._worker_request(request, manifest, 'branch', manifest['branches'][0])
    assert len(request.read_text().splitlines()) == 13
    assert 'force_sample_steps=' not in request.read_text()


def test_prepare_rejects_old_sampling_capability_before_staging(sampling_case, monkeypatch):
    monkeypatch.setattr(execution, 'probe_backend', lambda command: {'observation_sampling': 'old'})
    with pytest.raises(BackendNotSupported, match='explicit_force_steps_v1'):
        _prepare(sampling_case, sampling='segmented', backend=[sys.executable])
    assert not (sampling_case[0].parent / 'run').exists()


def test_legacy_every_step_still_accepts_capability_without_sampling(sampling_case, monkeypatch):
    monkeypatch.setattr(execution, 'probe_backend', lambda command: {})
    _, manifest = _prepare(sampling_case, sampling='every_step', backend=[sys.executable])
    assert manifest['sampling']['mode'] == 'every_step'


def test_new_sampling_capability_is_recorded(sampling_case, monkeypatch):
    capability = {'observation_sampling': 'explicit_force_steps_v1'}
    monkeypatch.setattr(execution, 'probe_backend', lambda command: capability)
    _, manifest = _prepare(sampling_case, sampling='segmented', backend=[sys.executable])
    assert manifest['capabilities'] == capability


def test_execute_rechecks_sampling_capability_before_worker_or_lock(sampling_case, monkeypatch):
    root, _ = _prepare(sampling_case, sampling='segmented')
    monkeypatch.setattr(execution, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(execution, 'probe_backend', lambda command: {})
    monkeypatch.setattr(execution, '_launch', lambda *args, **kwargs: pytest.fail('worker was started'))
    with pytest.raises(BackendNotSupported, match='explicit_force_steps_v1'):
        execution.execute(root, backend=[sys.executable])
    assert not (root / 'control' / 'execute.lock').exists()
    assert not (root / 'control' / 'execution.json').exists()


@pytest.mark.parametrize('corruption,message', [
    ('schema', 'schema or mode'),
    ('time', 'actual native electronic steps'),
    ('signed-step-limit', 'signed 32-bit'),
    ('input-frame-limit', 'signed 32-bit'),
    ('request-size', '64 KiB'),
])
def test_execute_validates_rehashed_schedule_before_scf(sampling_case, monkeypatch, corruption, message):
    root, manifest = _prepare(sampling_case, sampling='segmented')
    branch = manifest['branches'][0]
    if corruption == 'schema':
        branch['sampling']['schema'] = 'unknown'
    elif corruption == 'time':
        branch['sampling']['time_fs'][1] += .01
    elif corruption == 'signed-step-limit':
        branch['propagation_steps'] = 2**31
    elif corruption == 'input-frame-limit':
        branch['propagation_steps'] = 2**31 - 1
    else:
        manifest['source_id'] = 'x' * 65536
    manifest['prepared_id'] = digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    (root / 'prepared.json').write_text(json.dumps(manifest))
    monkeypatch.setattr(execution, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(execution, 'probe_backend', lambda command: {
        'observation_sampling': 'explicit_force_steps_v1'})
    monkeypatch.setattr(execution, '_launch', lambda *args, **kwargs: pytest.fail('worker was started'))
    with pytest.raises(ExecutionError, match=message):
        execution.execute(root, backend=[sys.executable])
    assert not (root / 'control' / 'execute.lock').exists()
    assert not (root / 'control' / 'execution.json').exists()


@pytest.mark.parametrize('force_steps', [[0, 20, 40], None])
def test_collection_rejects_missing_or_posthoc_only_force_sampling(sampling_case, monkeypatch, force_steps):
    root, manifest = _prepare(sampling_case, sampling='segmented')
    branch = manifest['branches'][0]
    state = {'capabilities': {'source_commit': 'synthetic', 'backend_id': 'synthetic'}, 'binary_sha256': 'synthetic'}
    record = {'native_layout': {'branch_layout_id': 'synthetic'}}

    def bundle(tsv_path, metadata, *, berry_path, output_path):
        assert metadata['execution']['sampling'] == branch['sampling']
        output_path.write_text('{}')
        return SimpleNamespace(metadata={'native_endpoints': {
            'electronic_step': list(range(branch['propagation_steps'] + 1)),
            'force_electronic_step': force_steps}})

    monkeypatch.setattr(execution, '_save_bundle', bundle)
    with pytest.raises(ExecutionError, match='force observations do not match'):
        execution._collect_observations(root, manifest, branch, state, record)


def test_collection_requires_contiguous_endpoints_even_with_correct_force_steps(sampling_case, monkeypatch):
    root, manifest = _prepare(sampling_case, sampling='segmented')
    branch = manifest['branches'][0]
    state = {'capabilities': {'source_commit': 'synthetic', 'backend_id': 'synthetic'}, 'binary_sha256': 'synthetic'}
    record = {'native_layout': {'branch_layout_id': 'synthetic'}}

    def bundle(tsv_path, metadata, *, berry_path, output_path):
        endpoints = list(range(branch['propagation_steps'] + 1))
        endpoints[1] = 0
        output_path.write_text('{}')
        return SimpleNamespace(metadata={'native_endpoints': {
            'electronic_step': endpoints, 'force_electronic_step': branch['sampling']['electronic_steps']}})

    monkeypatch.setattr(execution, '_save_bundle', bundle)
    with pytest.raises(ExecutionError, match='complete requested propagation'):
        execution._collect_observations(root, manifest, branch, state, record)


def test_cli_defaults_to_segmented_with_five_middle_points(monkeypatch, capsys):
    monkeypatch.setattr(cli, 'prepare', lambda *args, **kwargs: {'sampling': kwargs['sampling']})
    cli.main(['prepare', 'unused-plan', '--template-dir', 'unused-template', '--output-dir', 'unused-run'])
    options = json.loads(capsys.readouterr().out)['sampling']
    assert options == {'mode': 'segmented', 'initial_points': 3, 'middle_points': 5,
                       'quarter_points': 0, 'plateau_points': 3, 'plateau_window_fs': None}


def test_cli_can_select_three_middle_points_and_explicit_late_window(monkeypatch, capsys):
    monkeypatch.setattr(cli, 'prepare', lambda *args, **kwargs: {'sampling': kwargs['sampling']})
    cli.main(['prepare', 'unused-plan', '--template-dir', 'unused-template', '--output-dir', 'unused-run',
              '--middle-points', '3', '--plateau-window-fs', '4', '6'])
    options = json.loads(capsys.readouterr().out)['sampling']
    assert options['middle_points'] == 3
    assert options['plateau_window_fs'] == [4., 6.]


def test_cli_legacy_dense_switch(monkeypatch, capsys):
    monkeypatch.setattr(cli, 'prepare', lambda *args, **kwargs: {'sampling': kwargs['sampling']})
    cli.main(['prepare', 'unused-plan', '--template-dir', 'unused-template', '--output-dir', 'unused-run',
              '--sampling', 'every_step'])
    assert json.loads(capsys.readouterr().out)['sampling'] == 'every_step'


def test_cli_and_native_request_include_quarter_probes(sampling_case, monkeypatch, capsys):
    monkeypatch.setattr(cli, 'prepare', lambda *args, **kwargs: {'sampling': kwargs['sampling']})
    cli.main(['prepare', 'unused-plan', '--template-dir', 'unused-template', '--output-dir', 'unused-run',
              '--quarter-points', '2'])
    options = json.loads(capsys.readouterr().out)['sampling']
    assert options['quarter_points'] == 2
    template, plan_path = sampling_case
    plan = json.loads(plan_path.read_text())
    plan['targets'] = ['bec', 'epsilon']
    plan['plan_id'] = digest({key: value for key, value in plan.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(plan))
    root, manifest = _prepare(sampling_case, sampling=options)
    for branch in manifest['branches']:
        schedule = branch['sampling']
        request = root / 'control' / 'branch.request'
        execution._worker_request(request, manifest, 'branch', branch)
        fields = dict(line.split('=', 1) for line in request.read_text().splitlines())
        steps = [int(step) for step in fields['force_sample_steps'].split(',')]
        assert set(schedule['stages']['quarter']['electronic_steps']).issubset(steps)
        assert schedule['stages']['quarter']['time_fs'] == pytest.approx([.4, .5])
        assert fields['berry_sample_on_force_steps'] == '1'
    assert manifest['prepared_id'] == digest({k: v for k, v in manifest.items() if k != 'prepared_id'})


def test_window_berry_request_and_independent_capability_gate(sampling_case, monkeypatch):
    template, plan_path = sampling_case
    plan = json.loads(plan_path.read_text())
    plan['targets'] = ['bec', 'epsilon']
    plan['plan_id'] = digest({key: value for key, value in plan.items() if key != 'plan_id'})
    plan_path.write_text(json.dumps(plan))
    root, manifest = _prepare(sampling_case, sampling='segmented')
    branch = manifest['branches'][0]
    request = root / 'control' / 'branch.request'
    execution._worker_request(request, manifest, 'branch', branch)
    assert 'berry_sample_on_force_steps=1' in request.read_text()
    assert branch['sampling']['berry_evaluation'] == 'explicit_berry_steps_v1'
    monkeypatch.setattr(execution, 'probe_backend', lambda command: {
        'observation_sampling': 'explicit_force_steps_v1'})
    with pytest.raises(BackendNotSupported, match='explicit_berry_steps_v1'):
        _prepare(sampling_case, name='old-backend', sampling='segmented', backend=[sys.executable])


@pytest.mark.parametrize('explicit', [None, '1', '2'])
def test_preparation_defaults_link_order_to_two_but_preserves_explicit_template(sampling_case, explicit):
    template, _ = sampling_case
    if explicit is not None:
        with (template / 'INPUT').open('a') as stream:
            stream.write('\nberry_link_order ' + explicit + '\n')
    root, manifest = _prepare(sampling_case)
    expected = explicit or '2'
    for branch in manifest['branches']:
        assert execution.read_input(root / branch['cwd'] / 'INPUT')['berry_link_order'] == expected
