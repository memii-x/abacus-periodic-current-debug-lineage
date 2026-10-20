"""Checkpoint and continuation tests use synthetic bytes, never ABACUS runs."""
import copy
from contextlib import nullcontext
import json
from pathlib import Path
import struct
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from rt_response_solver import cli, execution as E
from rt_response_solver.checkpoint import (CheckpointError, ensure_unused, identity,
                                           sha256, validate_checkpoint)
from rt_response_solver.continuation import (_extend_schedule, merge_berry_files, merge_endpoint_files,
                                             prepare_continuation)
from rt_response_solver.material import digest
from rt_response_solver.observations import bundle_from_native, field_profile_values, load_bundle
from rt_response_solver.sampling import plan_sampling, sampling_options
from test_execution import prepared_case


CAPABILITY = {'checkpoint': 'abacus_native_restart_v1', 'source_commit': 'synthetic-checkpoint-source',
              'backend_id': 'synthetic-checkpoint-backend', 'snapshot_detach': True,
              'charge_extrapolation_modes': ['none', 'first-order'],
              'observation_sampling': 'explicit_force_steps_v1',
              'berry_sampling': 'explicit_berry_steps_v1', 'evidence_kind': 'synthetic'}


def write_checkpoint(directory, expected):
    directory = Path(directory)
    directory.mkdir()
    (directory / 'WFC').mkdir()
    for k_index in range(1, expected['native_k_count'] + 1):
        # One-band/one-basis complex NAO file in the real native binary layout.
        header = struct.pack('<i3d2i', k_index, .01 * k_index, 0., 0., 1, 1)
        band = struct.pack('<idd2d', 1, -1., 2., .5, .25)
        (directory / 'WFC' / f'wfk{k_index}g{expected["electronic_step"] + 1}_nao.dat').write_bytes(header + band)
    (directory / 'Restart_td.txt').write_text(
        f'{expected["electronic_step"]} {expected["electronic_step"] - 1} 2 1.0 0\n0 0 0\n0 0 0\n')
    values = {'schema': 'abacus.rt-response.native-restart.v1',
              **{key: expected[key] for key in ('source_id', 'branch_id', 'mpi_ranks',
                                                'electronic_step', 'backend_commit')},
              'storage': 'binary_wfc_and_Restart_td'}
    (directory / 'response_restart.complete').write_text(
        ''.join(f'{key}={value}\n' for key, value in values.items()), encoding='utf-8', newline='\n')


def write_native(root, manifest, branch, start=0):
    cwd = root / branch['cwd']
    output = cwd / 'observations.tsv'
    dt = branch['timestep_fs']
    end = branch['propagation_steps']
    schedule = branch.get('sampling')
    selected = set(schedule['electronic_steps']) if schedule else set(range(end + 1))
    times = np.arange(end + 1) * dt
    fields = field_profile_values(branch['field_profile'], times)
    header = ['electronic_step', 'time_fs', 'Ex_V_A', 'Ey_V_A', 'Ez_V_A',
              'Ax_ha', 'Ay_ha', 'Az_ha', 'energy_Ry', 'accepted_source_version']
    if schedule:
        header.append('force_sampled')
    header += ['Fx_0_eV_A', 'Fy_0_eV_A', 'Fz_0_eV_A']
    rows = ['\t'.join(header)]
    berry = []
    for step in range(start, end + 1):
        version = step - start + 1 if start else 17 + step * 3
        row = [str(step), str(times[step]), *map(str, fields[step]), '0', '0', '0', '-1', str(version)]
        sampled = step in selected
        if schedule:
            row.append(str(int(sampled)))
        row += list(map(str, fields[step] * 2.5)) if sampled else ['', '', '']
        rows.append('\t'.join(row))
        if sampled and 'epsilon' in manifest['plan']['targets']:
            berry.append(f'RT_BERRY_SAMPLE electronic_step={step} time_fs={times[step]:.17e} gdir=0 link_order=2')
            for axis in range(1, 4):
                berry += [f'The calculated polarization direction is in R{axis} direction',
                          'P = 0 (mod 1) (1, 0, 0) C/m^2']
            polar = np.array([.01, .02, .03]) + fields[step] * .1
            berry.append('P_xyz = ' + ' '.join(map(str, polar)) + ' C/m^2')
    output.write_text('\n'.join(rows) + '\n', encoding='utf-8', newline='\n')
    if berry:
        suffix = E.read_input(cwd / 'INPUT')['suffix']
        directory = cwd / ('OUT.' + suffix)
        directory.mkdir()
        (directory / 'berry_pol.log').write_text('\n'.join(berry) + '\n', encoding='utf-8', newline='\n')
    full = list(range(8))
    layout = {'schema': E.LAYOUT_SCHEMA, 'source_id': manifest['source_id'],
              'snapshot_prefix': manifest['snapshot_prefix'], 'branch_id': branch['id'],
              'backend_id': CAPABILITY['backend_id'], 'snapshot_layout_id': 'synthetic-full-layout',
              'branch_layout_id': 'synthetic-full-layout', 'common_layout_verified': True,
              'requested_mode': 'full_bz', 'effective_mode': 'full_bz',
              'full_k_count_spin_free': 8, 'representative_k_count_spin_free': 8,
              'identity_map': True, 'time_reversal': False, 'reduction_active': False,
              'native_map': {'full_to_representative': full, 'representative_full_indices': full,
                             'representative_reciprocal_shifts': [[0, 0, 0] for _ in full],
                             'reciprocal_shift_convention': E.RECIPROCAL_SHIFT_CONVENTION,
                             'star_sizes': [1] * 8, 'member_operations': [0] * 8,
                             'restoration_indices': full, 'permitted_operations': [0]},
              'import_validation': {'checked': False}}
    if start:
        layout['origin'] = 'native_wfc_restart'
        layout['common_layout_verified'] = False
    E._json(Path(str(output) + '.layout.json'), layout)
    return output, layout


@pytest.fixture
def parent_case(prepared_case, monkeypatch):
    template, _ = prepared_case
    input_path = template / 'INPUT'
    input_path.write_text(input_path.read_text().replace('td_erf_t0 3.25', 'td_erf_t0 0.1'))
    plan_path = template.parent / 'plan.json'
    planned = json.loads(plan_path.read_text())
    planned['targets'] = ['bec', 'epsilon']
    planned['plan_id'] = digest({key: value for key, value in planned.items() if key != 'plan_id'})
    E._json(plan_path, planned)
    monkeypatch.setattr(E, 'probe_backend', lambda command: copy.deepcopy(CAPABILITY))
    root = template.parent / 'parent'
    manifest = E.prepare(plan_path, template, root, backend=[sys.executable], kpoint_mode='full_bz',
                         sampling={'mode': 'segmented', 'initial_points': 3,
                                   'middle_points': 3, 'plateau_points': 1}, checkpoint_final=True)
    state = {'schema': 'abacus.rt-response.execution.v2', 'prepared_id': manifest['prepared_id'],
             'source_id': manifest['source_id'], 'capabilities': copy.deepcopy(CAPABILITY),
             'backend_command': [sys.executable], 'binary_sha256': E.file_sha256(sys.executable),
             'state': 'completed_unassessed', 'cleanup': 'complete', 'branches': [],
             'snapshot': {'layout_id': 'synthetic-full-layout', 'full_k_count_spin_free': 8}}
    # The parent is deliberately generated by fixtures, with real parsing of
    # synthetic native output and no worker process or electronic propagation.
    monkeypatch.setattr(E, '_save_bundle', lambda tsv_path, metadata, **kwargs:
                        bundle_from_native(tsv_path, metadata, **kwargs))
    for branch in manifest['branches']:
        output, layout = write_native(root, manifest, branch)
        record = {'id': branch['id'], 'state': 'completed', 'exit_code': 0,
                  'native_layout': layout, 'native_layout_path': str(output.relative_to(root)) + '.layout.json',
                  'native_layout_sha256': E.file_sha256(Path(str(output) + '.layout.json')),
                  'native_map_sha256': digest(layout['native_map']),
                  'native_observations': output.relative_to(root).as_posix(),
                  'native_observations_sha256': E.file_sha256(output)}
        E._collect_observations(root, manifest, branch, state, record)
        expected = identity(manifest, branch, CAPABILITY, state['binary_sha256'],
                            E.read_input(root / branch['cwd'] / 'INPUT'), layout)
        write_checkpoint(root / branch['cwd'] / 'native-restart', expected)
        E._record_checkpoint(root, manifest, branch, state, record)
        state['branches'].append(record)
    E._json(root / 'control' / 'execution.json', state)
    return root, manifest, state


def test_opt_in_checkpoint_does_not_change_old_packages(prepared_case):
    _, create = prepared_case
    root, manifest, _ = create(backend_bound=False)
    assert 'checkpoint_final' not in manifest
    request = E._worker_request_text(root / 'control' / 'branch.request', manifest, 'branch', manifest['branches'][0])
    assert 'native_restart_dir=' not in request


def test_checkpoint_capability_is_checked_before_any_staging(prepared_case, monkeypatch):
    template, _ = prepared_case
    monkeypatch.setattr(E, 'probe_backend', lambda command: {})
    output = template.parent / 'old-checkpoint-backend'
    with pytest.raises(E.BackendNotSupported, match='abacus_native_restart_v1'):
        E.prepare(template.parent / 'plan.json', template, output,
                  backend=[sys.executable], checkpoint_final=True)
    assert not output.exists()


@pytest.mark.parametrize('damage', ['missing-wfc', 'truncated', 'corrupt', 'wrong-step',
                                   'wrong-mpi', 'wrong-source', 'wrong-binary', 'physical-input',
                                   'missing-marker', 'unknown-marker-key', 'duplicate-marker-key', 'marker-crlf'])
def test_checkpoint_damage_and_identity_mismatch_fail_closed(parent_case, damage):
    root, manifest, state = parent_case
    receipt = state['branches'][0]['native_restart']
    directory = Path(receipt['directory'])
    expected = copy.deepcopy(receipt['identity'])
    wfc = next((directory / 'WFC').iterdir())
    marker = directory / 'response_restart.complete'
    if damage == 'missing-wfc':
        wfc.unlink()
    elif damage == 'truncated':
        wfc.write_bytes(b'short')
    elif damage == 'corrupt':
        payload = bytearray(wfc.read_bytes())
        payload[-1] ^= 1
        wfc.write_bytes(payload)
    elif damage == 'missing-marker':
        marker.unlink()
    elif damage in ('unknown-marker-key', 'duplicate-marker-key'):
        marker.write_text(marker.read_text() + ('bogus=x\n' if damage.startswith('unknown') else 'source_id=x\n'))
    elif damage == 'marker-crlf':
        marker.write_bytes(marker.read_bytes().replace(b'\n', b'\r\n'))
    else:
        key = {'wrong-step': 'electronic_step', 'wrong-mpi': 'mpi_ranks', 'wrong-source': 'source_id',
               'wrong-binary': 'binary_sha256', 'physical-input': 'physical_input_sha256'}[damage]
        expected[key] = 'different' if isinstance(expected[key], str) else expected[key] + 1
    with pytest.raises((CheckpointError, OSError)):
        validate_checkpoint(directory, expected, receipt)


def test_continuation_prepares_absolute_steps_and_preserves_all_physics(parent_case):
    root, parent, state = parent_case
    output = root.parent / 'continuation'
    manifest = prepare_continuation(root, output, .4)
    assert manifest['source_id'] == parent['source_id']
    assert E.explain(manifest)['scf_count'] == 0
    assert manifest['checkpoint_final'] is True
    assert not (output / 'producer' / 'INPUT').exists()
    for old, branch in zip(parent['branches'], manifest['branches']):
        assert branch['propagation_steps'] == old['propagation_steps'] * 2
        assert branch['continuation']['resume_step'] == old['propagation_steps']
        assert old['propagation_steps'] in branch['sampling']['electronic_steps']
        assert set(old['sampling']['electronic_steps']) <= set(branch['sampling']['electronic_steps'])
        request = E._worker_request_text(output / 'control' / 'x.request', manifest, 'branch', branch)
        fields = dict(line.split('=', 1) for line in request.splitlines())
        assert fields['resume_step'] == str(old['propagation_steps'])
        assert fields['resume_native_restart_dir'] == state['branches'][0 if old['timestep_fs'] == .05 else 1]['native_restart']['directory']
        assert fields['native_restart_dir'] != fields['resume_native_restart_dir']
        assert fields['propagation_steps'] == str(branch['propagation_steps'])
        values = E.read_input(output / branch['cwd'] / 'INPUT')
        assert values['init_wfc'] == 'file binary'
        assert values['md_restart'] == 'true'
        assert values['read_file_dir'] == branch['continuation']['native_restart']['directory']
        assert branch['continuation']['native_restart']['native_wfc_layout'][0]['k_cartesian'] == [.01, 0., 0.]


def test_selected_parent_continues_only_the_completed_branch(parent_case):
    root, parent, state = parent_case
    all_ids = [branch['id'] for branch in parent['branches']]
    selected = all_ids[-1]
    state['execution_selection'] = {
        'prepared_branch_ids': all_ids, 'selected_branch_ids': [selected],
        'omitted_branch_ids': all_ids[:-1], 'scope': 'explicit_subset_not_complete_prepared_plan'}
    state['branches'] = [row for row in state['branches'] if row['id'] == selected]
    E._json(root / 'control/execution.json', state)
    manifest = prepare_continuation(root, root.parent / 'single-continuation', .4)
    assert [branch['id'] for branch in manifest['branches']] == [selected]
    assert manifest['branches'][0]['continuation']['resume_step'] > 0
    assert manifest['execution_selection'] == state['execution_selection']


def test_continuation_rejects_past_samples_that_were_never_observed():
    old_options = sampling_options({'mode': 'segmented', 'initial_points': 1,
                                    'middle_points': 3, 'plateau_points': 1})
    parent = plan_sampling([.05, .1], 1., .5, old_options, 1e-9)[0]
    new_options = {**old_options, 'initial_points': 3}
    new = plan_sampling([.05, .1], 2., .5, new_options, 1e-9)[0]
    with pytest.raises(CheckpointError, match='unavailable parent observation'):
        _extend_schedule(new, parent, 20, .05)


@pytest.mark.parametrize('field', ['td_dt', 'td_erf_amp', 'td_scf_thr', 'ecutwfc', 'chg_extrap'])
def test_rehashed_continuation_physics_changes_are_refused_before_launch(parent_case, monkeypatch, field):
    root, _, _ = parent_case
    output = root.parent / 'child'
    manifest = prepare_continuation(root, output, .4)
    input_path = output / manifest['branches'][0]['cwd'] / 'INPUT'
    values = E.read_input(input_path)
    replacement = 'none' if field == 'chg_extrap' else str(float(values[field].split()[0]) * 2)
    input_path.write_text(E._input_text(input_path.read_text(), {field: replacement}))
    manifest['staged_files'][input_path.relative_to(output).as_posix()] = sha256(input_path)
    manifest['prepared_id'] = digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    E._json(output / 'prepared.json', manifest)
    monkeypatch.setattr(E, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(E, '_launch', lambda *args, **kwargs: pytest.fail('worker launched before validation'))
    with pytest.raises(E.ExecutionError, match='physical INPUT'):
        E.execute(output)
    assert not (output / 'control' / 'execute.lock').exists()


def _stub_execution(monkeypatch, child, manifest):
    roles = []
    counter = iter(range(1001, 1100))
    def launch(command, launcher, ranks, request, cwd, env, *, owner, role):
        roles.append(role)
        assert role == 'branch', 'continuation must not launch SCF or SHM cleanup'
        fields = dict(line.split('=', 1) for line in request.read_text().splitlines())
        branch = next(row for row in manifest['branches'] if row['id'] == fields['branch_id'])
        _, layout = write_native(child, manifest, branch, int(fields['resume_step']))
        expected = identity(manifest, branch, CAPABILITY, sha256(sys.executable),
                            E.read_input(cwd / 'INPUT'), layout)
        write_checkpoint(fields['native_restart_dir'], expected)
        return SimpleNamespace(pid=next(counter), poll=lambda: 0, returncode=0)
    allocation = SimpleNamespace(record={'id': 'synthetic-reservation'}, cpu_sets=[[0], [1]],
                                 memory_enforcement='synthetic-only',
                                 worker_environment=lambda env, *args: env, attach_session=lambda pid: None,
                                 release=lambda: None)
    monkeypatch.setattr(E, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(E, '_launch', launch)
    monkeypatch.setattr(E, 'require_group_exited', lambda process: None)
    monkeypatch.setattr(E, '_verify_worker_affinity', lambda *args, **kwargs: {'synthetic': True})
    monkeypatch.setattr(E, '_admit_resources', lambda *args, **kwargs: {'available_memory_bytes': 10**15})
    monkeypatch.setattr(E, '_reserve_startup_memory', lambda snapshot, *args: snapshot)
    monkeypatch.setattr(E, '_monitor_workers', lambda *args, **kwargs: None)
    monkeypatch.setattr(E.CpuReservation, 'acquire', lambda **kwargs: allocation)
    monkeypatch.setattr(E, 'cgroup_memory', lambda allocation: None)
    monkeypatch.setattr(E, 'ControllerSignals', lambda: SimpleNamespace(
        install=lambda: None, restore=lambda: None, begin_cleanup=lambda: None,
        registering_worker=nullcontext, received=[]))
    return roles


def test_two_continuations_skip_scf_and_preserve_complete_force_and_berry(parent_case, monkeypatch):
    root, parent, _ = parent_case
    current = root
    for count, duration in enumerate((.4, .6), 1):
        child = root.parent / ('continuation-' + str(count))
        manifest = prepare_continuation(current, child, duration)
        roles = _stub_execution(monkeypatch, child, manifest)
        state = E.execute(child)
        assert state['state'] == 'completed_unassessed', state['errors']
        assert roles == ['branch', 'branch']
        assert state['scf_count'] == 0 and state['snapshot_created'] is False
        assert state['cleanup'] == 'complete'
        assert not (child / 'control' / 'producer.request').exists()
        for branch, record in zip(manifest['branches'], state['branches']):
            bundle = load_bundle(child / record['observation_bundle'])
            assert bundle.metadata['native_endpoints']['electronic_step'] == list(range(branch['propagation_steps'] + 1))
            assert bundle.metadata['native_endpoints']['force_electronic_step'] == branch['sampling']['electronic_steps']
            assert bundle.metadata['native_berry']['electronic_step'] == branch['sampling']['electronic_steps']
            assert (child / record['native_segment_observations']).is_file()
            assert (child / record['native_segment_berry']).is_file()
            assert record['native_restart']['identity']['electronic_step'] == branch['propagation_steps']
            assert bundle.metadata['acceptance']['scientific_acceptance'] == 'unassessed'
        current = child
    assert (root / 'control' / 'execution.json').is_file()


def test_continuation_does_not_admit_workers_while_memory_observation_is_pending(parent_case, monkeypatch):
    root, _, _ = parent_case
    child = root.parent / 'memory-wait-continuation'
    manifest = prepare_continuation(root, child, .4)
    roles = _stub_execution(monkeypatch, child, manifest)
    checks = []

    def monitor(resources, allocation, state, wire_bytes, **kwargs):
        checks.append(len(roles))
        if len(checks) == 1:
            state['memory_monitor'] = {'pending_processes': {'synthetic-owned-process': {'pid': 123}}}
        else:
            assert roles == []  # No launch in the interval between observations.
            state['memory_monitor']['pending_processes'] = {}

    monkeypatch.setattr(E, '_monitor_workers', monitor)
    state = E.execute(child, poll_seconds=.01)
    assert checks == [0, 0]
    assert state['state'] == 'completed_unassessed', state['errors']
    assert roles == ['branch', 'branch']
    assert state['allocation']['released'] and state['cleanup'] == 'complete'


def test_continuation_failure_preserves_validated_sibling(parent_case, monkeypatch):
    from rt_response_solver import continuation_execution as C
    root, _, _ = parent_case
    child = root.parent / 'partial-continuation'
    manifest = prepare_continuation(root, child, .4)
    _stub_execution(monkeypatch, child, manifest)
    original = C._collect

    def collect(root, manifest, branch, state, record):
        if branch['id'] == manifest['branches'][0]['id']:
            raise CheckpointError('damaged continuation checkpoint fixture')
        original(root, manifest, branch, state, record)

    monkeypatch.setattr(C, '_collect', collect)
    state = E.execute(child)
    assert state['state'] == 'failed'
    assert [record['state'] for record in state['branches']] == ['failed', 'completed']
    record = state['branches'][1]
    assert (child / record['observation_bundle']).is_file()
    assert (child / record['native_restart']['directory']).is_dir()
    assert json.loads((child/'control/branch-results'/(record['id']+'.json')).read_text())['branch']['state']=='completed'
    assert not (child / 'analysis.json').exists()
    assert state['scf_count'] == 0 and state['cleanup'] == 'complete'


@pytest.mark.parametrize('kind', ['field', 'gap', 'berry'])
def test_duplicate_boundary_disagreement_is_not_hidden(parent_case, kind):
    root, parent, _ = parent_case
    child = root.parent / 'boundary-child'
    manifest = prepare_continuation(root, child, .4)
    branch = manifest['branches'][0]
    output, _ = write_native(child, manifest, branch, branch['continuation']['resume_step'])
    old = root / parent['branches'][0]['cwd'] / 'observations.tsv'
    if kind == 'berry':
        old_suffix = E.read_input(old.parent / 'INPUT')['suffix']
        suffix = E.read_input(output.parent / 'INPUT')['suffix']
        native = output.parent / ('OUT.' + suffix) / 'berry_pol.log'
        text = native.read_text()
        text = text.replace('P_xyz = ', 'P_xyz = 0.4 ', 1)
        native.write_text(text)
        with pytest.raises(CheckpointError):
            merge_berry_files(old.parent / ('OUT.' + old_suffix) / 'berry_pol.log', native,
                               child / 'invalid-berry.log', branch['continuation']['resume_step'],
                               manifest['material']['lattice_A'])
        return
    rows = output.read_text().splitlines()
    row = rows[1].split('\t')
    if kind == 'field':
        row[4] = str(float(row[4]) + 1e-5)
    else:
        row[0] = str(int(row[0]) + 1)
    rows[1] = '\t'.join(row)
    output.write_text('\n'.join(rows) + '\n')
    with pytest.raises(CheckpointError, match='boundary|complete absolute'):
        merge_endpoint_files(old, output, child / 'invalid-merge.tsv',
                              branch['continuation']['resume_step'], branch['propagation_steps'])


def test_checkpoint_generation_cannot_be_overwritten(parent_case):
    _, _, state = parent_case
    with pytest.raises(CheckpointError, match='already exists'):
        ensure_unused(state['branches'][0]['native_restart']['directory'])


@pytest.mark.parametrize('damage', ['text-wfc', 'wrong-kcoord', 'wrong-k-index', 'wrong-k-count',
                                   'unknown-file', 'field-step', 'field-gauge', 'field-missing'])
def test_native_restart_inventory_and_actual_k_header_are_frozen(parent_case, damage):
    root, _, state = parent_case
    receipt = state['branches'][0]['native_restart']
    directory = Path(receipt['directory'])
    wfc = next((directory / 'WFC').iterdir())
    if damage == 'text-wfc':
        wfc.rename(wfc.with_suffix('.txt'))
    elif damage in ('wrong-kcoord', 'wrong-k-index'):
        data = bytearray(wfc.read_bytes())
        if damage == 'wrong-kcoord':
            data[4:12] = struct.pack('<d', 99.)
        else:
            data[:4] = struct.pack('<i', 99)
        wfc.write_bytes(data)
    elif damage == 'wrong-k-count':
        wfc.unlink()
    elif damage == 'unknown-file':
        (directory / 'old-state.bin').write_bytes(b'unknown')
    elif damage == 'field-missing':
        (directory / 'Restart_td.txt').unlink()
    else:
        restart = directory / 'Restart_td.txt'
        rows = restart.read_text().splitlines()
        fields = rows[0].split()
        fields[0 if damage == 'field-step' else 2] = '99'
        rows[0] = ' '.join(fields)
        restart.write_text('\n'.join(rows) + '\n')
    with pytest.raises((CheckpointError, OSError)):
        validate_checkpoint(directory, receipt['identity'], receipt)


def test_native_rebuild_boundary_differences_are_visible_and_parent_is_canonical(parent_case):
    root, parent, _ = parent_case
    child = root.parent / 'native-rebuilt-boundary'
    manifest = prepare_continuation(root, child, .4)
    branch = manifest['branches'][0]
    start = branch['continuation']['resume_step']
    output, _ = write_native(child, manifest, branch, start)
    rows = output.read_text().splitlines()
    boundary = rows[1].split('\t')
    boundary[8] = '-0.999'
    boundary[-1] = str(float(boundary[-1]) + 1e-6)
    rows[1] = '\t'.join(boundary)
    output.write_text('\n'.join(rows) + '\n')
    old = root / parent['branches'][0]['cwd'] / 'observations.tsv'
    merged, info = merge_endpoint_files(old, output, child / 'joined.tsv', start, branch['propagation_steps'])
    assert info['parent_accepted_source_version'] != info['resumed_accepted_source_version']
    assert info['maximum_force_difference_eV_A'] == pytest.approx(1e-6)
    assert info['energy_difference_Ry'] == pytest.approx(.001)
    assert info['canonical_boundary'] == 'parent' and info['scientific_acceptance'] == 'unassessed'
    assert merged.read_text().splitlines()[start + 1] == old.read_text().splitlines()[start + 1]
    # The native counter resets to two at q+1 and is deliberately not renumbered.
    assert merged.read_text().splitlines()[start + 2].split('\t')[9] == '2'


@pytest.mark.parametrize('key,value', [('init_wfc', 'file txt'), ('md_restart', 'false'),
                                      ('read_file_dir', '/different/native/restart')])
def test_native_restore_control_changes_are_refused_before_worker(parent_case, monkeypatch, key, value):
    root, _, _ = parent_case
    child = root.parent / 'bad-native-controls'
    manifest = prepare_continuation(root, child, .4)
    path = child / manifest['branches'][0]['cwd'] / 'INPUT'
    path.write_text(E._input_text(path.read_text(), {key: value}))
    manifest['staged_files'][path.relative_to(child).as_posix()] = sha256(path)
    manifest['prepared_id'] = digest({name: item for name, item in manifest.items() if name != 'prepared_id'})
    E._json(child / 'prepared.json', manifest)
    monkeypatch.setattr(E, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(E, '_launch', lambda *args, **kwargs: pytest.fail('worker started'))
    with pytest.raises(E.ExecutionError, match='native binary WFC restart settings'):
        E.execute(child)
    assert not (child / 'control' / 'execute.lock').exists()


def test_execute_rejects_missing_checkpoint_capability_before_scf(parent_case, monkeypatch):
    root, _, _ = parent_case
    capability = {key: value for key, value in CAPABILITY.items() if key != 'checkpoint'}
    monkeypatch.setattr(E, 'probe_backend', lambda command: capability)
    monkeypatch.setattr(E, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(E, '_launch', lambda *args, **kwargs: pytest.fail('SCF started'))
    with pytest.raises(E.BackendNotSupported, match='abacus_native_restart_v1'):
        E.execute(root)
    assert not (root / 'control' / 'execute.lock').exists()


@pytest.mark.parametrize('damage', ['binary', 'mpi', 'resume-step', 'md-nstep', 'parent-output'])
def test_continuation_rechecks_all_dependencies_before_lock(parent_case, monkeypatch, damage):
    root, _, _ = parent_case
    child = root.parent / 'dependent-child'
    manifest = prepare_continuation(root, child, .4)
    branch = manifest['branches'][0]
    if damage == 'binary':
        original_sha = E.file_sha256
        monkeypatch.setattr(E, 'file_sha256', lambda path:
                            'different-binary' if Path(path).resolve() == Path(sys.executable).resolve()
                            else original_sha(path))
    elif damage == 'mpi':
        manifest['resources']['mpi_ranks'] = 2
    elif damage == 'resume-step':
        branch['continuation']['resume_step'] -= 1
    elif damage == 'md-nstep':
        input_path = child / branch['cwd'] / 'INPUT'
        input_path.write_text(E._input_text(input_path.read_text(), {'md_nstep': '99'}))
        manifest['staged_files'][input_path.relative_to(child).as_posix()] = sha256(input_path)
    else:
        raw = root / branch['cwd'] / 'observations.tsv'
        raw.write_text(raw.read_text() + '\n')
    manifest['prepared_id'] = digest({key: value for key, value in manifest.items() if key != 'prepared_id'})
    E._json(child / 'prepared.json', manifest)
    monkeypatch.setattr(E, 'require_execution_platform', lambda: None)
    monkeypatch.setattr(E, '_launch', lambda *args, **kwargs: pytest.fail('worker started before validation'))
    with pytest.raises((E.ExecutionError, CheckpointError)):
        E.execute(child)
    assert not (child / 'control' / 'execute.lock').exists()


def test_cli_exposes_explicit_continuation_without_launching(monkeypatch, capsys):
    monkeypatch.setattr(cli, 'prepare_continuation', lambda *args, **kwargs: {'duration': args[2]})
    cli.main(['prepare-continuation', 'parent', '--output-dir', 'child', '--duration-fs', '6.5'])
    assert json.loads(capsys.readouterr().out) == {'duration': 6.5}
