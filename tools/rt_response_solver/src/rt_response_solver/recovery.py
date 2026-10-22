"""Explicit recovery from a complete native checkpoint, never parent mutation."""
from __future__ import annotations

import copy
import csv
import io
import math
from pathlib import Path
import shutil
import uuid

from .checkpoint import CheckpointError, identity, read_marker, sha256, validate_checkpoint
from .continuation import (_prepared, _verify_file, continuation_sampling, physical_input,
                           trajectory_contract)
from .material import digest


def _table_prefix(path, stop):
    with Path(path).open(encoding='utf-8', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        header = next(reader)
        rows = []
        for step in range(stop + 1):
            row = next(reader, [])
            if len(row) != len(header) or int(row[0]) != step:
                raise CheckpointError('recovery requires complete dense observations through the saved step')
            if any(not math.isfinite(float(value)) for value in row if value):
                raise CheckpointError('recovery observations contain nonfinite values before the saved step')
            rows.append(row)
    if 'force_sampled' in header and rows[-1][header.index('force_sampled')] != '1':
        raise CheckpointError('select a checkpoint with an observed force boundary')
    result = io.StringIO(newline='')
    writer = csv.writer(result, delimiter='\t', lineterminator='\n')
    writer.writerows([header, *rows])
    return result.getvalue()


def _berry_prefix(path, stop):
    from .observations import _SAMPLE, _POLAR
    blocks, current = [], None
    for line in Path(path).read_text(encoding='utf-8').splitlines(keepends=True):
        match = _SAMPLE.match(line)
        if match:
            if int(match[1]) > stop:
                break
            current = [int(match[1]), [], False]
            blocks.append(current)
        if current is not None:
            current[1].append(line)
            current[2] = current[2] or bool(_POLAR.match(line))
    if not blocks or blocks[-1][0] != stop or any(not row[2] for row in blocks):
        raise CheckpointError('recovery Berry prefix is incomplete at the saved endpoint')
    if any(b[0] <= a[0] for a, b in zip(blocks, blocks[1:])):
        raise CheckpointError('recovery Berry clock is not strictly increasing')
    return ''.join(line for _, lines, _ in blocks for line in lines)


def _current_prefix(path, stop):
    rows = []
    with Path(path).open(encoding='utf-8') as stream:
        for step in range(stop + 1):
            row = next(stream, '').split()
            if len(row) != 4 or int(row[0]) != step + 1:
                raise CheckpointError('recovery current prefix has a gap before the saved endpoint')
            if any(not math.isfinite(float(value)) for value in row[1:]):
                raise CheckpointError('recovery current prefix contains nonfinite values')
            rows.append(' '.join(row) + '\n')
    return ''.join(rows)


def merge_current_prefix(parent, segment, output, start, end):
    """Keep native currents unchanged and report the duplicate joining value."""
    first = [line.split() for line in Path(parent).read_text().splitlines()]
    second = [line.split() for line in Path(segment).read_text().splitlines()]
    if (any(len(row) != 4 for row in first + second)
            or [int(row[0]) for row in first] != list(range(1, start + 2))
            or [int(row[0]) for row in second] != list(range(start + 1, end + 2))
            or not all(math.isfinite(float(value)) for row in first + second for value in row[1:])):
        raise CheckpointError('recovery current segments do not cover the complete absolute interval')
    difference = [float(b) - float(a) for a, b in zip(first[-1][1:], second[0][1:])]
    with Path(output).open('x', encoding='utf-8', newline='\n') as stream:
        stream.writelines(' '.join(row) + '\n' for row in first + second[1:])
    return {'electronic_step': start, 'difference_native_current': difference,
            'canonical_boundary': 'parent', 'amplitude_correction_applied': False}


def prepare_recovery(parent_prepared, output_dir, branch_id, checkpoint_dir, *,
                     parent_stopped, duration_fs=None):
    """Operator-confirmed stopped parent; frozen prefix plus branch-only restore.

    The stopped-parent attestation is explicit because a new scheduler node
    cannot safely interpret PIDs from the old host. No PID is killed here.
    """
    from . import execution as E
    if parent_stopped is not True:
        raise CheckpointError('explicitly confirm the parent workers have stopped before recovery')
    path, parent = _prepared(parent_prepared)
    root = Path(output_dir).resolve()
    if root.exists():
        raise FileExistsError('recovery output must be a fresh directory')
    if 'continuation' in parent:
        raise CheckpointError('recovery of an interrupted continuation requires its merged parent prefix')
    old = next((b for b in parent['branches'] if b['id'] == branch_id), None)
    if old is None:
        raise CheckpointError('recovery branch is absent from the original prepared inventory')
    state_path = path.parent / 'control/execution.json'
    state = E._read_json(state_path)
    if state.get('prepared_id') != parent['prepared_id'] or state.get('source_id') != parent['source_id']:
        raise CheckpointError('recovery parent execution has a different prepared identity')
    capability = state.get('capabilities')
    E._require_checkpoint_capability(capability, True)
    if (capability != parent.get('capabilities')
            or state.get('binary_sha256') != parent.get('backend_binary_sha256')):
        raise CheckpointError('recovery backend identity differs from the prepared run')
    source = path.parent / old['cwd']
    layout_path = source / 'observations.tsv.layout.json'
    layout = E._verify_native_layout(layout_path, parent, old, state)
    marker = read_marker(Path(checkpoint_dir) / 'response_restart.complete')
    stop = marker['electronic_step']
    duration = parent['plan']['duration_fs'] if duration_fs is None else duration_fs
    contract = trajectory_contract(parent['plan'], duration)
    end = contract['propagation_steps'][contract['timesteps_fs'].index(old['timestep_fs'])]
    if not 0 < stop < end or stop > old['propagation_steps']:
        raise CheckpointError('recovery checkpoint must precede the requested absolute end')
    saved_branch = {**old, 'propagation_steps': stop}
    expected = identity(parent, saved_branch, capability, state['binary_sha256'],
                        E.read_input(source / 'INPUT'), layout)
    checkpoint = validate_checkpoint(Path(checkpoint_dir).resolve(), expected)
    prefix = {'observations.tsv': _table_prefix(source / 'observations.tsv', stop),
              'native-layout.json': layout_path.read_text(encoding='utf-8')}
    suffix = E.read_input(source / 'INPUT')['suffix']
    if 'epsilon' in parent['plan']['targets']:
        prefix['berry.log'] = _berry_prefix(source / ('OUT.' + suffix) / 'berry_pol.log', stop)
    current = source / ('OUT.' + suffix) / 'current_tot.txt'
    if current.exists():
        prefix['current_tot.txt'] = _current_prefix(current, stop)
    options, schedules = continuation_sampling(parent, None, contract)
    manifest = copy.deepcopy(parent)
    manifest.pop('prepared_id')
    manifest['run_id'] = uuid.uuid4().hex
    manifest['checkpoint_final'] = True
    manifest['producer'] = {**parent['producer'], 'skipped_for_continuation': True}
    manifest['plan']['duration_fs'] = duration
    if 'trajectory_sweep' in manifest['plan']:
        name = old['sweep_case']
        manifest['plan']['chosen']['fields'] = [name]
        manifest['plan']['trajectory_sweep']['cases'] = [
            row for row in manifest['plan']['trajectory_sweep']['cases'] if row['name'] == name]
        manifest['plan']['direction_candidates'] = [
            row for row in manifest['plan']['direction_candidates'] if row['name'] == name]
        manifest['plan']['timestep_contract'] = contract
    else:
        raise CheckpointError('periodic recovery currently selects one explicit single-clock sweep branch')
    manifest['plan']['plan_id'] = digest({k:v for k,v in manifest['plan'].items() if k != 'plan_id'})
    manifest['plan_file_sha256'] = None
    manifest['timestep_contract'] = contract
    manifest['sampling'] = options
    manifest['physics_identity']['duration_fs'] = duration
    manifest['physics_identity']['td_tend'] = max(contract['propagation_steps'])
    manifest['physics_id'] = digest(manifest['physics_identity'])
    branch = copy.deepcopy(old)
    branch['propagation_steps'] = end
    if schedules is not None:
        index = contract['timesteps_fs'].index(branch['timestep_fs'])
        branch['sampling'] = schedules[index]
        if stop not in branch['sampling']['electronic_steps']:
            raise CheckpointError('saved endpoint must remain in the explicit force schedule')
    manifest['branches'] = [branch]
    manifest['scheduling'] = E._branch_schedule([branch], manifest['plan'])
    manifest['runtime'] = {'state': 'prepared', 'processes_started': 0}
    manifest['acceptance'] = {'evidence_kind': 'recovery_prepared_only', 'scientific_acceptance': 'unassessed'}
    provenance = {'schema': 'abacus.rt-response.continuation.v1', 'kind': 'periodic_checkpoint_recovery',
                  'parent_prepared': str(path), 'parent_prepared_sha256': sha256(path),
                  'parent_prepared_id': parent['prepared_id'], 'parent_execution': str(state_path),
                  'parent_execution_sha256': sha256(state_path), 'parent_workers_stopped_confirmed': True,
                  'parent_recorded_state': state.get('state'), 'initial_scf_repeated': False,
                  'parent_evidence_root': str(root / 'recovery-prefix')}
    manifest['continuation'] = provenance
    root.mkdir(parents=True)
    (root / 'control').mkdir()
    frozen = root / 'recovery-prefix'
    frozen.mkdir()
    for name, text in prefix.items():
        (frozen / name).write_text(text, encoding='utf-8', newline='\n')
    # Keep a local INPUT beside layout evidence for the same native-map validator.
    shutil.copyfile(source / 'INPUT', frozen / 'INPUT')
    record = {'id': branch_id, 'state': 'recovery_prefix_only_not_completed',
              'native_layout': layout, 'native_map_sha256': digest(layout['native_map']),
              'native_layout_path': 'native-layout.json', 'native_layout_sha256': sha256(frozen / 'native-layout.json'),
              'native_observations': 'observations.tsv', 'native_observations_sha256': sha256(frozen / 'observations.tsv')}
    if 'berry.log' in prefix:
        record.update(native_berry='berry.log', native_berry_sha256=sha256(frozen / 'berry.log'))
    if 'current_tot.txt' in prefix:
        record.update(native_current='current_tot.txt', native_current_sha256=sha256(frozen / 'current_tot.txt'))
    branch['continuation'] = {'resume_step': stop, 'native_restart': checkpoint,
                              'parent_native_record': record, 'parent_branch_cwd': str(source)}
    cwd = root / branch['cwd']
    cwd.mkdir(parents=True)
    text = E._input_text((source / 'INPUT').read_text(encoding='utf-8'), {
        'md_nstep': str(end + 1), 'td_tend': str(max(contract['propagation_steps'])),
        'suffix': 'response_' + manifest['run_id'][:12] + '_' + branch_id,
        'init_wfc': 'file binary', 'md_restart': 'true', 'read_file_dir': checkpoint['directory']})
    (cwd / 'INPUT').write_text(text, encoding='utf-8', newline='\n')
    for name in ('STRU', 'KPT'):
        if (source / name).is_file():
            shutil.copyfile(source / name, cwd / name)
    producer = root / parent['producer']['cwd']
    producer.mkdir(parents=True)
    shutil.copyfile(source / 'STRU', producer / 'STRU')
    manifest['staged_files'] = {p.relative_to(root).as_posix(): sha256(p)
                                for p in [*cwd.iterdir(), *frozen.iterdir(), producer / 'STRU'] if p.is_file()}
    manifest['prepared_id'] = digest(manifest)
    E._json(root / 'prepared.json', manifest)
    return manifest


def validate_recovery_parent(root, manifest, capability, binary_sha256):
    from . import execution as E
    provenance = manifest['continuation']
    for key in ('parent_prepared', 'parent_execution'):
        if sha256(provenance[key]) != provenance[key + '_sha256']:
            raise CheckpointError('recovery parent receipt changed: ' + key)
    path, parent = _prepared(provenance['parent_prepared'])
    state = E._read_json(provenance['parent_execution'])
    if (provenance.get('parent_workers_stopped_confirmed') is not True
            or state['prepared_id'] != parent['prepared_id']
            or state['capabilities'] != capability or state['binary_sha256'] != binary_sha256
            or manifest['capabilities'] != capability or manifest['backend_binary_sha256'] != binary_sha256
            or manifest['source_id'] != parent['source_id']
            or manifest['resources']['mpi_ranks'] != parent['resources']['mpi_ranks']):
        raise CheckpointError('recovery source, backend or MPI identity changed')
    if len(manifest['branches']) != 1:
        raise CheckpointError('recovery must select exactly one original branch')
    branch = manifest['branches'][0]
    old = next(b for b in parent['branches'] if b['id'] == branch['id'])
    saved = branch['continuation']
    contract = trajectory_contract(manifest['plan'], manifest['plan']['duration_fs'])
    expected_end = contract['propagation_steps'][contract['timesteps_fs'].index(old['timestep_fs'])]
    if (branch['timestep_fs'] != old['timestep_fs'] or branch['field_profile'] != old['field_profile']
            or branch['kpoint_mode'] != old['kpoint_mode'] or branch['propagation_steps'] != expected_end
            or saved['resume_step'] != saved['native_restart']['identity']['electronic_step']
            or not 0 < saved['resume_step'] < expected_end):
        raise CheckpointError('recovery branch field, clock or saved step changed')
    values = E.read_input(Path(root) / branch['cwd'] / 'INPUT')
    if (physical_input(values) != physical_input(E.read_input(path.parent / old['cwd'] / 'INPUT'))
            or values.get('init_wfc') != 'file binary' or values.get('md_restart') != 'true'
            or Path(values.get('read_file_dir', '')).resolve() != Path(saved['native_restart']['directory']).resolve()
            or values.get('md_nstep') != str(expected_end + 1)
            or values.get('td_tend') != str(max(contract['propagation_steps']))):
        raise CheckpointError('recovery physical INPUT or restart settings changed')
    frozen = Path(provenance['parent_evidence_root']).resolve()
    if frozen != (Path(root).resolve() / 'recovery-prefix'):
        raise CheckpointError('recovery evidence must stay in its fresh output package')
    record = saved['parent_native_record']
    for key in ('native_observations', 'native_layout_path', 'native_berry', 'native_current'):
        if key in record:
            _verify_file(frozen, record, key)
    layout = E._verify_native_layout(path.parent / old['cwd'] / 'observations.tsv.layout.json', parent, old, state)
    if layout != record['native_layout'] or digest(layout['native_map']) != record['native_map_sha256']:
        raise CheckpointError('recovery original representative k map changed')
    expected = identity(parent, {**old, 'propagation_steps': saved['resume_step']}, capability, binary_sha256,
                        E.read_input(path.parent / old['cwd'] / 'INPUT'), layout)
    validate_checkpoint(saved['native_restart']['directory'], expected, saved['native_restart'])
    return state
