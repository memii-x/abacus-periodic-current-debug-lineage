"""Prepare isolated continuations and join verified native segments.

Scientific estimators are deliberately absent: these operations preserve raw
observations, absolute clocks and restart provenance without assuming a plateau.
"""
from __future__ import annotations

import copy
import csv
import math
from pathlib import Path
import shutil
import uuid

import numpy as np

from .checkpoint import (CheckpointError, identity, physical_input, require_capability,
                         sha256, validate_checkpoint)
from .material import digest
from .sampling import (MAX_NATIVE_STEP, MAX_SAMPLING_POINTS, plan_sampling,
                       sampling_options, validate_sampling_contract)
from .timesteps import validate_timesteps


def trajectory_contract(plan, duration):
    """Keep single-clock sweeps separate from two-clock extrapolation gates."""
    if 'trajectory_sweep' in plan:
        from .sweep import validate_sweep
        extended = {**plan, 'duration_fs': duration}
        return {**validate_sweep(extended), 'duration_fs': duration}
    return validate_timesteps(plan['timesteps_fs'], duration)


def continuation_sampling(parent, requested, contract):
    """Retain the force-only cadence used by explicit worker schedules."""
    raw = parent['sampling'] if requested is None else requested
    if isinstance(raw, dict) and raw.get('schedule_policy') == 'preserve_explicit':
        if raw != {'mode': 'segmented', 'schedule_policy': 'preserve_explicit'}:
            raise CheckpointError('explicit recovery sampling has unknown options')
        if requested is not None or len(contract['timesteps_fs']) != 1:
            raise CheckpointError('explicit saved schedules require unchanged single-clock recovery')
        dt = contract['timesteps_fs'][0]
        end = contract['propagation_steps'][0]
        schedules = []
        for branch in parent['branches']:
            if branch['timestep_fs'] != dt or branch['propagation_steps'] != end:
                raise CheckpointError('explicit saved sampling cannot extend the trajectory')
            schedule = branch.get('sampling')
            try:
                validate_sampling_contract(schedule, dt, end)
            except ValueError as error:
                raise CheckpointError(str(error)) from error
            schedules.append(schedule)
        if not schedules or any(schedule != schedules[0] for schedule in schedules[1:]):
            raise CheckpointError('single-clock recovery requires a shared explicit sampling schedule')
        return copy.deepcopy(raw), [copy.deepcopy(schedules[0])]
    cadence = {'force_interval_fs', 'current_interval_fs', 'berry_interval_fs'}
    if isinstance(raw, dict) and cadence.intersection(raw):
        if set(raw) != cadence | {'mode'} or raw['mode'] != 'segmented':
            raise CheckpointError('uniform force cadence has unknown or missing options')
        for key in cadence:
            if isinstance(raw[key], bool) or not math.isfinite(raw[key]) or raw[key] <= 0:
                raise CheckpointError('uniform force cadence must be positive and finite')
        schedules = []
        for dt, end in zip(contract['timesteps_fs'], contract['propagation_steps']):
            stride = round(raw['force_interval_fs'] / dt)
            if (stride < 1 or abs(stride * dt - raw['force_interval_fs']) > 1e-9
                    or raw['current_interval_fs'] != dt or raw['berry_interval_fs'] != dt):
                raise CheckpointError('uniform force schedule must retain the native dense J/P clock')
            steps = sorted(set(range(0, end + 1, stride)) | {end})
            if len(steps) < 3:
                raise CheckpointError('uniform force sampling requires at least three endpoints')
            cuts = [0, len(steps) // 3, 2 * len(steps) // 3, len(steps)]
            stages = {}
            for index, name in enumerate(('initial', 'middle', 'late')):
                subset = steps[cuts[index]:cuts[index + 1]]
                stages[name] = {'electronic_steps': subset, 'time_fs': [step * dt for step in subset],
                                'requested_points': len(subset), 'actual_points': len(subset)}
            schedules.append({'schema': 'abacus.rt-response.sampling.v1', 'mode': 'segmented',
                              'electronic_steps': steps, 'time_fs': [step * dt for step in steps],
                              'time_tolerance_fs': 1e-9,
                              'stages': stages,
                              'description': 'uniform force-only continuation; dense J/P',
                              'plateau_certified': False})
        return copy.deepcopy(raw), schedules
    options = sampling_options(raw)
    schedules = None
    if options['mode'] == 'segmented':
        schedules = plan_sampling(contract['timesteps_fs'], contract['duration_fs'],
                                  parent['branches'][0]['field_profile']['t0_fs'],
                                  options, contract['time_tolerance_fs'])
    return options, schedules


def _prepared(path):
    from .execution import ExecutionError, PREPARED_SCHEMA, _read_json, file_sha256
    path = Path(path).resolve()
    path = path / 'prepared.json' if path.is_dir() else path
    manifest = _read_json(path)
    if manifest.get('schema') != PREPARED_SCHEMA or manifest.get('prepared_id') != digest(
            {key: value for key, value in manifest.items() if key != 'prepared_id'}):
        raise ExecutionError('parent prepared manifest identity mismatch')
    root = path.parent
    for relative, expected in manifest['staged_files'].items():
        target = (root / relative).resolve()
        if not target.is_relative_to(root) or file_sha256(target) != expected:
            raise ExecutionError('parent staged physical input was changed: ' + relative)
    for asset in manifest['source_identity']['assets']:
        if file_sha256(asset['source']) != asset['sha256']:
            raise ExecutionError('parent canonical physical input asset changed')
    return path, manifest


def _parent(path):
    from .execution import ExecutionError, _read_json, _verify_native_layout, read_input
    path, manifest = _prepared(path)
    root = path.parent
    result_path = root / 'control' / 'execution.json'
    state = _read_json(result_path)
    if (state.get('state') != 'completed_unassessed' or state.get('cleanup') != 'complete'
            or state.get('prepared_id') != manifest['prepared_id']
            or state.get('source_id') != manifest['source_id']):
        raise ExecutionError('continuation requires a completed, cleaned parent execution')
    if not isinstance(state.get('capabilities'), dict):
        raise ExecutionError('parent execution has no backend capability identity')
    require_capability(state['capabilities'], True)
    if not state.get('binary_sha256'):
        raise ExecutionError('parent execution has no executable identity')
    if (manifest.get('capabilities') is not None and manifest['capabilities'] != state['capabilities']
            or manifest.get('backend_binary_sha256') is not None
            and manifest['backend_binary_sha256'] != state['binary_sha256']):
        raise ExecutionError('parent executable differs from its prepared identity')
    records = {row['id']: row for row in state.get('branches', [])}
    if set(records) != {branch['id'] for branch in manifest['branches']}:
        raise ExecutionError('parent execution branch inventory is incomplete')
    from .observations import load_bundle
    for branch in manifest['branches']:
        record = records[branch['id']]
        if record.get('state') != 'completed' or record.get('exit_code') != 0:
            raise ExecutionError('parent branch did not complete successfully: ' + branch['id'])
        for key in ('native_observations', 'native_layout_path', 'observation_bundle'):
            _verify_file(root, record, key)
        if 'epsilon' in manifest['plan']['targets']:
            _verify_file(root, record, 'native_berry')
        for key in ('native_segment_observations', 'native_segment_berry'):
            if key in record:
                _verify_file(root, record, key)
        for segment in record.get('native_counter_segments', []):
            if sha256(segment['native_path']) != segment['native_sha256']:
                raise ExecutionError('parent original native counter segment changed')
        layout = _verify_native_layout(root / record['native_layout_path'], manifest, branch, state)
        if (layout != record.get('native_layout')
                or digest(layout['native_map']) != record.get('native_map_sha256')):
            raise ExecutionError('parent native layout receipt does not match its evidence')
        bundle = load_bundle(root / record['observation_bundle'])
        if (bundle.metadata['native_endpoints']['electronic_step'] !=
                list(range(branch['propagation_steps'] + 1))):
            raise ExecutionError('parent observation interval is incomplete')
        accepted = bundle.metadata['identity']
        if (bundle.metadata['timestep_fs'] != branch['timestep_fs']
                or accepted['binary'] != state['binary_sha256']
                or accepted['source']['commit'] != state['capabilities']['source_commit']
                or accepted['branch']['id'] != branch['id']
                or accepted['field_profile'] != branch['field_profile']
                or accepted['physics'] != manifest['physics_id']
                or bundle.metadata.get('input_source_id') != manifest['source_id']):
            raise ExecutionError('parent observation bundle belongs to a different physical branch')
        receipt = record.get('native_restart')
        if not isinstance(receipt, dict):
            raise ExecutionError('parent branch has no complete native binary WFC restart')
        expected = identity(manifest, branch, state['capabilities'], state['binary_sha256'],
                            read_input(root / branch['cwd'] / 'INPUT'), record['native_layout'])
        validate_checkpoint(receipt.get('directory', ''), expected, receipt)
    return path, manifest, result_path, state, records


def _verify_file(root, record, key):
    from .execution import ExecutionError
    hash_key = ('native_layout_sha256' if key == 'native_layout_path' else key + '_sha256')
    relative = record.get(key)
    if not isinstance(relative, str):
        raise ExecutionError('parent is missing native evidence: ' + key)
    target = (root / relative).resolve()
    if (not target.is_relative_to(root) or not target.is_file()
            or sha256(target) != record.get(hash_key)):
        raise ExecutionError('parent native evidence changed: ' + key)


def _extend_schedule(schedule, parent, start, timestep):
    """Keep every old observation; never request a new unsaved past sample."""
    old_steps = set(parent['electronic_steps'])
    if any(step <= start and step not in old_steps for step in schedule['electronic_steps']):
        raise CheckpointError('continuation sampling requests an unavailable parent observation')
    result = copy.deepcopy(schedule)
    result['electronic_steps'] = sorted(old_steps | set(result['electronic_steps']) | {start})
    if len(result['electronic_steps']) > MAX_SAMPLING_POINTS:
        raise CheckpointError('continuation sampling exceeds the 4096-entry schedule limit')
    result['time_fs'] = [step * timestep for step in result['electronic_steps']]
    result['continuation_boundary_steps'] = sorted(set(parent.get('continuation_boundary_steps', [])) | {start})
    result['retained_parent_sample_steps'] = sorted(old_steps)
    validate_sampling_contract(result, timestep, result['electronic_steps'][-1])
    return result


def prepare_continuation(parent_prepared, output_dir, duration_fs, *, sampling=None,
                         timeout_seconds=None):
    """Stage a longer absolute trajectory using native binary WFC restarts.

    No backend process is started. INPUT physics, field, timestep and MPI layout
    remain frozen. Native initialization keys, end/output and sampling change.
    """
    from .execution import (ExecutionError, _branch_schedule, _input_text, _json,
                            read_input)
    path, parent, execution_path, state, records = _parent(parent_prepared)
    root = Path(output_dir).resolve()
    if root.exists():
        raise FileExistsError('continuation output directory already exists')
    contract = trajectory_contract(parent['plan'], duration_fs)
    if any(step >= MAX_NATIVE_STEP for step in contract['propagation_steps']):
        raise ExecutionError('continuation steps must fit the native signed 32-bit range')
    if contract['duration_fs'] <= parent['plan']['duration_fs']:
        raise ExecutionError('continuation must strictly extend the parent duration')
    options, schedules = continuation_sampling(parent, sampling, contract)
    if options['mode'] != parent['sampling']['mode']:
        raise ExecutionError('continuation cannot change dense versus segmented observation format')
    timeout = parent['timeout_seconds'] if timeout_seconds is None else timeout_seconds
    if type(timeout) is not int or timeout <= 0:
        raise ExecutionError('continuation timeout must be a positive integer')
    manifest = copy.deepcopy(parent)
    manifest.pop('prepared_id')
    manifest['run_id'] = uuid.uuid4().hex
    manifest['checkpoint_final'] = True
    manifest['continuation'] = {'schema': 'abacus.rt-response.continuation.v1',
                              'parent_prepared': str(path), 'parent_prepared_sha256': sha256(path),
                              'parent_execution': str(execution_path),
                              'parent_execution_sha256': sha256(execution_path),
                              'parent_prepared_id': parent['prepared_id'],
                              'initial_scf_repeated': False}
    manifest['plan']['duration_fs'] = contract['duration_fs']
    if 'trajectory_sweep' in manifest['plan']:
        manifest['plan']['timestep_contract'] = copy.deepcopy(contract)
    manifest['plan']['plan_id'] = digest({key: value for key, value in manifest['plan'].items() if key != 'plan_id'})
    manifest['plan_file_sha256'] = None
    manifest['timestep_contract'] = contract
    manifest['sampling'] = options
    manifest['timeout_seconds'] = timeout
    manifest['capabilities'] = state['capabilities']
    manifest['backend_command'] = state['backend_command']
    manifest['backend_binary_sha256'] = state['binary_sha256']
    manifest['producer'] = {**parent['producer'], 'skipped_for_continuation': True}
    manifest['physics_identity']['duration_fs'] = contract['duration_fs']
    manifest['physics_identity']['td_tend'] = max(contract['propagation_steps'])
    manifest['physics_id'] = digest(manifest['physics_identity'])
    manifest['runtime'] = {'state': 'prepared', 'processes_started': 0}
    manifest['acceptance'] = {'evidence_kind': 'prepared_only', 'scientific_acceptance': 'unassessed'}
    # Build and validate everything in memory before creating a new package.
    staged = []
    for branch in manifest['branches']:
        old = next(row for row in parent['branches'] if row['id'] == branch['id'])
        index = contract['timesteps_fs'].index(branch['timestep_fs'])
        end = contract['propagation_steps'][index]
        start = old['propagation_steps']
        if not 0 < start < end:
            raise ExecutionError('continuation requires 0 < resume_step < propagation_steps')
        branch['propagation_steps'] = end
        record = records[branch['id']]
        branch['continuation'] = {'resume_step': start, 'native_restart': record['native_restart'],
                                  'parent_native_record': copy.deepcopy(record),
                                  'parent_branch_cwd': str(path.parent / old['cwd'])}
        if schedules is not None:
            schedule = copy.deepcopy(schedules[index])
            if old['sampling'].get('berry_evaluation') is not None:
                schedule['berry_evaluation'] = old['sampling']['berry_evaluation']
            branch['sampling'] = _extend_schedule(schedule, old['sampling'], start, branch['timestep_fs'])
        source = path.parent / old['cwd']
        text = (source / 'INPUT').read_text(encoding='utf-8')
        updates = {'md_nstep': str(end + 1), 'td_tend': str(max(contract['propagation_steps'])),
                   'suffix': 'response_' + manifest['run_id'][:12] + '_' + branch['id'],
                   'init_wfc': 'file binary', 'md_restart': 'true',
                   'read_file_dir': record['native_restart']['directory']}
        staged.append((branch, source, _input_text(text, updates)))
    manifest['scheduling'] = _branch_schedule(manifest['branches'], manifest['plan'])
    root.mkdir(parents=True)
    (root / 'control').mkdir()
    files = []
    for branch, source, text in staged:
        cwd = root / branch['cwd']
        cwd.mkdir(parents=True)
        (cwd / 'INPUT').write_text(text, encoding='utf-8', newline='\n')
        files.append(cwd / 'INPUT')
        for name in ('STRU', 'KPT'):
            if (source / name).is_file():
                shutil.copyfile(source / name, cwd / name)
                files.append(cwd / name)
        if physical_input(read_input(cwd / 'INPUT')) != physical_input(read_input(source / 'INPUT')):
            raise ExecutionError('continuation changed a physical INPUT value')
    # The geometry entry remains available for existing offline analysis tools;
    # no producer INPUT or worker request is created.
    geometry_dir = root / parent['producer']['cwd']
    geometry_dir.mkdir(parents=True)
    geometry_source = path.parent / parent['branches'][0]['cwd'] / 'STRU'
    shutil.copyfile(geometry_source, geometry_dir / 'STRU')
    files.append(geometry_dir / 'STRU')
    manifest['staged_files'] = {file.relative_to(root).as_posix(): sha256(file) for file in files}
    manifest['prepared_id'] = digest(manifest)
    _json(root / 'prepared.json', manifest)
    return manifest


def validate_parent(root, manifest, capability, binary_sha256):
    """Repeat all parent/file checks immediately before any resume process."""
    from .execution import ExecutionError, read_input
    provenance = manifest['continuation']
    if provenance.get('kind') == 'periodic_checkpoint_recovery':
        from .recovery import validate_recovery_parent
        return validate_recovery_parent(root, manifest, capability, binary_sha256)
    for key in ('parent_prepared', 'parent_execution'):
        if sha256(provenance[key]) != provenance[key + '_sha256']:
            raise ExecutionError('continuation parent receipt changed: ' + key)
    path, parent, _, state, records = _parent(provenance['parent_prepared'])
    if (parent['prepared_id'] != provenance['parent_prepared_id']
            or manifest['source_id'] != parent['source_id']
            or manifest['snapshot_prefix'] != parent['snapshot_prefix']
            or manifest['resources']['mpi_ranks'] != parent['resources']['mpi_ranks']
            or binary_sha256 != state['binary_sha256'] or capability != state['capabilities']):
        raise ExecutionError('continuation executable, source or MPI identity differs from parent')
    root = Path(root)
    end_contract = trajectory_contract(manifest['plan'], manifest['plan']['duration_fs'])
    for branch in manifest['branches']:
        old = next((row for row in parent['branches'] if row['id'] == branch['id']), None)
        if old is None:
            raise ExecutionError('continuation changed the branch inventory')
        saved = branch['continuation']
        if (saved['resume_step'] != old['propagation_steps']
                or not 0 < saved['resume_step'] < branch['propagation_steps']
                or branch['timestep_fs'] != old['timestep_fs']
                or branch['field_profile'] != old['field_profile']
                or branch['kpoint_mode'] != old['kpoint_mode']
                or saved['native_restart'] != records[branch['id']]['native_restart']
                or saved['parent_native_record'] != records[branch['id']]):
            raise ExecutionError('continuation branch or checkpoint identity differs from parent')
        expected_end = end_contract['propagation_steps'][end_contract['timesteps_fs'].index(branch['timestep_fs'])]
        values = read_input(root / branch['cwd'] / 'INPUT')
        if (values.get('init_wfc') != 'file binary' or values.get('md_restart') != 'true'
                or Path(values.get('read_file_dir', '')).resolve() !=
                Path(saved['native_restart']['directory']).resolve()):
            raise ExecutionError('continuation must use its frozen native binary WFC restart settings')
        if (branch['propagation_steps'] != expected_end
                or values.get('md_nstep') != str(expected_end + 1)
                or values.get('td_tend') != str(max(end_contract['propagation_steps']))):
            raise ExecutionError('continuation absolute duration and INPUT end counts differ')
        if physical_input(read_input(root / branch['cwd'] / 'INPUT')) != physical_input(
                read_input(path.parent / old['cwd'] / 'INPUT')):
            raise ExecutionError('continuation changed a physical INPUT value')
    if {row['id'] for row in parent['branches']} != {row['id'] for row in manifest['branches']}:
        raise ExecutionError('continuation changed the branch inventory')
    return state


def _equal_numeric(left, right, label):
    if len(left) != len(right):
        raise CheckpointError('continuation boundary inventory differs: ' + label)
    for first, second in zip(left, right):
        if first == second:
            continue
        try:
            a, b = float(first), float(second)
        except ValueError as error:
            raise CheckpointError('continuation boundary differs: ' + label) from error
        if not math.isfinite(a) or not math.isfinite(b) or not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12):
            raise CheckpointError('continuation boundary differs: ' + label)


def merge_endpoint_files(parent_path, segment_path, output_path, resume_step, final_step):
    """Keep parent q; report rebuilt force/energy differences, preserve counters."""
    def read(path):
        with Path(path).open(encoding='utf-8', newline='') as stream:
            rows = list(csv.reader(stream, delimiter='\t'))
        if len(rows) < 2 or any(len(row) != len(rows[0]) for row in rows[1:]):
            raise CheckpointError('continuation endpoint segment is incomplete')
        return rows[0], rows[1:]
    header, parent = read(parent_path)
    other_header, segment = read(segment_path)
    if header != other_header or header[:2] != ['electronic_step', 'time_fs']:
        raise CheckpointError('continuation endpoint format changed')
    if ([int(row[0]) for row in parent] != list(range(resume_step + 1))
            or [int(row[0]) for row in segment] != list(range(resume_step, final_step + 1))):
        raise CheckpointError('continuation endpoint segments do not cover the complete absolute interval')
    if 'force_sampled' in header:
        index = header.index('force_sampled')
        if parent[-1][index] != '1' or segment[0][index] != '1':
            raise CheckpointError('continuation boundary force was not sampled in both segments')
    # Time, field and vector potential are the same physical endpoint. A native
    # fixed-psi density/H rebuild may change its force/energy and starts a fresh
    # accepted-source counter; those differences must remain visible.
    _equal_numeric(parent[-1][1:8], segment[0][1:8], 'field/clock/vector potential')
    force_start = 11 if 'force_sampled' in header else 10
    old_force = np.array([float(value) for value in parent[-1][force_start:]])
    new_force = np.array([float(value) for value in segment[0][force_start:]])
    old_energy, new_energy = float(parent[-1][8]), float(segment[0][8])
    counters = [int(row[9]) for row in segment]
    if (any(value <= 0 or value >= 2**64 for value in counters)
            or any(right <= left for left, right in zip(counters, counters[1:]))
            or not np.isfinite(old_force).all() or not np.isfinite(new_force).all()
            or not math.isfinite(old_energy) or not math.isfinite(new_energy)):
        raise CheckpointError('continuation rebuilt boundary/counter is nonfinite or invalid')
    diagnostics = {'electronic_step': resume_step, 'canonical_boundary': 'parent',
                   'native_rebuild': True, 'field_clock_vector_potential_verified': True,
                   'parent_accepted_source_version': int(parent[-1][9]),
                   'resumed_accepted_source_version': counters[0],
                   'source_versions_are_segment_local': True,
                   'parent_energy_Ry': old_energy, 'rebuilt_energy_Ry': new_energy,
                   'energy_difference_Ry': new_energy - old_energy,
                   'parent_force_eV_A': old_force.reshape(-1, 3).tolist(),
                   'rebuilt_force_eV_A': new_force.reshape(-1, 3).tolist(),
                   'force_difference_eV_A': (new_force - old_force).reshape(-1, 3).tolist(),
                   'maximum_force_difference_eV_A': float(np.max(np.abs(new_force - old_force))),
                   'force_energy_policy': 'report_only_no_material_tolerance_calibrated',
                   'scientific_acceptance': 'unassessed'}
    with Path(output_path).open('x', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(parent + segment[1:])
    return Path(output_path), diagnostics


def merge_berry_files(parent_path, segment_path, output_path, resume_step, lattice_A):
    """Keep parent raw-P at q and diagnose the duplicate rebuilt Berry sample."""
    from .observations import _DIRECTION, _MODULUS, _POLAR, _SAMPLE
    def read(path):
        blocks = []
        current = None
        for line in Path(path).read_text(encoding='utf-8').splitlines(keepends=True):
            sample = _SAMPLE.match(line)
            if sample:
                current = {'step': int(sample[1]), 'time': float(sample[2]),
                           'gdir': int(sample[3]), 'order': int(sample[4]), 'lines': [], 'quantum': {}}
                blocks.append(current)
                direction = None
            elif 'RT_BERRY_SAMPLE' in line:
                raise CheckpointError('malformed continuation Berry sample')
            if current is None:
                continue
            current['lines'].append(line)
            match = _DIRECTION.match(line)
            if match:
                direction = int(match[1])
            match = _MODULUS.match(line)
            if match:
                if direction is None or direction in current['quantum']:
                    raise CheckpointError('duplicate/unassigned continuation Berry quantum')
                current['quantum'][direction] = float(match[2])
            match = _POLAR.match(line)
            if match:
                if 'polarization' in current:
                    raise CheckpointError('duplicate continuation Berry polarization')
                current['polarization'] = [float(match[index]) for index in range(1, 4)]
        if not blocks or any('polarization' not in block or set(block['quantum']) != {1, 2, 3}
                             for block in blocks):
            raise CheckpointError('continuation Berry segment is incomplete')
        if any(b['step'] <= a['step'] for a, b in zip(blocks, blocks[1:])):
            raise CheckpointError('continuation Berry segment clock is not increasing')
        return blocks
    parent, segment = read(parent_path), read(segment_path)
    first, second = parent[-1], segment[0]
    if first['step'] != resume_step or second['step'] != resume_step:
        raise CheckpointError('continuation Berry boundary sample is missing')
    if (first['gdir'], first['order']) != (second['gdir'], second['order']):
        raise CheckpointError('continuation Berry branch settings changed')
    _equal_numeric([str(first['time']), *[str(first['quantum'][i]) for i in (1, 2, 3)]],
                   [str(second['time']), *[str(second['quantum'][i]) for i in (1, 2, 3)]],
                   'native Berry clock/quanta')
    lattice = np.asarray(lattice_A, dtype=float)
    if (lattice.shape != (3, 3) or not np.isfinite(lattice).all()
            or abs(np.linalg.det(lattice)) < 1e-10):
        raise CheckpointError('continuation Berry diagnostics require the original Cartesian lattice')
    quanta = lattice / np.linalg.norm(lattice, axis=1)[:, None] * np.array(
        [first['quantum'][i] for i in (1, 2, 3)])[:, None]
    delta = np.asarray(second['polarization']) - np.asarray(first['polarization'])
    fractional = delta @ np.linalg.inv(quanta)
    nearest = np.rint(fractional)
    residual = fractional - nearest
    if (not np.isfinite(delta).all() or np.any(np.abs(residual) >= .25)
            or np.any(np.abs(nearest) > 1)):
        raise CheckpointError('continuation rebuilt Berry boundary exceeds the quantum diagnostic guard')
    diagnostics = {'electronic_step': resume_step, 'canonical_boundary': 'parent',
                   'native_rebuild': True, 'parent_raw_P_C_m2': first['polarization'],
                   'rebuilt_raw_P_C_m2': second['polarization'],
                   'raw_difference_C_m2': delta.tolist(), 'fractional_difference': fractional.tolist(),
                   'integer_quantum_candidate': nearest.astype(int).tolist(),
                   'reduced_fractional_difference': residual.tolist(),
                   'maximum_fractional_step_guard': .25, 'scientific_acceptance': 'unassessed'}
    with Path(output_path).open('x', encoding='utf-8', newline='\n') as stream:
        for block in parent + segment[1:]:
            stream.write(''.join(block['lines']))
            if not block['lines'][-1].endswith('\n'):
                stream.write('\n')
    return Path(output_path), diagnostics
