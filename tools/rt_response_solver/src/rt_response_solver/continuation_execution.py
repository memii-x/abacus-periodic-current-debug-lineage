"""Bounded branch-only execution from standard ABACUS binary WFC restarts."""
from __future__ import annotations

import copy
from pathlib import Path
import time

from . import execution as E
from .checkpoint import ensure_unused
from .continuation import _verify_file, merge_berry_files, merge_endpoint_files, validate_parent


def _collect(root, manifest, branch, state, record):
    cwd = root / branch['cwd']
    output = cwd / 'observations.tsv'
    if not output.is_file() or output.stat().st_size == 0:
        raise E.ExecutionError('continuation returned without native segment observations')
    record['native_segment_observations'] = output.relative_to(root).as_posix()
    record['native_segment_observations_sha256'] = E.file_sha256(output)
    parent = branch['continuation']['parent_native_record']
    parent_root = Path(manifest['continuation']['parent_prepared']).parent
    _verify_file(parent_root, parent, 'native_observations')
    if 'epsilon' in manifest['plan']['targets']:
        _verify_file(parent_root, parent, 'native_berry')
    layout_path = output.with_name(output.name + '.layout.json')
    record['native_layout'] = E._verify_native_layout(layout_path, manifest, branch, state)
    record['native_layout_path'] = layout_path.relative_to(root).as_posix()
    record['native_layout_sha256'] = E.file_sha256(layout_path)
    record['native_map_sha256'] = E.digest(record['native_layout']['native_map'])
    if (record['native_map_sha256'] != parent['native_map_sha256']
            or record['native_layout']['branch_layout_id'] != parent['native_layout']['branch_layout_id']):
        raise E.ExecutionError('continuation restored a different native branch layout or k map')
    start = branch['continuation']['resume_step']
    merged, boundary = merge_endpoint_files(parent_root / parent['native_observations'], output,
                                            cwd / 'observations.merged.tsv', start, branch['propagation_steps'])
    record['continuation_boundary'] = boundary
    record['native_counter_segments'] = copy.deepcopy(parent.get('native_counter_segments', [
        {'first_step': 0, 'last_step': start, 'native_path': str(parent_root / parent['native_observations']),
         'native_sha256': parent['native_observations_sha256']}]))
    record['native_counter_segments'].append(
        {'first_step': start + 1, 'last_step': branch['propagation_steps'],
         'native_path': str(output), 'native_sha256': record['native_segment_observations_sha256']})
    record['native_observations'] = merged.relative_to(root).as_posix()
    record['native_observations_sha256'] = E.file_sha256(merged)
    berry = None
    if 'epsilon' in manifest['plan']['targets']:
        suffix = E.read_input(cwd / 'INPUT')['suffix']
        segment = cwd / ('OUT.' + suffix) / 'berry_pol.log'
        record['native_segment_berry'] = segment.relative_to(root).as_posix()
        record['native_segment_berry_sha256'] = E.file_sha256(segment)
        berry, berry_boundary = merge_berry_files(parent_root / parent['native_berry'], segment,
                                                  cwd / 'berry.merged.log', start,
                                                  manifest['material']['lattice_A'])
        record['continuation_boundary']['berry'] = berry_boundary
    corrected = output.with_name(output.name + '.native_corrected.tsv')
    if corrected.is_file():
        if corrected.stat().st_size == 0:
            raise E.ExecutionError('native corrected-force segment audit is empty')
        record['native_corrected_force_audit'] = corrected.relative_to(root).as_posix()
        record['native_corrected_force_audit_sha256'] = E.file_sha256(corrected)
    E._collect_observations(root, manifest, branch, state, record,
                            native_tsv=merged, native_berry=berry)
    E._record_checkpoint(root, manifest, branch, state, record)


def execute_continuation(root, manifest, *, backend=None, poll_seconds=0.05):
    """Resume branches only; this path never launches a producer or SHM cleanup."""
    resources = E.Resources(**manifest['resources'])
    resources.validate()
    command = E._command(backend if backend is not None else manifest.get('backend_command'))
    capability = E.probe_backend(command)
    E._require_checkpoint_capability(capability, True)
    if manifest.get('checkpoint_final') is not True:
        raise E.ExecutionError('every continuation must retain its final native binary WFC restart')
    binary_sha = E.file_sha256(command[0])
    parent_state = validate_parent(root, manifest, capability, binary_sha)
    if (capability != manifest.get('capabilities')
            or binary_sha != manifest.get('backend_binary_sha256')):
        raise E.BackendNotSupported('continuation executable or capabilities changed after preparation')
    E._require_sampling_capability(capability, any('sampling' in branch for branch in manifest['branches']))
    E._require_berry_sampling_capability(capability, [branch.get('sampling', {}) for branch in manifest['branches']])
    control = root / 'control'
    checkpoint_bytes = 0
    for branch in manifest['branches']:
        E._require_charge_prediction_capability(capability,
            E.read_input(root / branch['cwd'] / 'INPUT').get('chg_extrap', 'none'))
        E._worker_request_text(control / (branch['id'] + '.request'), manifest, 'branch', branch)
        ensure_unused(root / branch['cwd'] / 'native-restart')
        checkpoint_bytes = max(checkpoint_bytes,
                               sum(row['size_bytes'] for row in branch['continuation']['native_restart']['files']))
    pending = E._launch_queue(manifest)
    for name in ('ready.json', 'release', 'execution.json', 'execute.lock'):
        if (control / name).exists():
            raise E.ExecutionError('execution directory was already used; prepare a new isolated continuation')
    with (control / 'execute.lock').open('x', encoding='utf-8') as stream:
        stream.write(str(E.os.getpid()) + '\n')
    state = {'schema': 'abacus.rt-response.execution.v2', 'run_id': manifest['run_id'],
             'prepared_id': manifest['prepared_id'], 'source_id': manifest['source_id'],
             'snapshot_prefix': manifest['snapshot_prefix'], 'capabilities': capability,
             'backend_command': command, 'binary_sha256': binary_sha,
             'snapshot_layout': 'full_bz', 'kpoint_mode': manifest['kpoint_mode'],
             'snapshot': copy.deepcopy(parent_state['snapshot']),
             'snapshot_detached': True, 'snapshot_created': False,
             'native_rebuild': True, 'restart_storage': 'binary_wfc_and_Restart_td',
             'continuation': copy.deepcopy(manifest['continuation']),
             'scf_count': 0, 'native_k_reduction_status': 'not_observed',
             'memory_estimate': manifest['memory_estimate'], 'resource_checks': [],
             'state': 'starting', 'branches': [], 'cleanup': 'pending',
             'producer_allocation': {'released': True, 'not_allocated': True},
             'allocation': {'released': True, 'not_allocated': True},
             'scientific_acceptance': 'unassessed', 'errors': []}
    result_path = control / 'execution.json'
    E._json(result_path, state)
    active = []
    controls = E.ControllerSignals()
    owner = E.ProcessOwner(controls)
    allocation = None
    last_monitor = last_headroom = last_save = next_admission = 0.0
    started = time.monotonic()
    deadline = started + manifest['timeout_seconds']
    env = E._environment(resources.omp_threads)
    try:
        controls.install()
        admitted = E._admit_resources(resources, stage='snapshot_ready', wire_bytes=checkpoint_bytes)
        state['resource_checks'].append(admitted)
        with controls.registering_worker():
            allocation = E.CpuReservation.acquire(
                worker_cpus=resources.mpi_ranks * resources.omp_threads,
                resident_groups=resources.max_concurrent, cpu_budget=resources.cpu_budget,
                memory_budget_bytes=resources.memory_budget_bytes,
                available_memory_bytes=admitted['available_memory_bytes'])
            state['allocation'] = {'id': allocation.record['id'], 'cpu_sets': allocation.cpu_sets,
                                   'memory_enforcement': allocation.memory_enforcement, 'released': False,
                                   'registry_scope': 'response_controllers_on_this_host'}
        state['state'] = 'propagating'
        while pending or active:
            now = time.monotonic()
            if now >= deadline:
                raise E.ExecutionError('whole continuation batch deadline exceeded')
            if now - last_monitor >= 0.25:
                E._monitor_workers(resources, allocation, state, 0, headroom=now - last_headroom >= 2)
                last_monitor = now
                if now - last_headroom >= 2:
                    last_headroom = now
            while pending and len(active) < resources.max_concurrent and time.monotonic() >= next_admission:
                try:
                    admitted = E._admit_resources(resources, stage='before_branch', wire_bytes=checkpoint_bytes)
                    admitted = E._reserve_startup_memory(admitted, active, resources, checkpoint_bytes)
                except E.ResourcePressure as error:
                    if state['state'] != 'waiting_resources':
                        state['resource_checks'].append(error.resource_snapshot)
                    state['state'] = 'waiting_resources'
                    state['resource_wait_count'] = state.get('resource_wait_count', 0) + 1
                    state['last_resource_wait'] = error.resource_snapshot
                    next_admission = time.monotonic() + 1.0
                    break
                state['resource_checks'].append(admitted)
                state['state'] = 'propagating'
                branch = pending.pop(0)
                request = control / (branch['id'] + '.request')
                E._worker_request(request, manifest, 'branch', branch)
                used = {record['cpu_slot'] for _, _, record in active}
                slot = next(index for index in range(resources.max_concurrent) if index not in used)
                branch_env = allocation.worker_environment(env, slot, resources.mpi_ranks, resources.omp_threads)
                launched = time.monotonic()
                process = E._launch(command, manifest['launcher'], resources.mpi_ranks,
                                    request, root / branch['cwd'], branch_env, owner=owner, role='branch')
                allocation.attach_session(process.pid)
                record = {'id': branch['id'], 'cwd': branch['cwd'], 'pid': process.pid,
                          'cpu_slot': slot, 'allocated_cpus': allocation.cpu_sets[slot],
                          'state': 'running', 'timestep_fs': branch['timestep_fs'],
                          'launch_monotonic_seconds': launched,
                          'timing_includes_launcher_and_poll_overhead': True,
                          'kpoint_mode': branch['kpoint_mode'],
                          'propagation_steps': branch['propagation_steps'],
                          'resume_step': branch['continuation']['resume_step']}
                state['branches'].append(record)
                active.append((process, branch, record))
                E._json(result_path, state)
            finished = []
            for process, branch, record in active:
                code = process.poll()
                if code is None:
                    continue
                E.require_group_exited(process)
                record['exit_code'] = code
                record['elapsed_seconds'] = time.monotonic() - record['launch_monotonic_seconds']
                record['state'] = 'completed' if code == 0 else 'failed'
                finished.append((process, branch, record))
                if code != 0:
                    raise E.ExecutionError('continuation branch failed: ' + branch['id'])
                record['cpu_affinity'] = E._verify_worker_affinity(
                    root / branch['cwd'], branch['id'], record['allocated_cpus'], resources)
                _collect(root, manifest, branch, state, record)
            for completed in finished:
                active.remove(completed)
            if finished:
                next_admission = 0.0
            if finished or time.monotonic() - last_save >= 1:
                E._json(result_path, state)
                last_save = time.monotonic()
            if pending or active:
                time.sleep(poll_seconds)
        E._analysis_manifest(root, manifest, state)
        active_count = sum(row['native_layout']['reduction_active'] for row in state['branches'])
        state['native_layouts_verified'] = len(state['branches'])
        state['native_reduction_active_branch_count'] = active_count
        state['native_k_reduction_status'] = 'observed_and_verified' if active_count else 'verified_without_k_reduction'
        state['state'] = 'completed_unassessed'
    except BaseException as error:
        state['state'] = 'interrupted' if isinstance(error, KeyboardInterrupt) else 'failed'
        state['errors'].append(str(error))
        if hasattr(error, 'resource_snapshot'):
            state['resource_checks'].append(error.resource_snapshot)
    finally:
        controls.begin_cleanup()
        try:
            E._finish_owned_workers(root, manifest, state, owner, command, env, active, allocation)
        finally:
            try:
                if allocation is not None:
                    try:
                        if any(E.group_members(process.pid) for process in owner.processes()):
                            raise E.AllocationError('owned sessions remain alive; retaining the resource reservation')
                        state['memory_cgroup_final'] = E.cgroup_memory(allocation)
                        allocation.release()
                        state['allocation']['released'] = True
                    except (OSError, E.AllocationError) as error:
                        state['state'] = 'failed'
                        state['errors'].append(str(error))
            finally:
                controls.restore()
        if controls.received:
            state['controller_signals'] = list(controls.received)
        state['owned_sessions'] = owner.records()
        state['elapsed_seconds'] = time.monotonic() - started
        E._json(result_path, state)
    return state
