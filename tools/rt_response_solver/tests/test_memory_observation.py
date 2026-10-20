"""Memory-observation lifecycle tests use tiny processes and no electronic work."""
import errno
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from rt_response_solver import execution as E, runtime_resources as R
from test_execution import prepared_case

pytestmark = pytest.mark.skipif(not sys.platform.startswith('linux'), reason='requires owned /proc sessions')


def _pending(pid=123, generation='original'):
    return {'pid': pid, 'generation': generation, 'reason': 'rss_unavailable_pending_exit_confirmation',
            'error': 'VmRSS absent', 'diagnostics': {'status': 'State:\tt (tracing stop)\n'}}


def _sample(pending, measured=17):
    return {'process_bytes': measured, 'accounted_bytes': measured, 'source_snapshot_bytes': 0,
            'processes': {'124': measured}, 'method': 'rss_fallback',
            'pending_processes': pending, 'measurement_complete': not pending, 'strict_peak_bound': False}


def test_same_generation_without_rss_is_not_reported_as_a_zero_measurement(monkeypatch):
    monkeypatch.setattr(R, '_session_pids', lambda session: [123])

    def pending(pid, **kwargs):
        raise R.MemoryObservationPending(pid, 'original', 'VmRSS absent')

    monkeypatch.setattr(R, '_sample_process_memory', pending)
    sample = R.sample_session_memory([100], snapshot_bytes=4096)
    assert sample['measurement_complete'] is False
    assert sample['pending_processes'][0]['pid'] == 123
    assert sample['processes'] == {} and sample['method'] == 'pending'
    assert sample['accounted_bytes'] == 4096  # Known subtotal, explicitly incomplete.


def test_pending_is_tracked_across_polls_and_expires_fail_closed(monkeypatch):
    clock = [100.0]
    monkeypatch.setattr(E.time, 'monotonic', lambda: clock[0])
    monitor = {}
    E._track_pending_memory(monitor, _sample([_pending()]))
    clock[0] += .5  # Longer than the old 20 ms retry.
    E._track_pending_memory(monitor, _sample([_pending()]))
    assert monitor['pending_processes']['123:original']['unknown_seconds'] == .5
    clock[0] += E.MEMORY_OBSERVATION_GRACE_SECONDS
    with pytest.raises(R.AllocationError, match='lifecycle grace') as caught:
        E._track_pending_memory(monitor, _sample([_pending()]))
    assert caught.value.resource_snapshot['pending_processes'][0]['diagnostics']['status']


def test_unknown_memory_clears_only_after_a_complete_observation(monkeypatch):
    monitor = {}
    E._track_pending_memory(monitor, _sample([_pending()]))
    assert monitor['measurement_complete'] is False
    E._track_pending_memory(monitor, _sample([]))
    assert monitor['measurement_complete'] is True and monitor['pending_processes'] == {}
    assert monitor['pending_sample_count'] == 1
    assert monitor['last_pending_processes'][0]['generation'] == 'original'


def test_reused_pid_does_not_inherit_the_previous_generation_grace(monkeypatch):
    clock = [100.0]
    monkeypatch.setattr(E.time, 'monotonic', lambda: clock[0])
    monitor = {}
    E._track_pending_memory(monitor, _sample([_pending()]))
    clock[0] += E.MEMORY_OBSERVATION_GRACE_SECONDS + 1
    E._track_pending_memory(monitor, _sample([_pending(generation='replacement')]))
    assert list(monitor['pending_processes']) == ['123:replacement']
    assert monitor['pending_processes']['123:replacement']['unknown_seconds'] == 0


@pytest.mark.parametrize('cause', ['budget', 'oom'])
def test_pending_observation_never_masks_budget_or_kernel_oom(monkeypatch, cause):
    monkeypatch.setattr(E, 'sample_session_memory', lambda *args, **kwargs: _sample([_pending()], measured=1025))
    monkeypatch.setattr(E, 'cgroup_memory', lambda allocation:
                        {'events': {'oom_kill': '1'}} if cause == 'oom' else None)
    resources = E.Resources(memory_budget_bytes=1024 if cause == 'budget' else 2048)
    with pytest.raises(E.ExecutionError, match='memory exceeded|OOM kill'):
        E._monitor_workers(resources, SimpleNamespace(record={'sessions': [100]}), {}, 0)


def test_unknown_startup_measurement_blocks_next_worker_without_claiming_headroom(monkeypatch):
    monkeypatch.setattr(E, 'sample_session_memory', lambda *args, **kwargs: _sample([_pending()]))
    snapshot = {'available_memory_bytes': 10**15, 'required_available_memory_bytes': 1}
    with pytest.raises(E.ResourcePressure, match='no new worker') as caught:
        E._reserve_startup_memory(snapshot, [(SimpleNamespace(pid=100), {}, {})], E.Resources(), 0)
    assert caught.value.resource_snapshot['admitted'] is False
    assert caught.value.resource_snapshot['memory_observation_pending'][0]['pid'] == 123


@pytest.mark.parametrize('fault', [PermissionError(errno.EACCES, 'access denied'),
                                  OSError(errno.EIO, 'proc I/O fault')])
def test_real_io_failure_is_not_reclassified_as_pending(monkeypatch, fault):
    monkeypatch.setattr(R, '_process_start', lambda pid: 'same-worker')
    original = Path.read_text

    def fail(path, *args, **kwargs):
        if path.name in ('smaps_rollup', 'status'):
            raise fault
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', fail)
    with pytest.raises(R.AllocationError) as caught:
        R._sample_process_memory(123)
    assert not isinstance(caught.value, R.MemoryObservationPending)


@pytest.mark.parametrize('fault', [PermissionError(errno.EACCES, 'smaps denied'),
                                  OSError(errno.EIO, 'smaps I/O fault')])
@pytest.mark.parametrize('fallback_rss', [True, False])
def test_primary_proc_error_is_not_hidden_by_a_readable_rssless_status(monkeypatch, fault, fallback_rss):
    monkeypatch.setattr(R, '_process_start', lambda pid: 'same-worker')
    original = Path.read_text

    def read(path, *args, **kwargs):
        if path.name == 'smaps_rollup':
            raise fault
        if path.name == 'status':
            return 'VmRSS:\t42 kB\n' if fallback_rss else 'Name:\tstill-live-worker\n'
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', read)
    if fallback_rss:
        assert R._sample_process_memory(123) == (42 * 1024, 'rss_fallback')
    else:
        with pytest.raises(R.AllocationError) as caught:
            R._sample_process_memory(123)
        assert not isinstance(caught.value, R.MemoryObservationPending)
        assert caught.value.resource_snapshot['primary_error'] == str(fault)


def _four_branch_plan(template):
    path = template.parent / 'plan.json'
    plan = json.loads(path.read_text())
    candidate = json.loads(json.dumps(plan['direction_candidates'][0]))
    candidate.update(name='xy', unit_cartesian_direction=[0.6, 0.8, 0])
    plan['direction_candidates'].append(candidate)
    plan['chosen']['fields'].append('xy')
    plan['plan_id'] = E.digest({key: value for key, value in plan.items() if key != 'plan_id'})
    path.write_text(json.dumps(plan))


def test_delayed_real_worker_exit_keeps_sibling_and_waits_to_admit_pending_work(prepared_case, monkeypatch):
    """Inject RSS loss during a real delayed exit; not a claimed kernel reproducer."""
    template, create = prepared_case
    _four_branch_plan(template)
    worker = template.parent / 'mock_worker.py'
    text = worker.read_text()
    # Both fine branches start together. The second finishes while the first
    # has emitted outputs but its actual session is still alive for .8 seconds.
    text += "\nif role == 'branch' and request['branch_id'] == 'd00_field_subgroup_h00':\n"
    text += "    pathlib.Path('exit-tail').write_text(str(os.getpid()))\n    time.sleep(.8)\n"
    text = text.replace('time.sleep(0.15)', "time.sleep(.15 if request['branch_id'].startswith('d00') else .4)")
    worker.write_text(text)
    root, manifest, command = create()
    original_read = Path.read_text
    tail = root / 'branches/d00_field_subgroup_h00/exit-tail'
    unknown_reads = []

    def transient_missing_rss(path, *args, **kwargs):
        if path.name in ('smaps_rollup', 'status') and tail.exists():
            pid = original_read(tail).strip()
            if path.parent == Path('/proc', pid):
                unknown_reads.append(path.name)
                if path.name == 'smaps_rollup':
                    raise ProcessLookupError('injected exit-tail loss of proc memory')
                return 'Name:\tprocess-only-exit-tail\nState:\tS (sleeping)\n'
        return original_read(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', transient_missing_rss)
    # Use the actual process sampler in this test, with a realistic envelope.
    monkeypatch.setattr(E, 'sample_session_memory', R.sample_session_memory)
    saved = E._monitor_workers
    waiting_seen = []

    def monitor(resources, allocation, state, wire_bytes, **kwargs):
        # The fixture's fictional byte limit only tests queue mechanics.
        original_budget = resources.memory_budget_bytes
        resources = E.Resources(**{**vars(resources), 'memory_budget_bytes': 1024**3})
        saved(resources, allocation, state, wire_bytes, **kwargs)
        if state['memory_monitor']['pending_processes']:
            waiting_seen.append([record['id'] for record in state['branches']])
            assert len(state['branches']) == 2  # No second wave before measured exit.
            assert not state['allocation']['released']
        assert original_budget == 1024

    monkeypatch.setattr(E, '_monitor_workers', monitor)
    result = E.execute(root, backend=command)
    assert unknown_reads and waiting_seen
    assert result['state'] == 'completed_unassessed', result['errors']
    assert len(result['branches']) == len(manifest['branches']) == 4
    assert all(record['state'] == 'completed' and record['exit_code'] == 0 for record in result['branches'])
    assert result['not_started_branch_ids'] == []
    assert result['cleanup'] == 'complete' and result['allocation']['released']
    assert result['memory_monitor']['pending_sample_count'] >= 1
    assert result['memory_monitor']['pending_processes'] == {}


def test_persistent_unknown_live_worker_fails_bounded_and_cleans_without_launching_pending_work(
        prepared_case, monkeypatch):
    template, create = prepared_case
    _four_branch_plan(template)
    root, manifest, command = create('hang-branch')
    monkeypatch.setattr(E, 'MEMORY_OBSERVATION_GRACE_SECONDS', .15)

    def sample(*args, **kwargs):
        # Real owned workers stay alive; inject an indefinitely missing metric.
        files = list((root / 'control').glob('d*.pid'))
        rows = [_pending(int(path.read_text()), 'synthetic-generation') for path in files]
        return _sample(rows, measured=0)

    monkeypatch.setattr(E, 'sample_session_memory', sample)
    result = E.execute(root, backend=command)
    assert result['state'] == 'failed'
    assert any('lifecycle grace' in error for error in result['errors'])
    assert len(result['branches']) == 2 and len(result['not_started_branch_ids']) == 2
    assert all(record['state'] == 'terminated' for record in result['branches'])
    diagnostic = next(row for row in result['resource_checks'] if row['stage'] == 'worker_memory_observation')
    assert diagnostic['measurement_complete'] is False and diagnostic['pending_processes'][0]['diagnostics']
    assert result['cleanup'] == 'complete' and result['allocation']['released']
    assert result['elapsed_seconds'] < 5
    assert not (root / 'analysis.json').exists()
    from rt_response_solver.process_control import group_members
    assert all(not group_members(row['session_id']) for row in result['owned_sessions'])


@pytest.fixture
def pthread_exit_worker(tmp_path):
    compiler = shutil.which('gcc') or shutil.which('cc')
    if compiler is None:
        pytest.skip('requires a local C compiler for the real pthread_exit regression')
    source = tmp_path / 'pthread_exit_worker.c'
    source.write_text('''#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
static void* worker(void* opaque) {
    volatile char* memory = malloc(64 * 1024 * 1024);
    if (!memory) _exit(7);
    for (int offset = 0; offset < 64 * 1024 * 1024; offset += 4096) memory[offset] = 1;
    puts("READY"); fflush(stdout);
    while (access((const char*)opaque, F_OK) != 0) usleep(1000);
    free((void*)memory);
    return NULL;
}
int main(int argc, char** argv) {
    pthread_t thread;
    if (argc != 2 || pthread_create(&thread, NULL, worker, argv[1])) return 8;
    pthread_exit(NULL);
}
''')
    executable = tmp_path / 'pthread_exit_worker'
    subprocess.run([compiler, '-pthread', str(source), '-o', str(executable)], check=True, timeout=20)
    return executable, tmp_path / 'release-thread'


@pytest.mark.parametrize('exit_mode', ['normal', 'forced'])
def test_zombie_main_thread_keeps_live_pthread_memory_and_reservation(
        pthread_exit_worker, tmp_path, monkeypatch, exit_mode):
    from rt_response_solver import process_control as P
    executable, release = pthread_exit_worker
    monkeypatch.setattr(R, '_memory_cgroup', lambda *args: (None, 'test_no_cgroup'))
    original_read = Path.read_text
    allocation = R.CpuReservation.acquire(worker_cpus=1, resident_groups=1, cpu_budget=3,
                                         memory_budget_bytes=128 * 1024**2,
                                         available_memory_bytes=1024**3, registry=tmp_path / 'registry')
    process = P.start_process_group([str(executable), str(release)], stdout=subprocess.PIPE, text=True)
    try:
        assert process.stdout.readline().strip() == 'READY'
        deadline = time.monotonic() + 5
        while P._process_stat(process.pid)['state'] != 'Z':
            assert time.monotonic() < deadline
            time.sleep(.005)
        generation = P.session_generation(process.pid)
        allocation.attach_session(process.pid)
        assert process.poll() is None and P.group_members(process.pid) == [process.pid]
        assert R._process_start(process.pid) == generation
        assert process.pid not in P.live_thread_ids(process.pid)
        # Some kernels expose EIO on a dead leader's memory files. A live
        # sibling's metric remains valid and must be selected before treating
        # this leader-only failure as an active-task I/O fault.
        def dead_leader_io(path, *args, **kwargs):
            if path.parent == Path('/proc', str(process.pid)) and path.name in ('smaps_rollup', 'status'):
                raise OSError(errno.EIO, 'injected dead-leader memory I/O failure')
            return original_read(path, *args, **kwargs)

        monkeypatch.setattr(Path, 'read_text', dead_leader_io)
        sample = R.sample_session_memory([process.pid])
        assert sample['measurement_complete'] and sample['process_bytes'] > 60 * 1024**2
        assert list(sample['processes']) == [str(process.pid)]  # Shared mm counted only once.
        with pytest.raises(R.AllocationError, match='remain alive'):
            allocation.release()
        with pytest.raises(R.AllocationError, match='remain alive'):
            allocation.reconfigure_cpus(worker_cpus=1, resident_groups=1, cpu_budget=3)
        with pytest.raises(P.ProcessControlError, match='live members'):
            P.require_group_exited(process)
        if exit_mode == 'normal':
            release.touch()
            assert process.wait(timeout=5) == 0
        else:
            P.stop_process_group(process, force=True, kill_seconds=2)
            assert process.returncode < 0
        P.require_group_exited(process)
        assert R.sample_session_memory([process.pid])['processes'] == {}
    finally:
        P.stop_process_group(process, force=True, kill_seconds=2)
        allocation.release()


def test_uninspectable_thread_directory_cannot_certify_zombie_leader_exit(monkeypatch):
    from rt_response_solver import process_control as P
    original = Path.iterdir

    def missing(path):
        if path == Path('/proc/123/task'):
            raise FileNotFoundError('leader exited but thread visibility is uncertain')
        return original(path)

    monkeypatch.setattr(Path, 'iterdir', missing)
    monkeypatch.setattr(P, '_process_stat', lambda pid: {'state': 'Z', 'start': 'original'})
    with pytest.raises(P.ProcessControlError, match='cannot certify'):
        P.live_thread_ids(123)
