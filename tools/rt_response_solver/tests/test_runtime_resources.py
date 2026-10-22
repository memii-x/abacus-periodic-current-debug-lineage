"""Allocation races, per-rank affinity and measured process-memory regressions."""
import json
import os
from pathlib import Path
import subprocess
import shutil
import sys
import time

import pytest

from rt_response_solver import runtime_resources as runtime
from rt_response_solver.execution import Resources


@pytest.fixture
def pool(tmp_path, monkeypatch):
    monkeypatch.setattr(runtime, '_memory_cgroup', lambda token, budget: (None, 'test_no_cgroup'))
    monkeypatch.setattr(runtime, '_session_pids', lambda session, **kwargs: [])
    monkeypatch.setattr(runtime.os, 'sched_getaffinity', lambda pid: set(range(12)))

    def acquire(**overrides):
        return runtime.CpuReservation.acquire(**{
            'worker_cpus': 1, 'resident_groups': 3, 'cpu_budget': 12,
            'memory_budget_bytes': 100, 'available_memory_bytes': 1000,
            'registry': tmp_path, **overrides})
    return tmp_path, acquire


def test_two_trajectory_defaults_have_a_consistent_memory_envelope():
    resources = Resources()
    resources.validate()
    assert resources.max_concurrent == 2
    # One transient producer snapshot plus two private branches; the producer
    # does not remain resident while propagation branches run.
    assert resources.memory_budget_bytes == 18 * 1024**3
    assert resources.estimated_peak_bytes() == 12800 * 1024**2
    assert resources.estimated_peak_bytes(resident_producer=True) == 18 * 1024**3


def test_transient_layout_uses_full_twelve_cpus_without_a_third_worker():
    from rt_response_solver.execution import ExecutionError
    resources = Resources(mpi_ranks=2, omp_threads=3, producer_omp_threads=6,
                          memory_budget_bytes=32 * 1024**3)
    resources.validate()
    with pytest.raises(ExecutionError, match='separate producer threads'):
        resources.validate(resident_producer=True)
    with pytest.raises(ExecutionError, match='same MPI layout'):
        Resources(producer_mpi_ranks=2).validate()
    with pytest.raises(ExecutionError, match='resource limits'):
        Resources(producer_omp_threads=-1).validate()


def test_cli_defaults_produce_a_valid_two_branch_resource_configuration(monkeypatch, capsys):
    from dataclasses import asdict
    from rt_response_solver import cli

    def prepared(*args, **kwargs):
        kwargs['resources'].validate()
        return {'resources': asdict(kwargs['resources'])}

    monkeypatch.setattr(cli, 'prepare', prepared)
    cli.main(['prepare', 'unused-plan', '--template-dir', 'unused-template', '--output-dir', 'unused-run'])
    assert json.loads(capsys.readouterr().out)['resources']['max_concurrent'] == 2


def test_controllers_get_disjoint_cpu_sets_and_release(pool):
    directory, acquire = pool
    first, second = acquire(), acquire()
    try:
        a = {cpu for group in first.cpu_sets for cpu in group}
        b = {cpu for group in second.cpu_sets for cpu in group}
        assert a.isdisjoint(b)
        assert len(a) == len(b) == 3
    finally:
        first.release()
        second.release()
    assert json.loads((directory / 'allocations.json').read_text()) == []


def test_phase_change_retains_memory_identity_and_disjoint_cpus(pool):
    directory, acquire = pool
    producer, other = acquire(worker_cpus=4, resident_groups=1), acquire()
    try:
        token = producer.record['id']
        producer.reconfigure_cpus(worker_cpus=3, resident_groups=2, cpu_budget=12)
        records = json.loads((directory / 'allocations.json').read_text())
        assert len(records) == 2
        assert producer.record['id'] == token
        assert producer.record['memory_budget_bytes'] == 100
        assert {cpu for group in producer.cpu_sets for cpu in group}.isdisjoint(
            cpu for group in other.cpu_sets for cpu in group)
        with pytest.raises(runtime.AllocationError, match='CPU allocation'):
            producer.reconfigure_cpus(worker_cpus=6, resident_groups=2, cpu_budget=12)
        assert len(producer.cpu_sets) == 2
        assert all(len(group) == 3 for group in producer.cpu_sets)
    finally:
        producer.release()
        other.release()


def test_phase_change_refuses_live_producer(pool, monkeypatch):
    _, acquire = pool
    producer = acquire()
    monkeypatch.setattr('rt_response_solver.process_control.session_generation', lambda session: 'mock-worker')
    producer.attach_session(321)
    monkeypatch.setattr(runtime, '_session_pids', lambda session, **kwargs: [999] if session == 321 else [])
    with pytest.raises(runtime.AllocationError, match='remain alive'):
        producer.reconfigure_cpus(worker_cpus=1, resident_groups=2, cpu_budget=12)
    monkeypatch.setattr(runtime, '_session_pids', lambda session, **kwargs: [])
    producer.release()


def test_unlaunched_controller_memory_reservations_cannot_overbook(pool):
    _, acquire = pool
    first = acquire(memory_budget_bytes=600)
    try:
        with pytest.raises(runtime.AllocationError, match='memory envelope'):
            acquire(memory_budget_bytes=600)
    finally:
        first.release()


def test_server_cpu_reservation_omits_memory_limit_and_cgroup(pool, monkeypatch):
    _, acquire = pool
    monkeypatch.setattr(runtime, '_memory_cgroup',
                        lambda *args: pytest.fail('server must not create a memory cgroup'))
    reservation = acquire(memory_budget_bytes=0, available_memory_bytes=0)
    try:
        assert reservation.memory_enforcement == 'scheduler_managed'
        assert reservation.cgroup is None
        assert reservation.record['memory_budget_bytes'] == 0
        assert len(reservation.cpu_sets) == 3
    finally:
        reservation.release()


def test_reservation_is_retained_until_owned_session_exits(pool, monkeypatch):
    _, acquire = pool
    reservation = acquire()
    monkeypatch.setattr('rt_response_solver.process_control.session_generation', lambda session: 'mock-worker')
    reservation.attach_session(321)
    monkeypatch.setattr(runtime, '_session_pids', lambda session, **kwargs: [999] if session == 321 else [])
    with pytest.raises(runtime.AllocationError, match='remain alive'):
        reservation.release()
    monkeypatch.setattr(runtime, '_session_pids', lambda session, **kwargs: [])
    reservation.release()


def test_failed_allocation_construction_rolls_back_registry(pool, monkeypatch):
    directory, acquire = pool

    def failed_cgroup(token, budget):
        raise RuntimeError('simulated cgroup construction failure')

    monkeypatch.setattr(runtime, '_memory_cgroup', failed_cgroup)
    with pytest.raises(RuntimeError, match='cgroup construction'):
        acquire()
    assert json.loads((directory / 'allocations.json').read_text()) == []


def test_failed_cgroup_retirement_keeps_registry_record(pool):
    directory, acquire = pool
    reservation = acquire()

    class Cgroup:
        busy = True

        def rmdir(self):
            if self.busy:
                raise OSError('simulated busy cgroup')

    reservation.cgroup = Cgroup()
    with pytest.raises(runtime.AllocationError, match='cannot retire'):
        reservation.release()
    records = json.loads((directory / 'allocations.json').read_text())
    assert [row['id'] for row in records] == [reservation.record['id']]
    assert reservation.released is False
    reservation.cgroup.busy = False
    reservation.release()
    assert json.loads((directory / 'allocations.json').read_text()) == []


def test_dead_controller_with_live_workers_still_reserves_its_resources(pool, monkeypatch):
    directory, acquire = pool
    (directory / 'allocations.json').write_text(json.dumps([{
        'id': 'previous', 'pid': 999999999, 'start': 'old', 'sessions': [123],
        'cpu_sets': [list(range(12))], 'memory_budget_bytes': 100}]))
    monkeypatch.setattr(runtime, '_session_pids', lambda session: [321] if session == 123 else [])
    with pytest.raises(runtime.AllocationError, match='CPU allocation'):
        acquire()


def test_rank_wrapper_expands_default_binding_only_to_assigned_cpus():
    allowed = sorted(os.sched_getaffinity(0))
    if len(allowed) < 2:
        pytest.skip('requires two allocated CPUs')
    cpus = allowed[:2]
    env = dict(os.environ)
    env.update({'OMPI_COMM_WORLD_LOCAL_RANK': '0', 'OMPI_COMM_WORLD_LOCAL_SIZE': '1'})
    command = [sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'rank',
               '--cpu-sets', ','.join(map(str, cpus)), '--', sys.executable, '-c',
               'import os,json; print(json.dumps(sorted(os.sched_getaffinity(0))))']
    # Simulate MPI pinning this rank to one CPU before the wrapper executes.
    result = subprocess.run(command, env=env, text=True, capture_output=True, check=True,
                            preexec_fn=lambda: os.sched_setaffinity(0, {cpus[0]}))
    assert json.loads(result.stdout) == cpus


def test_rank_wrapper_rejects_launcher_topology_mismatch_before_backend(tmp_path):
    cpus = sorted(os.sched_getaffinity(0))[:1]
    marker = tmp_path / 'backend-started'
    env = dict(os.environ)
    env.update({'OMPI_COMM_WORLD_LOCAL_RANK': '0', 'OMPI_COMM_WORLD_LOCAL_SIZE': '2'})
    result = subprocess.run([sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'rank',
                             '--cpu-sets', str(cpus[0]), '--', sys.executable, '-c',
                             'from pathlib import Path; Path(' + repr(str(marker)) + ').touch()'],
                            env=env, text=True, capture_output=True)
    assert result.returncode == 2
    assert 'topology differs' in result.stderr
    assert not marker.exists()


def test_actual_process_memory_is_measured(monkeypatch):
    monkeypatch.setattr(runtime, '_session_pids', lambda session: [os.getpid()])
    sample = runtime.sample_session_memory([os.getsid(0)], snapshot_bytes=2048)
    assert sample['process_bytes'] > 0
    assert sample['accounted_bytes'] == sample['process_bytes'] + 2048
    assert sample['method'] in ('pss', 'rss_fallback')


def test_missing_smaps_rollup_uses_rss_instead_of_skipping_a_live_worker(monkeypatch):
    monkeypatch.setattr(runtime, '_session_pids', lambda session: [os.getpid()])
    original = Path.read_text

    def unavailable_smaps(path, *args, **kwargs):
        if path.name == 'smaps_rollup':
            raise FileNotFoundError('kernel has no smaps_rollup')
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', unavailable_smaps)
    sample = runtime.sample_session_memory([os.getsid(0)])
    assert sample['process_bytes'] > 0
    assert sample['method'] == 'rss_fallback'


def _unreadable_memory(monkeypatch, *, status='Name:\tworker\n', denied=False):
    original = Path.read_text
    reads = []

    def read(path, *args, **kwargs):
        if path.name in ('smaps_rollup', 'status'):
            reads.append(path.name)
            if denied:
                raise PermissionError('simulated live worker access denied')
            if path.name == 'smaps_rollup':
                raise ProcessLookupError('simulated exit teardown')
            return status
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', read)
    return reads


def test_rssless_status_during_exit_is_rechecked_without_a_false_batch_failure(monkeypatch):
    starts = iter(['original', 'original', None])
    monkeypatch.setattr(runtime, '_process_start', lambda pid: next(starts))
    reads = _unreadable_memory(monkeypatch)
    sleeps = []
    monkeypatch.setattr(runtime.time, 'sleep', sleeps.append)
    assert runtime._sample_process_memory(123) is None
    assert sleeps == [.01]
    assert reads == ['smaps_rollup', 'status'] * 2


def test_transient_missing_rss_recovers_within_the_bounded_sample(monkeypatch):
    monkeypatch.setattr(runtime, '_process_start', lambda pid: 'same-worker')
    original = Path.read_text
    status_reads = []

    def read(path, *args, **kwargs):
        if path.name == 'smaps_rollup':
            raise FileNotFoundError('kernel has no smaps_rollup')
        if path.name == 'status':
            status_reads.append(True)
            return 'Name:\tworker\n' if len(status_reads) == 1 else 'VmRSS:\t42 kB\n'
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', read)
    monkeypatch.setattr(runtime.time, 'sleep', lambda seconds: None)
    assert runtime._sample_process_memory(123) == (42 * 1024, 'rss_fallback')
    assert len(status_reads) == 2


@pytest.mark.parametrize('denied', [False, True])
def test_persistently_unmeasurable_live_worker_stays_fatal_and_bounded(monkeypatch, denied):
    monkeypatch.setattr(runtime, '_process_start', lambda pid: 'same-worker')
    reads = _unreadable_memory(monkeypatch, denied=denied)
    sleeps = []
    monkeypatch.setattr(runtime.time, 'sleep', sleeps.append)
    with pytest.raises(runtime.AllocationError, match='cannot measure live response process memory: 123'):
        runtime._sample_process_memory(123)
    assert len(reads) == 6
    assert sleeps == [.01, .01]


def test_missing_memory_files_do_not_certify_that_a_live_worker_exited(monkeypatch):
    monkeypatch.setattr(runtime, '_process_start', lambda pid: 'same-worker')
    original = Path.read_text

    def vanished(path, *args, **kwargs):
        if path.name in ('smaps_rollup', 'status'):
            raise FileNotFoundError('file vanished but task is still live')
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', vanished)
    monkeypatch.setattr(runtime.time, 'sleep', lambda seconds: None)
    with pytest.raises(runtime.AllocationError, match='cannot measure live'):
        runtime._sample_process_memory(123)


def test_reused_pid_measurement_is_not_attributed_to_original_worker(monkeypatch):
    starts = iter(['old-worker', 'unrelated-new-worker'])
    monkeypatch.setattr(runtime, '_process_start', lambda pid: next(starts))
    monkeypatch.setattr(Path, 'read_text', lambda path: 'Pss: 999999999 kB\n')
    assert runtime._sample_process_memory(123) is None


def test_pid_reused_before_measurement_is_excluded_by_session_membership(monkeypatch):
    monkeypatch.setattr(runtime, '_process_start', lambda pid: 'new-unrelated-worker')
    monkeypatch.setattr(os, 'getsid', lambda pid: 999)
    monkeypatch.setattr(Path, 'read_text', lambda path: pytest.fail('unrelated memory must not be read'))
    assert runtime._sample_process_memory(123, sessions={456}) is None


def test_released_reservation_cannot_be_reused_to_launch_or_attach_workers(pool):
    _, acquire = pool
    reservation = acquire()
    reservation.release()
    with pytest.raises(runtime.AllocationError, match='released resource reservation'):
        reservation.worker_environment({}, 0, 1, 1)
    with pytest.raises(runtime.AllocationError, match='released resource reservation'):
        reservation.attach_session(123)


def test_persisted_session_start_identity_is_used_when_reaping_orphan_leases(pool, monkeypatch):
    directory, acquire = pool
    (directory / 'allocations.json').write_text(json.dumps([{
        'id': 'previous', 'pid': 999999999, 'start': 'old', 'sessions': [123],
        'session_starts': {'123': 'original-session-generation'},
        'cpu_sets': [list(range(12))], 'memory_budget_bytes': 100}]))
    observed = []

    def members(session, *, leader_start=None):
        observed.append((session, leader_start))
        return []  # Old session is gone; a reused ID does not retain its lease.

    monkeypatch.setattr(runtime, '_session_pids', members)
    reservation = acquire()
    assert observed == [(123, 'original-session-generation')]
    assert len(json.loads((directory / 'allocations.json').read_text())) == 1
    reservation.release()


def test_live_worker_birth_identity_is_persisted_and_prevents_early_release(tmp_path, monkeypatch):
    from rt_response_solver.process_control import start_process_group, stop_process_group
    monkeypatch.setattr(runtime, '_memory_cgroup', lambda token, budget: (None, 'test_no_cgroup'))
    reservation = runtime.CpuReservation.acquire(worker_cpus=1, resident_groups=1, cpu_budget=12,
                                                memory_budget_bytes=1, available_memory_bytes=100,
                                                registry=tmp_path)
    process = start_process_group([sys.executable, '-c', 'import time; time.sleep(30)'])
    try:
        reservation.attach_session(process.pid)
        record = json.loads((tmp_path / 'allocations.json').read_text())[0]
        assert record['session_starts'][str(process.pid)] == runtime._process_start(process.pid)
        with pytest.raises(runtime.AllocationError, match='remain alive'):
            reservation.release()
    finally:
        stop_process_group(process, force=True, kill_seconds=2)
        reservation.release()
    assert json.loads((tmp_path / 'allocations.json').read_text()) == []


def test_unreadable_controller_identity_cannot_reclaim_its_resource_lease(pool, monkeypatch):
    directory, acquire = pool
    first = acquire()
    original = Path.read_text

    def denied(path, *args, **kwargs):
        if path == Path('/proc', str(os.getpid()), 'stat'):
            raise PermissionError('owner identity inaccessible')
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'read_text', denied)
    with pytest.raises(runtime.AllocationError, match='cannot inspect response process identity'):
        acquire()
    monkeypatch.setattr(Path, 'read_text', original)
    assert len(json.loads((directory / 'allocations.json').read_text())) == 1
    first.release()


def test_real_short_workers_can_exit_during_repeated_memory_observation():
    from rt_response_solver.process_control import start_process_group, stop_process_group
    for _ in range(20):
        process = start_process_group([sys.executable, '-c', 'import time; time.sleep(.002)'])
        try:
            deadline = time.monotonic() + 5
            while process.poll() is None:
                sample = runtime.sample_session_memory([process.pid])
                assert sample['process_bytes'] >= 0
                assert time.monotonic() < deadline
            assert process.returncode == 0
            assert runtime.sample_session_memory([process.pid])['processes'] == {}
        finally:
            stop_process_group(process, force=True, kill_seconds=2)


def test_real_two_rank_launcher_obeys_disjoint_rank_cpu_sets():
    launcher = shutil.which('mpiexec')
    allowed = sorted(os.sched_getaffinity(0))
    if launcher is None or len(allowed) < 2:
        pytest.skip('requires local MPI and two allocated CPUs')
    cpus = allowed[:2]
    specification = ';'.join(map(str, cpus))
    worker = [sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'rank',
              '--cpu-sets', specification, '--', sys.executable, '-c',
              'import os,json; print(json.dumps({"rank":int(os.environ["OMPI_COMM_WORLD_LOCAL_RANK"]),'
              '"cpus":sorted(os.sched_getaffinity(0))}))']
    env = dict(os.environ)
    env.update({'OMPI_ALLOW_RUN_AS_ROOT': '1', 'OMPI_ALLOW_RUN_AS_ROOT_CONFIRM': '1',
                'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'})
    result = subprocess.run([sys.executable, '-m', 'rt_response_solver.worker_exec', '--role', 'launch',
                             '--cpu-sets', specification, '--', launcher, '-n', '2', *worker],
                            env=env, text=True, capture_output=True, timeout=20, check=True)
    observed = {row['rank']: row['cpus'] for row in map(json.loads, result.stdout.splitlines())}
    assert observed == {rank: [cpu] for rank, cpu in enumerate(cpus)}
