"""Server memory is scheduler managed; local safety behavior stays enabled."""
import os
import pytest
from rt_response_solver import execution as ex
from rt_response_solver import runtime_resources as rr

pytestmark = pytest.mark.skipif(not hasattr(os, 'sched_getaffinity'), reason='Linux affinity')

def test_server_admission_does_not_inspect_memory(monkeypatch):
    r = ex.Resources(allocation_scope='single-node', memory_budget_bytes=1, max_snapshot_bytes=1)
    r.validate()
    monkeypatch.setattr(ex, '_resource_snapshot', lambda: pytest.fail('server memory inspection'))
    monkeypatch.setattr(os, 'sched_getaffinity', lambda _: set(range(8)))
    for stage in ('before_producer', 'snapshot_ready', 'before_branch'):
        snapshot = ex._admit_resources(r, stage=stage, wire_bytes=10**12)
        assert snapshot['admitted']
        assert ex._reserve_startup_memory(snapshot, [], r, 10**12) is snapshot
    ex._monitor_workers(r, None, {}, 10**12, headroom=True)
    monkeypatch.setattr(os, 'sched_getaffinity', lambda _: set())
    with pytest.raises(ex.ExecutionError, match='CPU affinity'):
        ex._admit_resources(r, stage='before_producer')

def test_server_cpu_reservation_creates_no_memory_cgroup(tmp_path, monkeypatch):
    monkeypatch.setattr(rr, '_memory_cgroup', lambda *args: pytest.fail('server cgroup'))
    reservation = rr.CpuReservation.acquire(worker_cpus=1, resident_groups=1, cpu_budget=2,
        memory_budget_bytes=None, available_memory_bytes=None, registry=tmp_path)
    try:
        assert reservation.cgroup is None
        assert reservation.memory_enforcement == 'scheduler_managed'
        assert reservation.record['memory_budget_bytes'] == 0
        assert len(reservation.cpu_sets[0]) == 1
    finally:
        reservation.release()

def test_local_memory_budget_still_enforced():
    with pytest.raises(ex.ExecutionError, match='memory budget'):
        ex.Resources(memory_budget_bytes=1).validate()
