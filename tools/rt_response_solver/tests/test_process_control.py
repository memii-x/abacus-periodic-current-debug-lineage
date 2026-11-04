"""Real short Linux process trees; no electronic backend is launched."""
import ctypes
import json
import os
from pathlib import Path
import select
import signal
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from rt_response_solver import process_control as control


linux = pytest.mark.skipif(not sys.platform.startswith('linux'), reason='Linux worker session contract')


@pytest.fixture
def owned_trees():
    if not sys.platform.startswith('linux'):
        pytest.skip('Linux worker session contract')
    library = ctypes.CDLL(None, use_errno=True)
    previous = ctypes.c_int()
    assert library.prctl(37, ctypes.byref(previous), 0, 0, 0) == 0  # PR_GET_CHILD_SUBREAPER
    assert library.prctl(36, 1, 0, 0, 0) == 0  # adopt and reap our orphan grandchildren
    processes, descendants = [], set()
    try:
        yield processes, descendants
    finally:
        for process in processes:
            descendants.update(pid for pid in control.group_members(process.pid) if pid != process.pid)
            control.stop_process_group(process, force=True, kill_seconds=2)
        for pid in descendants:
            deadline = time.monotonic() + 2
            while True:
                try:
                    waited, _ = os.waitpid(pid, os.WNOHANG)
                except ChildProcessError:
                    break
                if waited == pid:
                    break
                assert time.monotonic() < deadline, 'owned descendant was not reaped'
                time.sleep(.01)
        assert library.prctl(36, previous.value, 0, 0, 0) == 0


def start_tree(owned_trees, *, leader_exits):
    processes, descendants = owned_trees
    child = '\n'.join([
        'import json, os, signal, time',
        'os.setpgrp()',  # MPI-like subgroup, distinct from its launcher PGID
        'signal.signal(signal.SIGTERM, signal.SIG_IGN)',
        'print(json.dumps(dict(pid=os.getpid(),pgid=os.getpgrp(),sid=os.getsid(0))),flush=True)',
        'time.sleep(30)',
    ])
    leader = '\n'.join([
        'import subprocess, sys, time',
        'child=subprocess.Popen([sys.executable,"-u","-c",' + repr(child) + '],stdout=subprocess.PIPE,text=True)',
        'print(child.stdout.readline().strip(),flush=True)',
        'sys.exit(0)' if leader_exits else 'time.sleep(30)',
    ])
    process = control.start_process_group([sys.executable, '-u', '-c', leader],
                                         stdout=subprocess.PIPE, stdin=subprocess.DEVNULL, text=True)
    processes.append(process)
    assert select.select([process.stdout], [], [], 5)[0], 'owned tree did not become ready'
    info = json.loads(process.stdout.readline())
    descendants.add(info['pid'])
    assert info['sid'] == process.pid
    assert info['pgid'] != process.pid
    return process, info['pid']


@linux
@pytest.mark.parametrize('leader_exits', [False, True])
def test_stop_confirms_the_session_after_launcher_exit_and_kills_subgroups(owned_trees, leader_exits):
    process, child = start_tree(owned_trees, leader_exits=leader_exits)
    if leader_exits:
        assert process.wait(timeout=5) == 0
    assert child in control.group_members(process.pid)
    control.stop_process_group(process, grace_seconds=.05, kill_seconds=2)
    control.require_group_exited(process)
    assert control.group_members(process.pid) == []
    assert process.poll() == (0 if leader_exits else -signal.SIGTERM)
    _, status = os.waitpid(child, 0)
    assert os.waitstatus_to_exitcode(status) == -signal.SIGKILL


@linux
def test_successful_launcher_does_not_certify_a_live_worker_session(owned_trees):
    process, _ = start_tree(owned_trees, leader_exits=True)
    assert process.wait(timeout=5) == 0
    with pytest.raises(control.ProcessControlError, match='owned session'):
        control.require_group_exited(process)


@linux
def test_signal_during_spawn_keeps_ownership_before_caller_assignment(owned_trees, monkeypatch):
    processes, _ = owned_trees
    signals = control.ControllerSignals()
    owner = control.ProcessOwner(signals)
    original = control.start_process_group

    def interrupted_start(*args, **kwargs):
        process = original(*args, **kwargs)
        processes.append(process)
        os.kill(os.getpid(), signal.SIGTERM)
        return process

    monkeypatch.setattr(control, 'start_process_group', interrupted_start)
    previous = signal.getsignal(signal.SIGTERM)
    try:
        signals.install()
        with pytest.raises(control.ControllerTerminated, match='SIGTERM'):
            owner.start([sys.executable, '-c', 'import time; time.sleep(30)'], role='branch')
        assert owner.processes('branch') == processes
        assert signals.received == [signal.SIGTERM]
    finally:
        signals.begin_cleanup()
        for process in owner.processes():
            control.stop_process_group(process, force=True, kill_seconds=2)
        signals.restore()
    assert signal.getsignal(signal.SIGTERM) == previous


@linux
def test_repeated_termination_does_not_interrupt_cleanup_and_handlers_restore():
    previous = {sig: signal.getsignal(sig) for sig in (signal.SIGTERM, signal.SIGINT)}
    signals = control.ControllerSignals()
    try:
        signals.install()
        signals.begin_cleanup()
        os.kill(os.getpid(), signal.SIGTERM)
        os.kill(os.getpid(), signal.SIGINT)
        assert signals.received == [signal.SIGTERM, signal.SIGINT]
    finally:
        signals.restore()
    assert {sig: signal.getsignal(sig) for sig in previous} == previous


def test_execute_refuses_unsupported_lifecycle_platform_before_reading_inputs(monkeypatch, tmp_path):
    from rt_response_solver import execution
    monkeypatch.setattr(control.sys, 'platform', 'win32')
    with pytest.raises(control.ProcessControlError, match='Linux/WSL'):
        execution.execute(tmp_path / 'not-even-prepared')


@linux
def test_unrelated_inaccessible_proc_files_do_not_break_owned_session_scan(monkeypatch):
    monkeypatch.setattr(control, '_session_starts', {})
    monkeypatch.setattr(Path, 'iterdir', lambda path: [Path('/proc/123'), Path('/proc/456')])
    monkeypatch.setattr(os, 'getsid', lambda pid: 999 if pid == 123 else 789)
    inspected = []

    def stat(pid):
        inspected.append(pid)
        if pid == 123:
            raise PermissionError('unrelated process is inaccessible')
        return dict(state='S', group=456, session=789, start='one')

    monkeypatch.setattr(control, '_process_stat', stat)
    assert control.group_members(789) == [456]
    assert inspected == [456]


@linux
def test_owned_proc_io_failure_is_ignored_only_after_certified_exit(monkeypatch):
    monkeypatch.setattr(control, '_session_starts', {})
    monkeypatch.setattr(Path, 'iterdir', lambda path: [Path('/proc/123')])
    calls = []

    def sid(pid):
        calls.append(pid)
        if len(calls) > 1:
            raise ProcessLookupError('task exited after initial membership lookup')
        return 789

    monkeypatch.setattr(os, 'getsid', sid)
    monkeypatch.setattr(control, '_process_stat', lambda pid: (_ for _ in ()).throw(
        control.ProcessControlError('simulated EIO during task exit')))
    assert control.group_members(789) == []
    assert calls == [123, 123]


@linux
def test_unreadable_live_owned_proc_state_remains_fatal(monkeypatch):
    monkeypatch.setattr(control, '_session_starts', {})
    monkeypatch.setattr(Path, 'iterdir', lambda path: [Path('/proc/123')])
    monkeypatch.setattr(os, 'getsid', lambda pid: 789)
    monkeypatch.setattr(control, '_process_stat', lambda pid: (_ for _ in ()).throw(
        control.ProcessControlError('live owned worker state inaccessible')))
    with pytest.raises(control.ProcessControlError, match='live owned worker state inaccessible'):
        control.group_members(789)


@linux
def test_reused_session_id_is_not_treated_as_owned(monkeypatch):
    monkeypatch.setattr(control, '_session_starts', {123: 'original-leader'})
    monkeypatch.setattr(control, '_process_stat', lambda pid: dict(
        state='S', group=123, session=123, start='unrelated-reused-leader'))
    monkeypatch.setattr(Path, 'iterdir', lambda path: pytest.fail('reused session must not be scanned'))
    assert control.group_members(123) == []


@linux
def test_reaped_leader_does_not_hide_original_live_descendants(monkeypatch):
    monkeypatch.setattr(control, '_session_starts', {123: 'original-leader'})
    monkeypatch.setattr(Path, 'iterdir', lambda path: [Path('/proc/456')])
    monkeypatch.setattr(os, 'getsid', lambda pid: 123)
    monkeypatch.setattr(control, '_process_stat', lambda pid: None if pid == 123 else dict(
        state='S', group=456, session=123, start='original-child'))
    assert control.group_members(123) == [456]
    assert control.session_generation(123) == 'original-leader'


@linux
def test_group_that_disappears_before_signal_is_not_signalled(monkeypatch):
    scans = iter([[(123, 123)], []])
    monkeypatch.setattr(control, '_session_processes', lambda session: next(scans))
    monkeypatch.setattr(os, 'killpg', lambda *args: pytest.fail('group is no longer owned'))
    control._signal_session(123, signal.SIGTERM)


@linux
def test_unconfirmed_branch_exit_never_releases_or_unlinks_snapshot(monkeypatch, tmp_path):
    from rt_response_solver import execution
    (tmp_path / 'control').mkdir()
    branch, producer = SimpleNamespace(pid=10001), SimpleNamespace(pid=10002)
    owner = SimpleNamespace(processes=lambda role: [branch] if role == 'branch' else [producer])
    state = {'state': 'interrupted', 'errors': []}
    calls = []

    def unconfirmed(process):
        raise control.ProcessControlError('simulated uninterruptible owned branch')

    monkeypatch.setattr(execution, '_stop', unconfirmed)
    monkeypatch.setattr(execution, 'stop_process_group', lambda process, **kw: calls.append((process.pid, kw)))
    monkeypatch.setattr(execution, '_launch', lambda *a, **kw: pytest.fail('native unlink must not be invoked'))
    execution._finish_owned_workers(tmp_path, {}, state, owner, [], {}, [], None)
    assert not (tmp_path / 'control' / 'release').exists()
    assert state['cleanup'] == 'deferred_live_workers'
    assert state['state'] == 'failed'
    assert calls == [(producer.pid, {'force': True})]
