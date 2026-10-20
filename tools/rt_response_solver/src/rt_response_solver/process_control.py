"""Owned Linux worker sessions and controller termination handling.

Every worker starts a new session. MPI ranks may create their own process
groups inside it, so the owned session ID, rather than only the launcher's
process group, defines the cleanup and observation boundary. A zombie leader
can retain live pthreads; only groups with no live threads count as exited.
"""
from contextlib import contextmanager
import os
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time


# Retain the birth identity even after a launcher is reaped. The kernel can
# reuse a session ID only after the original session has no remaining members.
_session_starts = {}


class ProcessControlError(OSError):
    """Worker exit or ownership could not be established safely."""


class ControllerTerminated(KeyboardInterrupt):
    """A termination request routed through the controller's cleanup path."""

    def __init__(self, signum):
        self.signum = signum
        super().__init__('controller received ' + signal.Signals(signum).name)


def require_execution_platform():
    if (not sys.platform.startswith('linux') or not hasattr(os, 'killpg')
            or not Path('/proc/self/stat').is_file()):
        raise ProcessControlError('native execution requires Linux/WSL with inspectable /proc worker sessions')


def _read_process_stat(path, pid):
    try:
        raw = path.read_text()
    except (FileNotFoundError, ProcessLookupError):
        return None
    except OSError as error:
        raise ProcessControlError('cannot inspect process state ' + str(pid)) from error
    try:
        # The comm field can itself contain spaces or closing parentheses.
        if not raw.startswith(str(pid) + ' (') or ')' not in raw:
            raise ValueError('invalid process stat header')
        values = raw[raw.rfind(')') + 2:].split()
        if not values[19].isdecimal():
            raise ValueError('invalid process start time')
        return {'state': values[0], 'group': int(values[2]),
                'session': int(values[3]), 'start': values[19]}
    except (ValueError, IndexError) as error:
        raise ProcessControlError('invalid process state ' + str(pid)) from error


def _process_stat(pid):
    return _read_process_stat(Path('/proc', str(pid), 'stat'), pid)


def live_thread_ids(pid):
    """A zombie group leader can still own running pthreads and their memory."""
    try:
        entries = list(Path('/proc', str(pid), 'task').iterdir())
    except (FileNotFoundError, ProcessLookupError):
        if _process_stat(pid) is None:
            return []
        raise ProcessControlError('cannot certify owned worker thread exit: ' + str(pid))
    except OSError as error:
        raise ProcessControlError('cannot inspect owned worker threads: ' + str(pid)) from error
    result = []
    for entry in entries:
        if not entry.name.isdecimal():
            continue
        tid = int(entry.name)
        info = _read_process_stat(entry / 'stat', tid)
        if info is not None and info['state'] not in ('Z', 'X'):
            result.append(tid)
    return sorted(result)


def _session_reused(session_id, leader_start):
    if leader_start is None:
        return False
    leader = _process_stat(session_id)
    return leader is not None and leader['start'] != leader_start


def _session_processes(session_id, *, leader_start=None):
    require_execution_platform()
    if type(session_id) is not int or session_id <= 1:
        raise ProcessControlError('an explicit owned worker session ID is required')
    if leader_start is None:
        leader_start = _session_starts.get(session_id)
    if _session_reused(session_id, leader_start):
        return []
    result = []
    try:
        entries = list(Path('/proc').iterdir())
    except OSError as error:
        raise ProcessControlError('cannot enumerate owned worker sessions') from error
    for entry in entries:
        if not entry.name.isdecimal():
            continue
        try:
            # Inspect only members. Unrelated /proc entries can disappear or be
            # inaccessible throughout an otherwise healthy worker lifetime.
            pid = int(entry.name)
            if os.getsid(pid) != session_id:
                continue
            info = _process_stat(pid)
            if info is not None and info['session'] == session_id:
                if info['state'] not in ('Z', 'X') or live_thread_ids(pid):
                    result.append((pid, info['group']))
        except (FileNotFoundError, ProcessLookupError):
            continue
        except ProcessControlError:
            # EIO and access errors on a terminating task can race its exit.
            # Suppress them only when the kernel certifies that it is now gone
            # or no longer a member; an inaccessible live member stays fatal.
            try:
                if os.getsid(pid) != session_id:
                    continue
            except ProcessLookupError:
                continue
            raise
        except OSError as error:
            raise ProcessControlError('cannot inspect process session ownership: ' + entry.name) from error
    if _session_reused(session_id, leader_start):
        return []
    return result


def group_members(session_id, *, leader_start=None):
    """Return live PIDs in an owned start_new_session session, across subgroups."""
    return sorted(pid for pid, _ in _session_processes(session_id, leader_start=leader_start))


def session_generation(session_id):
    """Birth token retained when a launcher exits before its MPI descendants."""
    if session_id in _session_starts:
        return _session_starts[session_id]
    info = _process_stat(session_id)
    return None if info is None else info['start']


def start_process_group(command, **kwargs):
    require_execution_platform()
    kwargs['start_new_session'] = True
    process = subprocess.Popen(command, **kwargs)
    _session_starts.pop(process.pid, None)
    # Do not let a fallible /proc read raise before the caller can register
    # ownership. The Popen child remains waitable (even if it exits
    # immediately); failure to obtain identity is handled by the normal owned
    # cleanup path rather than leaking an unregistered worker here.
    try:
        info = _process_stat(process.pid)
        if info is not None:
            _session_starts[process.pid] = info['start']
    except ProcessControlError:
        pass
    return process


def require_group_exited(process):
    members = group_members(process.pid)
    if members or process.poll() is None:
        raise ProcessControlError('worker launcher exited before its owned session: '
                                  + str(process.pid) + '; live members=' + repr(members))


def wait_group_exit(process, timeout_seconds, *, poll_seconds=0.02):
    deadline = time.monotonic() + timeout_seconds
    while True:
        members = group_members(process.pid)
        code = process.poll()
        if not members and code is not None:
            return True
        if time.monotonic() >= deadline:
            return False
        time.sleep(poll_seconds)


def _signal_session(session_id, signum):
    # A process group cannot span sessions. Signal each observed group because
    # OpenMPI ranks can have PGIDs different from the launcher/session ID.
    for group in sorted({group for _, group in _session_processes(session_id)}):
        # Membership can change after the first scan, including a launcher PID
        # being reused. Never signal a group that is no longer owned.
        if group not in {member_group for _, member_group in _session_processes(session_id)}:
            continue
        try:
            os.killpg(group, signum)
        except ProcessLookupError:
            continue
        except OSError as error:
            raise ProcessControlError('cannot signal owned worker group ' + str(group)) from error


def stop_process_group(process, *, grace_seconds=5, kill_seconds=5, force=False):
    if process is None:
        return
    if not force:
        _signal_session(process.pid, signal.SIGTERM)
        if wait_group_exit(process, grace_seconds):
            return
    # Always examine the complete session after the launcher exits. Waiting
    # only for that Popen would leave TERM-ignoring ranks or grandchildren alive.
    _signal_session(process.pid, signal.SIGKILL)
    if not wait_group_exit(process, kill_seconds):
        raise ProcessControlError('owned worker session did not exit after SIGKILL: '
                                  + str(process.pid) + '; live members=' + repr(group_members(process.pid)))


class ProcessOwner:
    """Register ownership before a spawned process can escape caller assignment."""

    def __init__(self, signals):
        self.signals = signals
        self._processes = []

    def start(self, command, *, role, **kwargs):
        with self.signals.registering_worker():
            process = start_process_group(command, **kwargs)
            self._processes.append((role, process))
        return process

    def processes(self, role=None):
        return [process for label, process in self._processes if role is None or label == role]

    def records(self):
        return [{'role': role, 'session_id': process.pid, 'launcher_exit_code': process.poll()}
                for role, process in self._processes]


class ControllerSignals:
    """Defer signals until each spawned worker is registered; shield cleanup."""

    def __init__(self):
        self.received = []
        self._previous = {}
        self._deferred = 0
        self._pending = None
        self._cleaning = False

    def install(self):
        if threading.current_thread() is not threading.main_thread():
            raise ProcessControlError('native execution must run in the main controller thread')
        try:
            for signum in (signal.SIGTERM, signal.SIGINT):
                previous = signal.getsignal(signum)
                if previous is None:
                    raise ProcessControlError('cannot preserve an external controller signal handler')
                self._previous[signum] = previous
                signal.signal(signum, self._handle)
        except BaseException:
            self.restore()
            raise

    def _handle(self, signum, frame):
        self.received.append(signum)
        if self._cleaning:
            return
        if self._deferred:
            if self._pending is None:
                self._pending = signum
            return
        raise ControllerTerminated(signum)

    @contextmanager
    def registering_worker(self):
        self._deferred += 1
        try:
            yield
        finally:
            self._deferred -= 1
            if not self._deferred and self._pending is not None and not self._cleaning:
                signum, self._pending = self._pending, None
                raise ControllerTerminated(signum)

    def begin_cleanup(self):
        self._cleaning = True

    def restore(self):
        for signum, previous in self._previous.items():
            signal.signal(signum, previous)
        self._previous.clear()
