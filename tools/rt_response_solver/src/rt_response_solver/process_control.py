"""Owned Linux worker sessions and controller termination handling.

Every worker starts a new session. MPI ranks may create their own process
groups inside it, so the owned session ID, rather than only the launcher's
process group, defines the cleanup and observation boundary. Exited zombies
hold no mutable solver state and are excluded from live membership.
"""
from contextlib import contextmanager
import os
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time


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


def _session_processes(session_id):
    require_execution_platform()
    if type(session_id) is not int or session_id <= 1:
        raise ProcessControlError('an explicit owned worker session ID is required')
    result = []
    try:
        entries = list(Path('/proc').iterdir())
    except OSError as error:
        raise ProcessControlError('cannot enumerate owned worker sessions') from error
    for entry in entries:
        if not entry.name.isdecimal():
            continue
        try:
            # The comm field can itself contain spaces or closing parentheses.
            raw = (entry / 'stat').read_text()
            values = raw[raw.rfind(')') + 2:].split()
            state, group, session = values[0], int(values[2]), int(values[3])
            if session == session_id and state not in ('Z', 'X'):
                result.append((int(entry.name), group))
        except (FileNotFoundError, ProcessLookupError):
            continue
        except PermissionError as error:
            # Ignore inaccessible unrelated processes, but never certify an
            # inaccessible member of our own session as having exited.
            try:
                belongs = os.getsid(int(entry.name)) == session_id
            except ProcessLookupError:
                continue
            except OSError as query_error:
                raise ProcessControlError('cannot inspect process session ownership') from query_error
            if belongs:
                raise ProcessControlError('cannot inspect live owned worker ' + entry.name) from error
        except (OSError, ValueError, IndexError) as error:
            raise ProcessControlError('cannot inspect process state ' + entry.name) from error
    return result


def group_members(session_id):
    """Return live PIDs in an owned start_new_session session, across subgroups."""
    return sorted(pid for pid, _ in _session_processes(session_id))


def start_process_group(command, **kwargs):
    require_execution_platform()
    kwargs['start_new_session'] = True
    return subprocess.Popen(command, **kwargs)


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
