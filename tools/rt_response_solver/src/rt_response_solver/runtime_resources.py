"""Cooperative local allocations and measured worker-session memory.

The registry coordinates response controllers on this host. An external node
allocation still owns resources used by unrelated programs and build jobs.
"""
from contextlib import contextmanager
import json
import os
from pathlib import Path
import tempfile
import time
import uuid


class AllocationError(ValueError):
    pass


class MemoryObservationPending(AllocationError):
    """One still-owned PID generation temporarily has no RSS observation."""

    def __init__(self, pid, generation, error):
        super().__init__('cannot measure live response process memory: ' + str(pid))
        self.observation = {'pid': pid, 'generation': generation,
                            'reason': 'rss_unavailable_pending_exit_confirmation',
                            'error': str(error), 'diagnostics': _process_memory_diagnostics(pid)}


def _process_memory_diagnostics(pid):
    """Bounded evidence only; a partial diagnostic never certifies worker exit."""
    result = {}
    for name, limit in (('stat', 2048), ('status', 8192), ('statm', 512)):
        try:
            with Path('/proc', str(pid), name).open() as stream:
                result[name] = stream.read(limit)
        except OSError as error:
            result[name + '_error'] = str(error)
    return result


def _process_start(pid):
    try:
        raw = Path('/proc', str(pid), 'stat').read_text()
        if not raw.startswith(str(pid) + ' (') or ')' not in raw:
            raise ValueError('invalid process stat header')
        fields = raw.rsplit(')', 1)[1].split()
        if not fields[19].isdecimal():
            raise ValueError('invalid process start time')
        if fields[0] in ('Z', 'X'):
            from .process_control import live_thread_ids
            if not live_thread_ids(pid):
                return None
        return fields[19]
    except (FileNotFoundError, ProcessLookupError):
        return None
    except (OSError, ValueError, IndexError) as error:
        # An unreadable owner is not evidence that its resource lease is dead.
        raise AllocationError('cannot inspect response process identity: ' + str(pid)) from error


def _session_pids(session, *, leader_start=None):
    # This module is also imported by the planning-only CLI. Delay the POSIX
    # lifecycle dependency until an allocation is actually used.
    from .process_control import group_members
    return group_members(session, leader_start=leader_start)


def _record_sessions_alive(record):
    starts = record.get('session_starts', {})
    for session in record.get('sessions', []):
        start = starts.get(str(session))
        members = (_session_pids(session) if start is None
                   else _session_pids(session, leader_start=start))
        if members:
            return True
    return False


def _record_alive(record):
    if record['start'] is not None and _process_start(record['pid']) == record['start']:
        return True
    if _record_sessions_alive(record):
        return True
    if record.get('cgroup'):
        try:
            return bool((Path(record['cgroup']) / 'cgroup.procs').read_text().strip())
        except FileNotFoundError:
            pass
        except OSError:
            return True  # Cannot certify an inaccessible delegated scope empty.
    return False


@contextmanager
def _locked_registry(directory):
    import fcntl
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / 'lock').open('a+b') as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        try:
            path = directory / 'allocations.json'
            state = json.loads(path.read_text()) if path.exists() else []
            if not isinstance(state, list):
                raise AllocationError('invalid local response allocation registry')
            state[:] = [record for record in state if _record_alive(record)]
            yield state
            temporary = directory / (uuid.uuid4().hex + '.json')
            try:
                temporary.write_text(json.dumps(state, indent=2) + '\n')
                os.replace(temporary, path)
            finally:
                temporary.unlink(missing_ok=True)
        finally:
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def _memory_cgroup(token, budget):
    """Use a delegated cgroup if available; never change the parent allocation."""
    directory = None
    try:
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            if line.startswith('0::'):
                mount = Path('/sys/fs/cgroup').resolve()
                parent = (mount / line[3:].lstrip('/')).resolve()
                if not parent.is_relative_to(mount):
                    return None, 'watchdog_only: cgroup_namespace_not_delegated'
                break
        else:
            return None, 'watchdog_only: cgroup_v2_not_available'
        directory = parent / ('abacus-rt-response-' + token)
        directory.mkdir()
        (directory / 'memory.max').write_text(str(budget))
        swap = directory / 'memory.swap.max'
        if swap.exists():
            swap.write_text('0')
        return directory, 'cgroup_v2_memory_max'
    except OSError as error:
        if directory is not None:
            try:
                directory.rmdir()
            except OSError:
                pass
        return None, 'watchdog_only: ' + str(error)


class CpuReservation:
    """A controller's disjoint worker CPU sets and configured memory envelope."""

    def __init__(self, directory, record, cgroup, memory_enforcement):
        self.directory = directory
        self.record = record
        self.cgroup = cgroup
        self.memory_enforcement = memory_enforcement
        self.released = False

    @classmethod
    def acquire(cls, *, worker_cpus, resident_groups, cpu_budget,
                memory_budget_bytes, available_memory_bytes, registry=None):
        if not hasattr(os, 'sched_getaffinity') or not Path('/proc').is_dir():
            raise AllocationError('native worker CPU allocation requires Linux/WSL affinity and /proc')
        directory = Path(registry or os.environ.get('RT_RESPONSE_RESOURCE_REGISTRY')
                         or (Path(tempfile.gettempdir()) / ('abacus-rt-response-' + str(os.getuid()))))
        allowed = sorted(os.sched_getaffinity(0))
        count = worker_cpus * resident_groups
        token = uuid.uuid4().hex
        with _locked_registry(directory) as state:
            occupied = {cpu for record in state for group in record['cpu_sets'] for cpu in group}
            free = [cpu for cpu in allowed if cpu not in occupied]
            used = sum(len(group) for record in state for group in record['cpu_sets'])
            if len(free) < count or used + count > cpu_budget:
                raise AllocationError('other response controllers already reserve the requested CPU allocation')
            # Existing resident pages may already reduce MemAvailable. Counting
            # another controller's full envelope is deliberately conservative;
            # it also covers controllers that have reserved but not launched.
            committed = sum(record['memory_budget_bytes'] for record in state)
            if committed + memory_budget_bytes > available_memory_bytes:
                raise AllocationError('other response controllers already reserve the available memory envelope')
            chosen = free[:count]
            record = {'id': token, 'pid': os.getpid(), 'start': _process_start(os.getpid()),
                      'created_unix_seconds': time.time(),
                      'cpu_sets': [chosen[offset:offset + worker_cpus]
                                   for offset in range(0, count, worker_cpus)],
                      'memory_budget_bytes': memory_budget_bytes, 'sessions': []}
            state.append(record)
        cgroup = None
        try:
            cgroup, enforcement = _memory_cgroup(token, memory_budget_bytes)
            if cgroup is not None:
                record['cgroup'] = str(cgroup)
                with _locked_registry(directory) as state:
                    next(row for row in state if row['id'] == token)['cgroup'] = str(cgroup)
            return cls(directory, record, cgroup, enforcement)
        except BaseException:
            # No worker has started yet. Roll back allocation construction before
            # returning control to a caller that has not received the owner.
            if cgroup is not None:
                cgroup.rmdir()
            with _locked_registry(directory) as state:
                state[:] = [row for row in state if row['id'] != token]
            raise

    @property
    def cpu_sets(self):
        return self.record['cpu_sets']

    def attach_session(self, session):
        if self.released:
            raise AllocationError('cannot attach a worker to a released resource reservation')
        if type(session) is not int or session <= 1:
            raise AllocationError('an explicit owned worker session ID is required')
        from .process_control import session_generation
        start = session_generation(session)
        with _locked_registry(self.directory) as state:
            record = next(row for row in state if row['id'] == self.record['id'])
            if session not in record['sessions']:
                record['sessions'].append(session)
            if start is not None:
                record.setdefault('session_starts', {})[str(session)] = start
            self.record = dict(record)

    def reconfigure_cpus(self, *, worker_cpus, resident_groups, cpu_budget):
        """Replace an exited phase's CPU sets without releasing its memory lease."""
        if self.released:
            raise AllocationError('cannot reconfigure a released resource reservation')
        if _record_sessions_alive(self.record):
            raise AllocationError('worker sessions remain alive; cannot reassign their CPUs')
        allowed = sorted(os.sched_getaffinity(0))
        count = worker_cpus * resident_groups
        with _locked_registry(self.directory) as state:
            record = next(row for row in state if row['id'] == self.record['id'])
            others = [row for row in state if row['id'] != self.record['id']]
            occupied = {cpu for row in others for group in row['cpu_sets'] for cpu in group}
            free = [cpu for cpu in allowed if cpu not in occupied]
            if len(free) < count or len(occupied) + count > cpu_budget:
                raise AllocationError('other response controllers already reserve the requested CPU allocation')
            chosen = free[:count]
            record['cpu_sets'] = [chosen[offset:offset + worker_cpus]
                                  for offset in range(0, count, worker_cpus)]
            self.record = dict(record)

    def worker_environment(self, environment, slot, ranks, threads):
        if self.released:
            raise AllocationError('cannot configure a worker from a released resource reservation')
        group = self.cpu_sets[slot]
        if len(group) != ranks * threads:
            raise AllocationError('worker CPU set does not match its MPI/OpenMP layout')
        result = dict(environment)
        result['ABACUS_RESPONSE_CPU_SETS'] = ';'.join(
            ','.join(str(cpu) for cpu in group[offset:offset + threads])
            for offset in range(0, len(group), threads))
        if self.cgroup is not None:
            result['ABACUS_RESPONSE_CGROUP_PROCS'] = str(self.cgroup / 'cgroup.procs')
        return result

    def release(self):
        if self.released:
            return
        if _record_sessions_alive(self.record):
            raise AllocationError('worker sessions remain alive; retaining the resource reservation')
        with _locked_registry(self.directory) as state:
            if self.cgroup is not None:
                try:
                    self.cgroup.rmdir()
                except OSError as error:
                    raise AllocationError('cannot retire worker memory cgroup: ' + str(error)) from error
            state[:] = [row for row in state if row['id'] != self.record['id']]
        self.released = True


def sample_session_memory(sessions, *, snapshot_bytes=0):
    """PSS avoids shared-library duplication; the unmapped source segment is extra.

    RSS is a conservative fallback when smaps_rollup is unavailable. A sampled
    value is evidence and a watchdog input, never a strict native peak bound.
    """
    sessions = set(sessions)
    pids = sorted({pid for session in sessions for pid in _session_pids(session)})
    total = 0
    methods = set()
    groups = {}
    pending = []
    for pid in pids:
        try:
            measured = _sample_process_memory(pid, sessions=sessions)
        except MemoryObservationPending as error:
            pending.append(error.observation)
            continue
        if measured is None:
            continue
        amount, method = measured
        groups[str(pid)] = amount
        total += amount
        methods.add(method)
    return {'captured_unix_seconds': time.time(), 'process_bytes': total,
            'source_snapshot_bytes': snapshot_bytes, 'accounted_bytes': total + snapshot_bytes,
            'method': '+'.join(sorted(methods)) or ('pending' if pending else 'no_live_workers'),
            'processes': groups, 'pending_processes': pending,
            'measurement_complete': not pending, 'strict_peak_bound': False}


def _sample_process_memory(pid, *, sessions=None):
    """Sample one PID generation, allowing only a bounded exit-teardown race.

    Linux can remove VmRSS while the exiting task still briefly has a live stat
    state. Recheck that same task, rather than treating this first partial
    snapshot as a fatal watchdog failure. After the short read retry, return an
    explicit pending observation for the controller's bounded lifecycle grace.
    Permission, malformed data and persistent I/O faults are not exit evidence.
    """
    generation = _process_start(pid)
    if generation is None:
        return None
    if sessions is not None:
        try:
            if os.getsid(pid) not in sessions:
                return None
        except ProcessLookupError:
            return None
        except OSError as error:
            raise AllocationError('cannot inspect response process session: ' + str(pid)) from error
    directory = Path('/proc', str(pid))
    for attempt in range(3):
        try:
            values = {}
            for line in (directory / 'smaps_rollup').read_text().splitlines():
                if ':' in line:
                    name, value = line.split(':', 1)
                    if name in ('Pss', 'Rss'):
                        values[name] = int(value.split()[0]) * 1024
            if 'Pss' in values:
                amount, method = values['Pss'], 'pss'
            else:
                amount, method = values['Rss'], 'rss_fallback'
        except (OSError, KeyError, ValueError, IndexError) as primary_error:
            try:
                status = (directory / 'status').read_text()
                amount = next(int(line.split()[1]) * 1024 for line in status.splitlines()
                              if line.startswith('VmRSS:'))
                method = 'rss_fallback'
            except (OSError, ValueError, IndexError, StopIteration) as error:
                if _process_start(pid) != generation:
                    return None
                # A dead leader can yield EIO, not just absent RSS. If its
                # same process still has live pthreads, select their shared
                # address space before classifying that dead-leader read.
                from .process_control import _process_stat, live_thread_ids
                leader = _process_stat(pid)
                if leader is not None and leader['state'] in ('Z', 'X'):
                    tids = live_thread_ids(pid)
                    if tids:
                        live_directory = Path('/proc', str(pid), 'task', str(tids[0]))
                        if live_directory != directory and attempt < 2:
                            directory = live_directory
                            continue
                primary_fault = (isinstance(primary_error, (ValueError, IndexError))
                                 or isinstance(primary_error, OSError)
                                 and not isinstance(primary_error, (FileNotFoundError, ProcessLookupError)))
                if primary_fault or not isinstance(error, (FileNotFoundError, ProcessLookupError, StopIteration)):
                    failure = AllocationError('cannot measure live response process memory: ' + str(pid))
                    failure.resource_snapshot = {'stage': 'worker_memory_observation', 'pid': pid,
                                                 'generation': generation, 'error': str(error),
                                                 'primary_error': str(primary_error),
                                                 'diagnostics': _process_memory_diagnostics(pid)}
                    raise failure from error
                if attempt == 2:
                    raise MemoryObservationPending(pid, generation, error) from error
                time.sleep(.01)
                continue
        # The PID may have exited and been reused while the files were read.
        if _process_start(pid) != generation:
            return None
        if amount < 0:
            raise AllocationError('invalid response process memory: ' + str(pid))
        return amount, method


def cgroup_memory(reservation):
    if reservation.cgroup is None:
        return None
    try:
        directory = reservation.cgroup
        peak = directory / 'memory.peak'
        return {'current_bytes': int((directory / 'memory.current').read_text()),
                'peak_bytes': int(peak.read_text()) if peak.exists() else None,
                'events': dict(line.split() for line in (directory / 'memory.events').read_text().splitlines())}
    except OSError as error:
        raise AllocationError('cannot inspect worker memory cgroup') from error
