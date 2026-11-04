"""Collect exited workers without losing a sibling's validated results.

Worker failures are local to their independent branch. Inability to establish
session exit or to persist the execution state is a controller failure instead.
Global resource and signal failures still stop the batch through its owner.
"""
import time

from .process_control import ProcessControlError, require_group_exited


def reap_finished(active, *, state, collect, persist):
    """Validate all exited sessions, persist each result, then report unsafe exit.

The collector validates observations and any required checkpoint. A zero
launcher status alone never establishes branch completion. Exceptions from
state persistence deliberately propagate rather than being hidden as a worker
failure. KeyboardInterrupt and SystemExit also retain controller semantics.
"""
    finished = 0
    unsafe = []
    for entry in list(active):
        process, branch, record = entry
        code = process.poll()
        if code is None:
            continue
        try:
            require_group_exited(process)
        except OSError as error:
            record['session_exit_error'] = str(error)
            unsafe.append(str(error))
            continue
        record['exit_code'] = code
        record['elapsed_seconds'] = time.monotonic() - record['launch_monotonic_seconds']
        record['state'] = 'collecting'
        try:
            if code != 0:
                raise ValueError('worker exited unsuccessfully (code ' + str(code) + ')')
            collect(branch, record)
        except (ValueError, OSError, KeyError, TypeError) as error:
            if isinstance(error, OSError) and not isinstance(error, FileNotFoundError):
                # Storage/permission failures are not safely isolated to the
                # numerical contents of this branch. Stop through the owner.
                record['state'] = 'collection_failed'
                record['error'] = str(error)
                raise
            record['state'] = 'failed'
            record['error'] = str(error)
            state['errors'].append('branch ' + branch['id'] + ': ' + str(error))
        except BaseException as error:
            record['state'] = 'collection_interrupted'
            record['error'] = str(error)
            raise
        else:
            record['state'] = 'completed'
        # Retire the tuple before persisting: cleanup must never overwrite a
        # validated completion if persisting the main index fails afterwards.
        active.remove(entry)
        persist(record)
        finished += 1
    if unsafe:
        raise ProcessControlError('; '.join(unsafe))
    return finished
