"""Real child processes catch fatal loader exits before any scientific worker."""
import json

import pytest

from rt_response_solver import execution as E, math_probe as P
from test_execution import prepared_case


def test_actual_math_probe_runs_collector_linalg_in_this_environment():
    receipt = P.probe_python_math()
    assert receipt['status'] == 'ok' and receipt['finite']
    assert receipt['inverse_residual'] < 1e-10 and receipt['fit_residual'] < 1e-10
    assert receipt['numpy_version'] and receipt['numpy_path']


@pytest.mark.parametrize('damage', ['fatal-loader', 'non-finite'])
def test_bad_child_fails_before_lock_allocation_or_any_worker(prepared_case, monkeypatch, damage):
    _, create = prepared_case
    root, _, command = create()
    if damage == 'fatal-loader':
        program = 'import os; os.write(2, b"symbol lookup error: omp_get_num_procs\\n"); os._exit(127)'
        expected = 'exit 127.*no SCF/RT started.*omp_get_num_procs'
    else:
        program = P.PROBE_PROGRAM.replace('inverse = np.linalg.inv(matrix)',
                                          'inverse = np.full_like(matrix, np.nan)')
        expected = '(?s)no SCF/RT started.*non-finite'
    monkeypatch.setattr(P, 'PROBE_PROGRAM', program)
    monkeypatch.setattr(E, '_launch', lambda *args, **kwargs: pytest.fail('worker started before numerical probe'))
    monkeypatch.setattr(E.CpuReservation, 'acquire',
                        lambda **kwargs: pytest.fail('resources acquired before numerical probe'))
    with pytest.raises(E.ExecutionError, match=expected):
        E.execute(root, backend=command)
    assert not (root / 'control/execute.lock').exists()
    assert not (root / 'control/ready.json').exists()


def test_probe_preserves_case_library_layer_choice(monkeypatch):
    monkeypatch.setenv('MKL_THREADING_LAYER', 'case-selected-layer')
    observed = []

    def run(*args, **kwargs):
        observed.append(kwargs['env']['MKL_THREADING_LAYER'])
        # Synthetic child receipt isolates the environment handoff contract;
        # the real numerical environment is exercised separately above.
        return P.subprocess.CompletedProcess(args[0], 0, json.dumps({
            'schema': 'abacus.rt-response.math-probe.v1', 'status': 'ok', 'finite': True}), '')

    monkeypatch.setattr(P.subprocess, 'run', run)
    assert P.probe_python_math()['threading_layer_environment']['MKL_THREADING_LAYER'] == 'case-selected-layer'
    assert observed == ['case-selected-layer']
