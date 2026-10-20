"""Exercise the collector's numerical runtime before owning scientific workers."""
import json
import os
import subprocess
import sys


class MathProbeError(ValueError):
    pass


PROBE_PROGRAM = '''import json, sys
from rt_response_solver import execution
import numpy as np
matrix = np.array([[2., .25, 0.], [.25, 3., .5], [0., .5, 4.]])
inverse = np.linalg.inv(matrix)
determinant = np.linalg.det(matrix)
rank = np.linalg.matrix_rank(matrix)
solution, _, fit_rank, singular = np.linalg.lstsq(matrix, np.ones(3), rcond=None)
residual = np.linalg.norm(matrix @ inverse - np.eye(3))
fit_residual = np.linalg.norm(matrix @ solution - np.ones(3))
values = np.concatenate([inverse.ravel(), solution, singular, [determinant, residual, fit_residual]])
if not np.isfinite(values).all():
    raise RuntimeError('numerical runtime returned non-finite probe values')
if rank != 3 or fit_rank != 3 or residual > 1e-10 or fit_residual > 1e-10:
    raise RuntimeError('numerical runtime probe failed rank or residual checks')
print(json.dumps({'schema': 'abacus.rt-response.math-probe.v1', 'status': 'ok', 'finite': True,
                  'numpy_version': np.__version__, 'numpy_path': np.__file__,
                  'collector_module': execution.__file__,
                  'python': sys.executable, 'inverse_residual': float(residual),
                  'fit_residual': float(fit_residual)}))
'''


def probe_python_math():
    """Keep a dynamic-loader abort in a child, inheriting the case's math layer."""
    environment = dict(os.environ)
    # Only bound the tiny probe's CPU use. Library/layer selection is unchanged.
    environment.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    try:
        result = subprocess.run([sys.executable, '-c', PROBE_PROGRAM], env=environment,
                                stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                timeout=20, check=False)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise MathProbeError('Python numerical runtime probe could not complete; no SCF/RT started: '
                             + str(error)) from error
    if result.returncode != 0:
        detail = (result.stderr or result.stdout).strip()[-4096:]
        raise MathProbeError('Python numerical runtime probe failed (exit '
                             + str(result.returncode) + '); no SCF/RT started: ' + detail)
    try:
        receipt = json.loads(result.stdout)
        if (receipt.get('schema') != 'abacus.rt-response.math-probe.v1'
                or receipt.get('status') != 'ok' or receipt.get('finite') is not True):
            raise ValueError('invalid or non-finite probe receipt')
    except (ValueError, AttributeError) as error:
        raise MathProbeError('Python numerical runtime probe returned invalid/non-finite evidence; '
                             'no SCF/RT started: ' + result.stdout[-4096:]) from error
    receipt['threading_layer_environment'] = {
        key: os.environ.get(key) for key in ('MKL_THREADING_LAYER', 'MKL_INTERFACE_LAYER', 'LD_LIBRARY_PATH')}
    return receipt
