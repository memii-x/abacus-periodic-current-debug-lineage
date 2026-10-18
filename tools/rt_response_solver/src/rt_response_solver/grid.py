"""Explicit unitary reciprocal-grid orbits, without time reversal."""
import itertools
from pathlib import Path
import numpy as np


def read_kpt(path):
    lines = [line.split('#', 1)[0].strip() for line in Path(path).read_text(encoding='utf-8').splitlines()]
    lines = [line for line in lines if line]
    if len(lines) != 4 or lines[1] != '0' or lines[2] not in ('Gamma', 'MP', 'Monkhorst-Pack'):
        raise ValueError('supported KPT: explicit Gamma or Monkhorst-Pack mesh')
    raw = lines[3].split()
    if len(raw) != 6:
        raise ValueError('KPT requires three dimensions and offsets')
    return {'mesh': [int(v) for v in raw[:3]], 'offset': [float(v) for v in raw[3:]], 'type': lines[2]}


def points(spec):
    mesh = np.asarray(spec['mesh'], dtype=int)
    offset = np.asarray(spec['offset'], dtype=float)
    if mesh.shape != (3,) or offset.shape != (3,) or np.any(mesh <= 0) or not np.isfinite(offset).all():
        raise ValueError('invalid grid')
    if spec['type'] == 'Gamma':
        origin = offset / mesh
    elif spec['type'] in ('MP', 'Monkhorst-Pack'):
        origin = (offset + 1 - mesh) / (2 * mesh)
    else:
        raise ValueError('unsupported grid kind')
    indices = np.array(list(itertools.product(*(range(int(n)) for n in mesh))))
    return origin + indices / mesh, origin, mesh


def count_orbits(spec, operations):
    values, origin, mesh = points(spec)
    parent = np.arange(len(values))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    fixed = 0
    for operation in operations:
        mapped = (values @ np.linalg.inv(operation.fractional) - origin) * mesh
        if np.max(abs(mapped - np.rint(mapped))) > 1e-6:
            return {'compatible': False, 'reason': 'field subgroup does not preserve mesh/offset'}
        index = np.rint(mapped).astype(int) % mesh
        flat = (index[:, 0] * mesh[1] + index[:, 1]) * mesh[2] + index[:, 2]
        if len(np.unique(flat)) != len(values):
            raise ValueError('nonbijective reciprocal mapping')
        fixed += int(np.count_nonzero(flat == np.arange(len(values))))
        for source, target in enumerate(flat):
            parent[root(source)] = root(target)
    representatives = len({root(i) for i in range(len(values))})
    if not operations or representatives * len(operations) != fixed:
        raise ValueError('Burnside orbit verification failed')
    return {'compatible': True, 'full_spin_free': len(values), 'representatives_spin_free': representatives,
            'unitary_operations': len(operations), 'time_reversal': False, 'backend_confirmed': False}
