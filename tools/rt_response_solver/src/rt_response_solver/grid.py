"""Explicit unitary reciprocal-grid orbits, without time reversal."""
from pathlib import Path
import numpy as np

from .material import BOHR_ANGSTROM, read_material


def grid_from_kspacing(material_or_path, values):
    """Build the Gamma/MP mesh represented by ABACUS INPUT kspacing."""
    try:
        kspacing = float(values['kspacing'])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError('kspacing must be a finite positive value') from error
    if not np.isfinite(kspacing) or kspacing <= 0:
        raise ValueError('kspacing must be a finite positive value')
    material = (read_material(material_or_path) if isinstance(material_or_path, (str, Path))
                else material_or_path)
    lattice_bohr = material.lattice / BOHR_ANGSTROM
    reciprocal_bohr = 2.0 * np.pi * np.linalg.inv(lattice_bohr).T
    mesh = [max(1, int(np.linalg.norm(row) / kspacing) + 1) for row in reciprocal_bohr]
    raw_type = str(values.get('kmesh_type', 'gamma')).lower()
    if raw_type not in ('gamma', 'mp'):
        raise ValueError('kmesh_type must be gamma or mp when kspacing is active')
    offsets = str(values.get('koffset', '0 0 0')).split()
    if len(offsets) != 3:
        raise ValueError('koffset must contain three values when kspacing is active')
    offset = [float(value) for value in offsets]
    if not np.isfinite(offset).all():
        raise ValueError('koffset must contain three finite values')
    return {'mesh': mesh, 'offset': offset,
            'type': 'Monkhorst-Pack' if raw_type == 'mp' else 'Gamma'}


def read_kpt(path):
    lines = [line.split('#', 1)[0].strip() for line in Path(path).read_text(encoding='utf-8-sig').splitlines()]
    lines = [line for line in lines if line]
    if len(lines) != 4 or lines[1] != '0' or lines[2] not in ('Gamma', 'MP', 'Monkhorst-Pack'):
        raise ValueError('supported KPT: explicit Gamma or Monkhorst-Pack mesh')
    raw = lines[3].split()
    if len(raw) != 6:
        raise ValueError('KPT requires three dimensions and offsets')
    spec = {'mesh': [int(v) for v in raw[:3]], 'offset': [float(v) for v in raw[3:]], 'type': lines[2]}
    validate_spec(spec)
    return spec


def validate_spec(spec):
    raw_mesh = np.asarray(spec['mesh'])
    offset = np.asarray(spec['offset'], dtype=float)
    if (raw_mesh.shape != (3,) or not np.issubdtype(raw_mesh.dtype, np.number)
            or not np.isfinite(raw_mesh).all() or np.any(raw_mesh <= 0)
            or np.any(raw_mesh != np.rint(raw_mesh))):
        raise ValueError('grid dimensions must be three positive integers')
    if offset.shape != (3,) or not np.isfinite(offset).all():
        raise ValueError('grid offsets must be three finite values')
    if spec['type'] not in ('Gamma', 'MP', 'Monkhorst-Pack'):
        raise ValueError('unsupported grid kind')
    count = 1
    for dimension in raw_mesh:
        count *= int(dimension)
    if count > np.iinfo(np.intp).max:
        raise ValueError('grid size exceeds the platform index range')
    return raw_mesh.astype(np.int64), offset


def points(spec):
    mesh, offset = validate_spec(spec)
    if spec['type'] == 'Gamma':
        origin = offset / mesh
    elif spec['type'] in ('MP', 'Monkhorst-Pack'):
        origin = (offset + 1 - mesh) / (2 * mesh)
    else:
        raise ValueError('unsupported grid kind')
    indices = np.indices(mesh, dtype=np.int64).reshape(3, -1).T
    return origin + indices / mesh, origin, mesh


def count_orbits(spec, operations):
    if not len(operations):
        raise ValueError('reciprocal orbits require a nonempty group including identity')
    values, origin, mesh = points(spec)
    parent = np.arange(len(values))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    fixed = 0
    cached = {}
    for operation in operations:
        rotation = np.asarray(operation.fractional, dtype=float)
        if (rotation.shape != (3, 3) or not np.isfinite(rotation).all()
                or np.max(abs(rotation - np.rint(rotation))) > 1e-10
                or abs(abs(np.linalg.det(rotation)) - 1) > 1e-10):
            raise ValueError('reciprocal operation requires a unimodular integer rotation')
        key = tuple(rotation.astype(int).ravel())
        if key in cached:
            fixed += cached[key]
            continue
        mapped = (values @ np.linalg.inv(rotation) - origin) * mesh
        if np.max(abs(mapped - np.rint(mapped))) > 1e-6:
            return {'compatible': False, 'reason': 'field subgroup does not preserve mesh/offset',
                    'full_spin_free': len(values), 'representatives_spin_free': len(values),
                    'unitary_operations': len(operations), 'time_reversal': False,
                    'backend_confirmed': False, 'fallback': 'full_bz_same_mesh'}
        index = np.rint(mapped).astype(int) % mesh
        flat = (index[:, 0] * mesh[1] + index[:, 1]) * mesh[2] + index[:, 2]
        if len(np.unique(flat)) != len(values):
            raise ValueError('nonbijective reciprocal mapping')
        fixed_count = int(np.count_nonzero(flat == np.arange(len(values))))
        fixed += fixed_count
        cached[key] = fixed_count
        for source, target in enumerate(flat):
            parent[root(source)] = root(target)
    representatives = len({root(i) for i in range(len(values))})
    if representatives * len(operations) != fixed:
        raise ValueError('Burnside orbit verification failed')
    return {'compatible': True, 'full_spin_free': len(values), 'representatives_spin_free': representatives,
            'unitary_operations': len(operations), 'time_reversal': False, 'backend_confirmed': False}
