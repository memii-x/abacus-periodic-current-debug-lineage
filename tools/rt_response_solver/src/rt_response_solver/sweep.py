"""Explicit signed amplitude sweeps sharing one immutable zero-field mother.

These are trajectories, not a two-timestep extrapolation or a BEC estimator.
"""
import math
import re

import numpy as np

from .grid import count_orbits, validate_spec
from .material import digest
from .symmetry import inspect


SWEEP_KIND = 'signed_amplitude_single_timestep_v1'


def prepare_sweep(plan_path, template_dir, output_dir, **options):
    """Use the shared native lifecycle, with an explicit single-clock contract."""
    import json
    from pathlib import Path
    from .execution import prepare
    validate_sweep(json.loads(Path(plan_path).read_text(encoding='utf-8')))
    return prepare(plan_path, template_dir, output_dir, **options)


def validate_sweep(plan):
    sweep = plan.get('trajectory_sweep')
    if not isinstance(sweep, dict) or sweep.get('kind') != SWEEP_KIND:
        raise ValueError('unsupported trajectory sweep')
    raw = plan.get('timesteps_fs')
    if (not isinstance(raw, list) or len(raw) != 1 or isinstance(raw[0], bool)
            or not isinstance(raw[0], (float, int))):
        raise ValueError('amplitude sweep requires exactly one positive timestep')
    dt, duration = float(raw[0]), plan.get('duration_fs')
    if (not math.isfinite(dt) or dt <= 0 or isinstance(duration, bool)
            or not isinstance(duration, (float, int)) or not math.isfinite(duration) or duration <= 0):
        raise ValueError('sweep timestep and duration must be positive and finite')
    steps = round(duration / dt)
    if steps < 1 or steps >= 2**31-1 or abs(steps * dt - duration) > 1e-9:
        raise ValueError('sweep duration must lie on the native timestep clock')
    cases = sweep.get('cases')
    if not isinstance(cases, list) or not cases or len(cases) > 128:
        raise ValueError('sweep needs 1 to 128 explicit cases')
    names, fields = [], []
    for case in cases:
        name = case.get('name')
        amplitude = case.get('amplitude_V_A')
        direction = np.asarray(case.get('unit_cartesian_direction'), dtype=float)
        if (not isinstance(name, str) or re.fullmatch(r'[A-Za-z0-9_-]{1,64}', name) is None
                or name in names or isinstance(amplitude, bool) or not isinstance(amplitude, (float, int))
                or not math.isfinite(amplitude) or amplitude <= 0 or direction.shape != (3,)
                or not np.isfinite(direction).all() or abs(float(direction @ direction)-1) > 1e-8):
            raise ValueError('sweep cases require unique names and positive magnitude with a unit direction')
        field = direction * amplitude
        if any(np.allclose(field, old, atol=1e-15, rtol=0) for old in fields):
            raise ValueError('duplicate physical field in amplitude sweep')
        names.append(name)
        fields.append(field)
    if plan.get('chosen', {}).get('fields') != names:
        raise ValueError('chosen sweep cases differ from their explicit inventory')
    rows = plan.get('direction_candidates', [])
    if len(rows) != len(cases):
        raise ValueError('sweep candidate inventory mismatch')
    for case, row in zip(cases, rows):
        for key in ('name', 'amplitude_V_A', 'unit_cartesian_direction'):
            if case[key] != row.get(key):
                raise ValueError('sweep candidate field identity mismatch')
    return {'timesteps_fs': [dt], 'propagation_steps': [steps],
            'time_tolerance_fs': 1e-9, 'method': SWEEP_KIND,
            'time_extrapolation': False, 'scientific_acceptance': 'unassessed'}


def plan_sweep(material, grid, cases, *, timestep_fs, duration_fs, tolerance=1e-6):
    """Plan named nonzero Cartesian field vectors without a dummy second h."""
    validate_spec(grid)
    operations, geometry = inspect(material, tolerance)
    entries, candidates = [], []
    for name, vector in cases:
        vector = np.asarray(vector, dtype=float)
        amplitude = float(np.linalg.norm(vector))
        if vector.shape != (3,) or not np.isfinite(vector).all() or amplitude <= 0:
            raise ValueError('sweep field vectors must be finite and nonzero')
        direction = vector / amplitude
        entry = {'name': name, 'amplitude_V_A': amplitude,
                 'unit_cartesian_direction': direction.tolist()}
        subgroup = [op for op in operations if np.linalg.norm(op.cartesian @ direction-direction) < 1e-7]
        reduced = count_orbits(grid, subgroup)
        entries.append(entry)
        candidates.append({**entry, 'k_grid': reduced, 'subgroup_count': len(subgroup)})
    result = {'schema': 'abacus.rt-response.plan.v1', 'material_fingerprint': material.fingerprint,
              'source': material.source, 'atom_labels': material.labels, 'geometry': geometry,
              'grid': grid, 'targets': ['bec', 'epsilon'],
              'timesteps_fs': [timestep_fs], 'duration_fs': duration_fs,
              'field_amplitude_V_A': max((x['amplitude_V_A'] for x in entries), default=0),
              'trajectory_sweep': {'kind': SWEEP_KIND, 'cases': entries},
              'chosen': {'fields': [x['name'] for x in entries]}, 'direction_candidates': candidates,
              'selection_policy': 'explicit user field vectors; no tensor-rank or extrapolation claim',
              'snapshot_contract': {'first_layout': 'full_bz', 'transport': 'native_memory',
                                    'recompute_scf_per_branch': False},
              'scientific_acceptance': 'unassessed'}
    result['timestep_contract'] = validate_sweep(result)
    result['plan_id'] = digest(result)
    return result
