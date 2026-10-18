"""Trajectory-count-first joint field and k-point planning."""
import itertools
import numpy as np
from .material import digest
from .symmetry import inspect, tensor_orbits, invariant_basis
from .grid import count_orbits, validate_spec


def matrix_spectrum(matrix, tolerance=1e-7):
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2 or not all(matrix.shape) or not np.isfinite(matrix).all():
        raise ValueError('response design must be a finite nonempty matrix')
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('rank tolerance must be positive and finite')
    values = np.linalg.svd(matrix, compute_uv=False)
    dimension = matrix.shape[1]
    rank = int(np.count_nonzero(values > tolerance))
    full = rank == dimension
    return {'rank': rank, 'dimension': dimension, 'full_rank': full,
            'condition': float(values[0] / values[-1]) if full else None,
            'minimum_information': float(values[-1]**2) if full else 0.0}


def response_design(basis, directions):
    if basis.ndim == 4:
        return np.vstack([np.einsum('aijp,j->aip', basis, n).reshape(3*len(basis), -1) for n in directions])
    return np.vstack([np.einsum('ijp,j->ip', basis, n) for n in directions])


def score_design(orbits, dielectric, directions):
    blocks = [matrix_spectrum(response_design(orbit['basis'], directions)) for orbit in orbits]
    epsilon = matrix_spectrum(response_design(dielectric, directions))
    full = all(block['full_rank'] for block in blocks)
    all_min = min(block['minimum_information'] for block in blocks)
    max_values = []
    min_values = []
    for orbit in orbits:
        singular = np.linalg.svd(response_design(orbit['basis'], directions), compute_uv=False)
        max_values.append(float(singular[0]))
        min_values.append(float(singular[-1]))
    bec = {'rank': sum(b['rank'] for b in blocks), 'dimension': sum(b['dimension'] for b in blocks),
           'full_rank': full, 'condition': max(max_values) / min(min_values) if full else None,
           'minimum_information': all_min, 'orbit_blocks': blocks}
    return bec, epsilon


def candidate_directions(operations):
    """Finite pool; retain Cartesian-independent fallback and symmetry eigenspaces."""
    values = [('x', [1, 0, 0]), ('y', [0, 1, 0]), ('z', [0, 0, 1]),
              ('xy', [1, 1, 0]), ('xz', [1, 0, 1]), ('yz', [0, 1, 1]),
              ('xyz', [1, 1, 1]), ('yz_balanced', [0, 2**0.5, 1]),
              ('xz_balanced', [2**0.5, 0, 1]), ('xy_balanced', [2**0.5, 1, 0])]
    for index, operation in enumerate(operations):
        _, singular, vt = np.linalg.svd(operation.cartesian - np.eye(3))
        fixed = vt[singular < 1e-7]
        if len(fixed) in (1, 2):
            for j, vector in enumerate(fixed):
                values.append((f'fixed_{index}_{j}', vector))
            if len(fixed) == 2:
                values.append((f'fixed_{index}_mix', fixed[0] + fixed[1]))
                values.append((f'fixed_{index}_balanced', 2**0.5 * fixed[0] + fixed[1]))
    result = []
    for name, raw in values:
        value = np.array(raw, dtype=float)
        value /= np.linalg.norm(value)
        value *= 1 if value[np.flatnonzero(abs(value) > 1e-7)[0]] > 0 else -1
        if not any(np.linalg.norm(value - previous['direction']) < 1e-7 for previous in result):
            result.append({'name': name, 'direction': value})
    return result


def empirical_common_fraction(representative_fraction=0.5, speedup=1.5):
    if not 0 < representative_fraction < 1 or not np.isfinite(speedup) or speedup <= 0:
        raise ValueError('invalid empirical timing observation')
    common = (1 / speedup - representative_fraction) / (1 - representative_fraction)
    if not 0 <= common <= 1:
        raise ValueError('observation is incompatible with nonnegative common plus k-dependent cost')
    return common


def plan(material, grid, targets=('bec', 'epsilon'), tolerance=1e-6,
         condition_limit=10.0, timesteps=(0.05, 0.10), duration_fs=6.5,
         amplitude_V_A=1e-5, measured_fraction=0.5, measured_speedup=1.5):
    if not targets or set(targets) - {'bec', 'epsilon'} or len(set(targets)) != len(targets):
        raise ValueError('targets must contain bec and/or epsilon')
    if len(timesteps) != 2 or not 0 < timesteps[0] < timesteps[1]:
        raise ValueError('two increasing positive extrapolation timesteps required')
    numeric = [tolerance, condition_limit, duration_fs, amplitude_V_A, *timesteps]
    if not np.isfinite(numeric).all() or any(v <= 0 for v in numeric):
        raise ValueError('positive finite plan parameters required')
    if condition_limit < 1:
        raise ValueError('condition limit must be at least one')
    if any(abs(duration_fs / h - round(duration_fs / h)) > 1e-8 for h in timesteps):
        raise ValueError('duration must end on both native time grids')
    validate_spec(grid)
    operations, report = inspect(material, tolerance)
    orbits = tensor_orbits(material, operations)
    dielectric = invariant_basis([op.cartesian for op in operations], symmetric=True)
    common = empirical_common_fraction(measured_fraction, measured_speedup)
    directions = candidate_directions(operations)
    rows = []
    for candidate in directions:
        direction = candidate['direction']
        subgroup = [op for op in operations if np.linalg.norm(op.cartesian @ direction - direction) < 1e-7]
        reduced = count_orbits(grid, subgroup)
        bec, epsilon = score_design(orbits, dielectric, [direction])
        full_points = int(np.prod(grid['mesh']))
        # Fallback is explicit full-BZ on the same mesh; no silent subgroup edits.
        representatives = reduced['representatives_spin_free'] if reduced['compatible'] else full_points
        relative = common + (1 - common) * representatives / full_points
        rows.append({'name': candidate['name'], 'unit_cartesian_direction': direction.tolist(),
                     'bec': bec, 'epsilon': epsilon, 'subgroup_count': len(subgroup),
                     'k_grid': reduced, 'execution_k_mode': 'reduced_candidate' if reduced['compatible'] else 'full_bz_fallback',
                     'representatives_for_cost': representatives, 'per_step_relative_cost_seed': relative})
    feasible = []
    for count in (1, 2, 3):
        for selection in itertools.combinations(range(len(rows)), count):
            selected = [rows[index] for index in selection]
            bec, epsilon = score_design(orbits, dielectric,
                                        [np.array(row['unit_cartesian_direction']) for row in selected])
            requested = [bec if target == 'bec' else epsilon for target in targets]
            if not all(r['full_rank'] and r['condition'] <= condition_limit for r in requested):
                continue
            seed = sum(row['per_step_relative_cost_seed'] for row in selected)
            feasible.append({'fields': [row['name'] for row in selected],
                             'trajectory_count': count * len(timesteps), 'direction_count': count,
                             'bec': bec, 'epsilon': epsilon,
                             'relative_cost_seed': seed,
                             'worst_target_condition': max(r['condition'] for r in requested),
                             'sum_representative_points': sum(row['representatives_for_cost'] for row in selected)})
        # The user's policy is lexicographic: once a feasible trajectory count
        # exists, larger counts are references, not competing default winners.
        if feasible:
            break
    if not feasible:
        raise ValueError('candidate directions do not meet rank and configured conditioning limits')
    feasible.sort(key=lambda item: (item['trajectory_count'], item['relative_cost_seed'], item['worst_target_condition']))
    result = {'schema': 'abacus.rt-response.plan.v1', 'material_fingerprint': material.fingerprint,
              'source': material.source, 'geometry': report, 'atom_labels': material.labels,
              'targets': list(targets), 'grid': grid, 'timesteps_fs': list(timesteps), 'duration_fs': duration_fs,
              'field_amplitude_V_A': amplitude_V_A, 'scf_thr': 1e-10,
              'selection_policy': 'full rank and conditioning eligibility; then fewest trajectories; then empirical cost; then conditioning',
              'condition_limit': condition_limit, 'condition_limit_status': 'configurable planning heuristic, not scientific acceptance',
              'cost_model': {'status': 'user_empirical_seed_not_material_calibration',
                             'observation_representative_fraction': measured_fraction,
                             'observation_speedup': measured_speedup, 'common_fraction': common},
              'candidate_pool_global_optimum_proven': False, 'direction_candidates': rows,
              'chosen': feasible[0], 'same_trajectory_count_alternatives': feasible[1:12],
              'backend_state': 'not_bound', 'scientific_acceptance': 'unassessed',
              'snapshot_contract': {'transport': 'native_memory', 'recompute_scf_per_branch': False,
                                    'first_layout': 'full_bz',
                                    'branch_layouts': ['full_bz', 'field_subgroup'],
                                    'direction_reduction_state': 'requires_native_field_subgroup_evidence'}}
    result['plan_id'] = digest(result)
    return result
