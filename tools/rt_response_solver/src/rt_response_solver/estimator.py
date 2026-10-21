"""Unconstrained h² extrapolation, explicit baselines, then static tensor recovery.

No finite-step trajectory is projected onto the full crystal group.  The
continuous field profile is checked against native E observations before it is
evaluated on each observable's actual common physical-time grid.  No time
interpolation, index alignment or extension into unobserved intervals is used.
"""
import copy
import json
from pathlib import Path

import numpy as np

from .observations import UNITS, field_profile_values, load_bundle, validate_bundle
from .timesteps import DEFAULT_TIME_TOLERANCE_FS, require_common_samples, validate_timesteps


# Fixed CODATA 2018 value, recorded as part of the estimator convention.
EPSILON_0_F_M = 8.8541878128e-12
ANALYSIS_SCHEMA = 'abacus.rt-response.analysis.v1'
COMMON_IDENTITIES = ('source', 'backend', 'binary', 'material', 'snapshot', 'physics')
TARGET_OBSERVABLES = (('bec', 'force', 'force_eV_A'),
                      ('epsilon', 'polarization', 'polarization_C_m2'))
KPOINT_MODES = ('full_bz', 'field_subgroup')
LIMITATIONS = [
    'A good field-shape fit does not certify static, linear-response or physical accuracy.',
    'Time samples are correlated; fit residuals are not independent-sample uncertainty bars.',
    'Two timesteps remove the modeled h^2 term, not timestep-independent bias or all higher-order terms.',
    'Field-amplitude, ramp-rate, k-point, basis and same-theory reference convergence remain separate checks.',
]


def _equal(first, second):
    return json.dumps(first, sort_keys=True, allow_nan=False) == json.dumps(second, sort_keys=True, allow_nan=False)


def _require_same(first, second, keys, observables=None):
    for key in keys:
        if not _equal(first['identity'][key], second['identity'][key]):
            raise ValueError('incompatible accepted identity: ' + key)
    def relevant_conventions(metadata):
        return {key: value for key, value in metadata['conventions'].items()
                if observables is None or key not in ('force', 'polarization') or key in observables}
    if not _equal(relevant_conventions(first), relevant_conventions(second)):
        raise ValueError('incompatible observable conventions')
    if first['acceptance']['evidence_kind'] != second['acceptance']['evidence_kind']:
        raise ValueError('cannot mix synthetic, historical and backend-observed evidence')


def _validate_targets(targets):
    if targets is not None and (not isinstance(targets, (tuple, list)) or not targets
            or any(target not in ('bec', 'epsilon') for target in targets)
            or len(set(targets)) != len(targets)):
        raise ValueError('analysis targets must be a nonempty list of distinct bec and/or epsilon')
    return list(targets) if targets is not None else None


def _native_mode(metadata):
    """Read the native declaration without certifying its k-map or reduction."""
    layout = metadata.get('native_layout')
    declared = metadata.get('execution', {}).get('kpoint_mode')
    if layout is None:
        if declared is not None or metadata.get('native_protocol') == 'abacus.rt-response.worker.v2':
            raise ValueError('native kpoint_mode requires native layout evidence')
        return None
    if not isinstance(layout, dict) or layout.get('effective_mode') not in KPOINT_MODES:
        raise ValueError('native layout requires a supported effective kpoint_mode')
    mode = layout['effective_mode']
    if declared is not None and declared != mode:
        raise ValueError('execution kpoint_mode differs from native layout evidence')
    if ('requested_mode' in layout and layout['requested_mode'] != mode
            or 'branch_layout_id' not in layout
            or not _equal(layout['branch_layout_id'], metadata['identity']['layout'])
            or layout.get('branch_id') != metadata['identity']['branch']['id']):
        raise ValueError('native layout mode evidence differs from accepted branch/layout identity')
    return mode


def _consistent_mode(pair_estimates, declared=None):
    if declared is not None and declared not in KPOINT_MODES:
        raise ValueError('analysis kpoint_mode must be full_bz or field_subgroup')
    modes = {estimate.get('kpoint_mode') for estimate in pair_estimates}
    if len(modes) != 1 or not modes <= {None, *KPOINT_MODES}:
        raise ValueError('tensor analysis cannot mix different or unknown native kpoint_mode families')
    actual = next(iter(modes))
    if declared is not None and actual != declared:
        raise ValueError('analysis kpoint_mode differs from native pair evidence')
    return actual


def _validate_pair(fine, coarse, targets, time_tolerance_fs):
    validate_bundle(fine)
    validate_bundle(coarse)
    first, second = fine.metadata, coarse.metadata
    required = None if targets is None else [name for target, name, _ in TARGET_OBSERVABLES if target in targets]
    _require_same(first, second, COMMON_IDENTITIES + ('field_profile', 'layout'), required)
    branch_fine = dict(first['identity']['branch'])
    branch_coarse = dict(second['identity']['branch'])
    if branch_fine.pop('id') == branch_coarse.pop('id') or not _equal(branch_fine, branch_coarse):
        raise ValueError('h^2 pair requires distinct branches of the same direction family and mother snapshot')
    contract = validate_timesteps((first['timestep_fs'], second['timestep_fs']),
                                  time_tolerance_fs=time_tolerance_fs)
    mode = _native_mode(first)
    if mode != _native_mode(second):
        raise ValueError('h^2 pair cannot mix different or unknown native kpoint_mode families')
    for target, name, key in TARGET_OBSERVABLES:
        if targets is not None and target not in targets:
            continue
        if targets is not None and (key not in fine.arrays or key not in coarse.arrays):
            raise ValueError('requested ' + target + ' target requires ' + name + ' observations in both h branches')
        if (key in fine.arrays) != (key in coarse.arrays):
            raise ValueError('h^2 pair must contain the same observables')
    polarization_requested = targets is None or 'epsilon' in targets
    if polarization_requested and ('native_berry' in first or 'native_berry' in second):
        for key in ('format', 'link_order', 'unit_conversion'):
            if first.get('native_berry', {}).get(key) != second.get('native_berry', {}).get(key):
                raise ValueError('incompatible native Berry convention: ' + key)
    quantum_key = 'polarization_quantum_C_m2'
    if polarization_requested and (quantum_key in fine.arrays or quantum_key in coarse.arrays):
        if (quantum_key not in fine.arrays or quantum_key not in coarse.arrays
                or not np.allclose(fine.arrays[quantum_key], coarse.arrays[quantum_key], rtol=1e-10, atol=1e-14)):
            raise ValueError('h^2 pair requires the same native polarization lattice quanta')
    if np.linalg.norm(first['identity']['field_profile']['amplitude_V_A']) <= 0:
        raise ValueError('a driven pair requires a nonzero Cartesian field vector')
    return contract, mode


def _validate_zero(driven, zero, targets):
    validate_bundle(zero)
    required = None if targets is None else [name for target, name, _ in TARGET_OBSERVABLES if target in targets]
    _require_same(driven.metadata, zero.metadata, COMMON_IDENTITIES + ('layout',), required)
    if _native_mode(driven.metadata) != _native_mode(zero.metadata):
        raise ValueError('matched zero requires the same native kpoint_mode evidence')
    if driven.metadata['timestep_fs'] != zero.metadata['timestep_fs']:
        raise ValueError('matched zero must have the same timestep')
    profile = zero.metadata['identity']['field_profile']
    driven_profile = driven.metadata['identity']['field_profile']
    for key in ('kind', 'rate_fs_inv', 't0_fs'):
        if profile[key] != driven_profile[key]:
            raise ValueError('matched zero has different continuous time-profile settings')
    if np.any(np.asarray(profile['amplitude_V_A']) != 0):
        raise ValueError('matched-zero control has nonzero field')


def _common_indices(clocks, tolerance):
    """Intersect actual timestamps. The first (coarse) clock is the reference."""
    common = np.array(clocks[0], copy=True)
    indices = [np.arange(len(common))]
    for clock in clocks[1:]:
        insertion = np.searchsorted(clock, common)
        right = np.clip(insertion, 0, len(clock) - 1)
        left = np.clip(insertion - 1, 0, len(clock) - 1)
        nearest = np.where(abs(clock[left] - common) < abs(clock[right] - common), left, right)
        valid = abs(clock[nearest] - common) <= tolerance
        common = common[valid]
        indices = [previous[valid] for previous in indices]
        indices.append(nearest[valid])
    if any(len(np.unique(index)) != len(index) for index in indices):
        raise ValueError('time tolerance makes native timestamp matching ambiguous')
    return common, indices


def _initial(bundle, value_key, time_key, tolerance):
    key = 'initial_' + value_key
    if key in bundle.arrays:
        return bundle.arrays[key], 'explicit_accepted_initial_value'
    time = bundle.arrays[time_key]
    if time[0] > tolerance:
        raise ValueError('initial baseline requires an accepted initial value or a native t=0 sample')
    return bundle.arrays[value_key][0], 'native_t0_observation'


def _fit(field_scalar, values, amplitude, name):
    normalized = field_scalar / amplitude
    design = np.column_stack([np.ones(len(normalized)), normalized])
    flat = values.reshape(len(values), -1)
    coefficients, _, rank, singular = np.linalg.lstsq(design, flat, rcond=None)
    if rank != 2:
        raise ValueError('field-shape fit cannot distinguish intercept from response')
    fitted = (design @ coefficients).reshape(values.shape)
    residual = values - fitted
    output_shape = values.shape[1:]
    slope = coefficients[1].reshape(output_shape) / amplitude
    response = slope if name == 'force' else slope / (1e10 * EPSILON_0_F_M)
    centered = values - values.mean(axis=0)
    total = np.sum(centered**2, axis=0)
    residual_sum = np.sum(residual**2, axis=0)
    r2 = np.empty(output_shape, dtype=object)
    resolved = total > np.finfo(float).tiny
    r2[resolved] = 1 - residual_sum[resolved] / total[resolved]
    r2[~resolved] = None
    return {
        'model': 'intercept + slope * continuous_field_along_declared_unit_direction',
        'intercept': coefficients[0].reshape(output_shape).tolist(),
        'slope_native': slope.tolist(),
        'slope_native_unit': 'e' if name == 'force' else '(C/m^2)/(V/angstrom)',
        'directional_response': response.tolist(),
        'directional_response_unit': 'e' if name == 'force' else 'dimensionless_chi',
        'predicted': fitted.tolist(), 'residual': residual.tolist(),
        'residual_rms': np.sqrt(np.mean(residual**2, axis=0)).tolist(),
        'residual_max_abs': np.max(abs(residual), axis=0).tolist(),
        'r2': r2.tolist(), 'design_rank': int(rank),
        'normalized_design_condition': float(singular[0] / singular[-1]),
        'uncertainty': 'not_estimated_from_correlated_time_samples',
        'scientific_acceptance': 'unassessed',
    }


def _unrequested_observations(fine, coarse, name):
    """Retain each native curve without running an unrequested fit or baseline."""
    result = {'fit_state': 'not_requested', 'fine': {}, 'coarse': {}}
    for label, bundle in (('fine', fine), ('coarse', coarse)):
        for key, value in bundle.arrays.items():
            if key.startswith(name + '_') or key.startswith('initial_' + name + '_'):
                result[label][key] = {'values': value.tolist(), 'unit': UNITS[key]}
    return result


def estimate_pair(fine, coarse, baseline='initial', zero_fine=None, zero_coarse=None,
                  window_fs=None, time_tolerance_fs=DEFAULT_TIME_TOLERANCE_FS,
                  targets=None):
    """Extrapolate accepted same-mother h^2 branches before any static symmetry.

    The default baseline is a per-branch constant initial observable. ``raw``
    retains absolute observables; ``matched_zero`` is explicit and optional.
    Both the raw and corrected curves are returned. Only physically coincident
    samples are compared; native points outside the intersection stay in bundles.
    Explicit ``targets`` selects the observations required for extrapolation and
    fitting. Extra native observations are retained separately without imposing
    their clock, baseline or fit requirements on the requested responses.
    """
    targets = _validate_targets(targets)
    contract, mode = _validate_pair(fine, coarse, targets, time_tolerance_fs)
    if baseline not in ('initial', 'raw', 'matched_zero'):
        raise ValueError('baseline must be initial, raw or matched_zero')
    time_tolerance_fs = contract['time_tolerance_fs']
    if baseline == 'matched_zero':
        if zero_fine is None or zero_coarse is None:
            raise ValueError('matched_zero requires both same-timestep controls')
        _validate_zero(fine, zero_fine, targets)
        _validate_zero(coarse, zero_coarse, targets)
    elif zero_fine is not None or zero_coarse is not None:
        raise ValueError('zero controls are used only with the explicit matched_zero baseline')
    if window_fs is not None:
        if len(window_fs) != 2 or not np.isfinite(window_fs).all() or not 0 <= window_fs[0] < window_fs[1]:
            raise ValueError('window_fs requires two increasing finite physical times')
    hf, hc = contract['timesteps_fs']
    denominator = hc**2 - hf**2
    profile = fine.metadata['identity']['field_profile']
    amplitude = float(np.linalg.norm(profile['amplitude_V_A']))
    direction = np.array(profile['amplitude_V_A']) / amplitude
    result = {
        'schema': 'abacus.rt-response.pair-estimate.v1',
        'identity': copy.deepcopy(fine.metadata['identity']),
        'coarse_branch': copy.deepcopy(coarse.metadata['identity']['branch']),
        'conventions': copy.deepcopy(fine.metadata['conventions']),
        'acceptance': copy.deepcopy(fine.metadata['acceptance']),
        'baseline': baseline, 'timesteps_fs': [hf, hc],
        'sampling_contract_fine_coarse': [copy.deepcopy(bundle.metadata.get('execution', {}).get('sampling'))
                                          for bundle in (fine, coarse)],
        'kpoint_mode': mode,
        'kpoint_mode_evidence': 'native_layout_declaration_not_reverified' if mode else 'not_declared',
        'targets': targets,
        'extrapolation': {'model': 'q_h(t)=q_0(t)+h^2*c(t)',
                          'weights_fine_coarse': contract['weights_fine_coarse'],
                          'time_alignment': 'native_timestamp_intersection_no_interpolation',
                          'time_tolerance_fs': time_tolerance_fs,
                          'symmetry_applied_to_finite_h': False},
        'unit_cartesian_direction': direction.tolist(),
        'epsilon_0_F_m': EPSILON_0_F_M,
        'epsilon_0_reference': 'fixed CODATA 2018 value',
        'observables': {}, 'unrequested_observations': {}, 'limitations': list(LIMITATIONS),
        'scientific_acceptance': 'unassessed',
    }
    for target, name, value_key in TARGET_OBSERVABLES:
        if targets is not None and target not in targets:
            if value_key in fine.arrays or value_key in coarse.arrays:
                result['unrequested_observations'][name] = _unrequested_observations(fine, coarse, name)
            continue
        if value_key not in fine.arrays:
            continue
        time_key = name + '_time_fs'
        clocks = [coarse.arrays[time_key], fine.arrays[time_key]]
        if baseline == 'matched_zero':
            if value_key not in zero_coarse.arrays or value_key not in zero_fine.arrays:
                raise ValueError('matched-zero control is missing ' + name)
            clocks.extend([zero_coarse.arrays[time_key], zero_fine.arrays[time_key]])
        time, indices = _common_indices(clocks, time_tolerance_fs)
        valid = np.ones(len(time), dtype=bool)
        all_bundles = [coarse, fine]
        if baseline == 'matched_zero':
            all_bundles.extend([zero_coarse, zero_fine])
        # The analytic profile is never used to fill an unobserved field interval.
        for bundle in all_bundles:
            field_clock = bundle.arrays['field_time_fs']
            valid &= (time >= field_clock[0] - time_tolerance_fs) & (time <= field_clock[-1] + time_tolerance_fs)
        if window_fs is not None:
            valid &= (time >= window_fs[0]) & (time <= window_fs[1])
        time = time[valid]
        indices = [index[valid] for index in indices]
        require_common_samples(time, name)
        raw_coarse = coarse.arrays[value_key][indices[0]]
        raw_fine = fine.arrays[value_key][indices[1]]
        if baseline == 'initial':
            bf, bf_source = _initial(fine, value_key, time_key, time_tolerance_fs)
            bc, bc_source = _initial(coarse, value_key, time_key, time_tolerance_fs)
            base_fine = np.broadcast_to(bf, raw_fine.shape)
            base_coarse = np.broadcast_to(bc, raw_coarse.shape)
            baseline_sources = [bf_source, bc_source]
        elif baseline == 'matched_zero':
            base_coarse = zero_coarse.arrays[value_key][indices[2]]
            base_fine = zero_fine.arrays[value_key][indices[3]]
            baseline_sources = [zero_fine.metadata['identity']['branch'], zero_coarse.metadata['identity']['branch']]
        else:
            base_fine = np.zeros_like(raw_fine)
            base_coarse = np.zeros_like(raw_coarse)
            baseline_sources = ['no_subtraction', 'no_subtraction']
        corrected_fine = raw_fine - base_fine
        corrected_coarse = raw_coarse - base_coarse
        extrapolated = (hc**2 * corrected_fine - hf**2 * corrected_coarse) / denominator
        error_coefficient = (corrected_coarse - corrected_fine) / denominator
        scalar_field = field_profile_values(profile, time) @ direction
        fit = _fit(scalar_field, extrapolated, amplitude, name)
        fit['window_fs'] = [float(time[0]), float(time[-1])]
        result['observables'][name] = {
            'time_fs': time.tolist(), 'raw_fine': raw_fine.tolist(), 'raw_coarse': raw_coarse.tolist(),
            'baseline_fine': base_fine.tolist(), 'baseline_coarse': base_coarse.tolist(),
            'baseline_sources_fine_coarse': baseline_sources,
            'corrected_fine': corrected_fine.tolist(), 'corrected_coarse': corrected_coarse.tolist(),
            'extrapolated_unconstrained': extrapolated.tolist(),
            'finite_h_error_coefficient': error_coefficient.tolist(),
            'finite_h_error_coefficient_unit': ('eV/angstrom/fs^2' if name == 'force' else 'C/m^2/fs^2'),
            'scalar_field_V_A': scalar_field.tolist(), 'fit': fit,
            'native_sample_counts_fine_coarse': [len(clocks[1]), len(clocks[0])],
            'retained_common_samples': len(time),
            'dropped_native_samples_fine_coarse': [len(clocks[1]) - len(time), len(clocks[0]) - len(time)],
            'field_fraction_range': [float(scalar_field.min() / amplitude), float(scalar_field.max() / amplitude)],
            'unobserved_plateau_filled': False,
        }
    return result


def _tensor_result(directions, responses, basis_blocks, atom_count=None):
    from .planner import response_design

    direction_rank = int(np.linalg.matrix_rank(directions))
    output_shape = responses.shape[1:]
    minimum = np.linalg.lstsq(directions, responses.reshape(len(directions), -1), rcond=None)[0]
    minimum = minimum.reshape((3,) + output_shape)
    minimum = np.moveaxis(minimum, 0, -1)
    reconstructed = np.zeros_like(minimum)
    blocks = []
    for indices, basis in basis_blocks:
        design = response_design(basis, directions)
        observed = responses if atom_count is None else responses[:, indices, :]
        values, _, rank, singular = np.linalg.lstsq(design, observed.ravel(), rcond=None)
        if rank != design.shape[1]:
            raise ValueError('directions do not identify all symmetry-allowed tensor components')
        tensors = np.einsum('...p,p->...', basis, values)
        if atom_count is None:
            reconstructed = tensors
        else:
            reconstructed[indices] = tensors
        blocks.append({'atom_indices': indices, 'dimension': design.shape[1], 'rank': int(rank),
                       'condition': float(singular[0] / singular[-1]) if len(singular) else None,
                       'coefficients': values.tolist()})
    if atom_count is None:
        predicted = np.einsum('ij,rj->ri', reconstructed, directions)
    else:
        predicted = np.einsum('aij,rj->rai', reconstructed, directions)
    residual = responses - predicted
    result = {
        'index_convention': 'force_or_polarization_index_first__electric_field_index_second',
        'unconstrained_directional_response': responses.tolist(),
        'direction_rank': direction_rank,
        'unconstrained_tensor': minimum.tolist() if direction_rank == 3 else None,
        'minimum_norm_tensor_in_measured_subspace': minimum.tolist(),
        'minimum_norm_is_unique_full_tensor': direction_rank == 3,
        'symmetry_reconstructed_tensor': reconstructed.tolist(),
        'recovery': 'least_squares_static_symmetry_basis_after_unconstrained_h2_extrapolation',
        'symmetry_blocks': blocks,
        'predicted_directional_response': predicted.tolist(),
        'directional_residual': residual.tolist(),
        'directional_residual_rms': float(np.sqrt(np.mean(residual**2))),
        'symmetry_correction_frobenius': float(np.linalg.norm(reconstructed - minimum)) if direction_rank == 3 else None,
        'neutrality_or_acoustic_sum_rule_enforced': False,
    }
    if atom_count is not None:
        result['unconstrained_neutrality_sum_e'] = minimum.sum(axis=0).tolist() if direction_rank == 3 else None
        result['symmetry_reconstructed_neutrality_sum_e'] = reconstructed.sum(axis=0).tolist()
    return result


def _requested_targets(targets, pair_estimates):
    targets = _validate_targets(targets)
    if targets is None:
        targets = [target for target, observable in (('bec', 'force'), ('epsilon', 'polarization'))
                   if any(observable in pair['observables'] for pair in pair_estimates)]
    _validate_targets(targets)
    for target, observable in (('bec', 'force'), ('epsilon', 'polarization')):
        if target in targets and not any(observable in pair['observables'] for pair in pair_estimates):
            raise ValueError('requested ' + target + ' target requires ' + observable + ' observations')
    return list(targets)


def recover_tensors(pair_estimates, orbits, dielectric_basis, atom_count=None, targets=None):
    """Use planner tensor_orbits/invariant_basis, never species averaging.

    BEC basis blocks need not be symmetric. A symmetric clamped-ion dielectric
    basis is explicit input. No neutrality rule is imposed. With fewer than
    three independent directions, a full unconstrained tensor is unavailable;
    the minimum-norm measured-subspace object is labeled separately. ``targets``
    selects tensor recovery only, preserving all input pair observations.
    """
    if not pair_estimates:
        raise ValueError('at least one pair estimate is required')
    targets = _requested_targets(targets, pair_estimates)
    mode = _consistent_mode(pair_estimates)
    required = [name for target, name, _ in TARGET_OBSERVABLES if target in targets]
    first = pair_estimates[0]
    for estimate in pair_estimates:
        _require_same(first, estimate, COMMON_IDENTITIES, required)
        if estimate['schema'] != 'abacus.rt-response.pair-estimate.v1':
            raise ValueError('unsupported pair estimate schema')
        if estimate['baseline'] != first['baseline']:
            raise ValueError('tensor recovery cannot mix baseline estimators')
    directions = np.array([pair['unit_cartesian_direction'] for pair in pair_estimates])
    result = {'schema': 'abacus.rt-response.tensors.v1',
              'identity': {key: copy.deepcopy(first['identity'][key]) for key in COMMON_IDENTITIES},
              'directions': directions.tolist(), 'targets': targets, 'kpoint_mode': mode,
              'scientific_acceptance': 'unassessed',
              'limitations': list(LIMITATIONS) + ['Static crystal symmetry must also be valid for the electronic state.']}
    force_pairs = [pair for pair in pair_estimates if 'force' in pair['observables']]
    if 'bec' in targets:
        force_directions = np.array([pair['unit_cartesian_direction'] for pair in force_pairs])
        values = np.array([pair['observables']['force']['fit']['directional_response'] for pair in force_pairs])
        count = values.shape[1] if atom_count is None else atom_count
        covered = [atom for orbit in orbits for atom in orbit['indices']]
        if len(covered) != count or sorted(covered) != list(range(count)):
            raise ValueError('symmetry orbits must cover every atom exactly once')
        blocks = []
        for orbit in orbits:
            basis = np.asarray(orbit['basis'], dtype=float)
            if basis.shape[:3] != (len(orbit['indices']), 3, 3) or basis.ndim != 4 or not np.isfinite(basis).all():
                raise ValueError('invalid atom-mapped tensor basis')
            blocks.append((orbit['indices'], basis))
        result['bec'] = _tensor_result(force_directions, values, blocks, count)
        result['bec']['unit'] = 'e'
    polarization_pairs = [pair for pair in pair_estimates if 'polarization' in pair['observables']]
    if 'epsilon' in targets:
        polar_directions = np.array([pair['unit_cartesian_direction'] for pair in polarization_pairs])
        values = np.array([pair['observables']['polarization']['fit']['directional_response'] for pair in polarization_pairs])
        basis = np.asarray(dielectric_basis, dtype=float)
        if basis.ndim != 3 or basis.shape[:2] != (3, 3) or not np.isfinite(basis).all():
            raise ValueError('invalid dielectric invariant basis')
        result['chi'] = _tensor_result(polar_directions, values, [(None, basis)])
        result['chi']['unit'] = 'dimensionless'
        result['epsilon_infinity'] = (np.eye(3) + np.array(result['chi']['symmetry_reconstructed_tensor'])).tolist()
        result['dielectric_scope'] = 'clamped_ion_electronic_relative_permittivity'
    return result


def analyze_manifest(path):
    """Offline CLI entry; paths are relative to the explicit analysis manifest."""
    path = Path(path).resolve()
    manifest = json.loads(path.read_text(encoding='utf-8'))
    if manifest['schema'] != ANALYSIS_SCHEMA or not manifest.get('pairs'):
        raise ValueError('analysis manifest requires schema and nonempty pairs')
    requested = _validate_targets(manifest.get('targets'))
    method = manifest.get('estimator', 'trajectory_field_fit')
    if method not in ('trajectory_field_fit', 'reflected_constant'):
        raise ValueError('analysis estimator must be trajectory_field_fit or reflected_constant')
    if method == 'reflected_constant' and (
            manifest.get('baseline', 'initial') != 'initial' or manifest.get('window_fs') is not None):
        raise ValueError('reflected_constant uses its own initial-stage baseline and center; no trajectory fit window')
    estimates = []
    for pair in manifest['pairs']:
        bundles = {key: load_bundle(path.parent / pair[key]) if pair.get(key) else None
                   for key in ('fine', 'coarse', 'zero_fine', 'zero_coarse')}
        if bundles['fine'] is None or bundles['coarse'] is None:
            raise ValueError('each analysis pair requires fine and coarse observation bundles')
        if method == 'reflected_constant':
            if bundles['zero_fine'] is not None or bundles['zero_coarse'] is not None:
                raise ValueError('reflected_constant does not silently use matched-zero trajectories')
            from .reflection import estimate_reflected_pair
            estimates.append(estimate_reflected_pair(bundles['fine'], bundles['coarse'], requested))
        else:
            estimates.append(estimate_pair(**bundles, baseline=manifest.get('baseline', 'initial'),
                                           window_fs=manifest.get('window_fs'), targets=requested))
    targets = _requested_targets(requested, estimates)
    required = [name for target, name, _ in TARGET_OBSERVABLES if target in targets]
    for estimate in estimates[1:]:
        _require_same(estimates[0], estimate, COMMON_IDENTITIES, required)
    mode = _consistent_mode(estimates, manifest.get('kpoint_mode'))
    result = {'schema': 'abacus.rt-response.report.v1', 'analysis_manifest': str(path),
              'estimator': method,
              'pair_estimates': estimates, 'targets': targets, 'scientific_acceptance': 'unassessed',
              'kpoint_mode': mode,
              'evidence_kind': estimates[0]['acceptance']['evidence_kind'],
              'limitations': list(LIMITATIONS)}
    geometry = manifest.get('geometry')
    if geometry:
        from .material import read_material
        from .symmetry import inspect, invariant_basis, tensor_orbits
        material = read_material(path.parent / geometry['material_path'])
        if any(pair['identity']['material']['fingerprint'] != material.fingerprint for pair in estimates):
            raise ValueError('analysis geometry fingerprint differs from accepted material identity')
        if any(pair['identity']['material']['atom_labels'] != material.labels for pair in estimates):
            raise ValueError('analysis geometry atom order differs from accepted observations')
        operations, report = inspect(material, geometry.get('tolerance_A', 1e-6))
        result['geometry'] = report
        orbits = tensor_orbits(material, operations) if 'bec' in targets else []
        dielectric_basis = (invariant_basis([op.cartesian for op in operations], symmetric=True)
                            if 'epsilon' in targets else None)
        result['tensors'] = recover_tensors(estimates, orbits, dielectric_basis,
                                            len(material.types), targets=targets)
        from .bec_output import finalize_bec
        finalize_bec(result['tensors'], material, orbits, manifest.get('asr', 'uniform'))
    else:
        result['tensor_state'] = 'not_reconstructed_without_explicit_material_geometry'
    return result
