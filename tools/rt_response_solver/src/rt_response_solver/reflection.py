"""Independent native-step center reflection, then h-squared plateau extrapolation."""
import copy

import numpy as np

from .estimator import (EPSILON_0_F_M, LIMITATIONS, TARGET_OBSERVABLES,
                        _unrequested_observations, _validate_pair, _validate_targets)
from .timesteps import DEFAULT_TIME_TOLERANCE_FS


def _reflection(bundle, name, value_key, amplitude, tolerance):
    profile = bundle.metadata['identity']['field_profile']
    center = float(profile['t0_fs'])
    time = bundle.arrays[name + '_time_fs']
    values = bundle.arrays[value_key]
    stages = bundle.metadata.get('execution', {}).get('sampling', {}).get('stages', {})
    early_times = stages.get('initial', {}).get('time_fs')
    if early_times is None:
        early_times = time[:3]
    indices = []
    for t in early_times:
        nearest = int(np.argmin(abs(time - t)))
        if abs(time[nearest] - t) > tolerance:
            raise ValueError('initial sampling stage is missing a native ' + name + ' observation')
        indices.append(nearest)
    if len(set(indices)) < 2 or np.max(time[indices]) >= center:
        raise ValueError('center reflection requires at least two distinct early samples before t0')
    baseline = values[indices].mean(axis=0)
    corrected = values - baseline
    right = int(np.searchsorted(time, center))
    if right < len(time) and abs(time[right] - center) <= tolerance:
        bracket = [right, right]
        weight = 0.0
        q_center = corrected[right]
    elif right == 0 or right == len(time):
        raise ValueError('center reflection requires native observations bracketing t0; no time extrapolation')
    else:
        bracket = [right - 1, right]
        if time[right] - time[right - 1] > 4 * bundle.metadata['timestep_fs'] + tolerance:
            raise ValueError('center interpolation would bridge an unsampled interval')
        weight = (center - time[right - 1]) / (time[right] - time[right - 1])
        q_center = (1 - weight) * corrected[right - 1] + weight * corrected[right]
    reflected_time = 2 * center - time[indices]
    reflected_values = 2 * q_center - corrected[indices]
    plateau = reflected_values.mean(axis=0)
    conversion = amplitude if name == 'force' else amplitude * 1e10 * EPSILON_0_F_M
    return {
        'timestep_fs': bundle.metadata['timestep_fs'], 'center_time_fs': center,
        'center_policy': 'fixed_field_t0_linear_interpolation_on_each_native_clock',
        'baseline': baseline.tolist(), 'baseline_policy': 'own_initial_stage_constant_mean',
        'initial_time_fs': time[indices].tolist(),
        'center_bracket_time_fs': time[bracket].tolist(), 'center_right_weight': float(weight),
        'center_baseline_subtracted': q_center.tolist(),
        'native_time_fs': time.tolist(), 'native_raw': values.tolist(),
        'native_baseline_subtracted': corrected.tolist(),
        'reflected_time_fs': reflected_time.tolist(), 'reflected_values': reflected_values.tolist(),
        'reflected_samples_are_observed': False, 'reflected_samples_are_independent': False,
        'plateau_native': plateau.tolist(), 'directional_response': (plateau / conversion).tolist(),
        'plateau_policy': 'constant_mean_of_reflected_initial_window_divided_by_final_field_amplitude',
        'plateau_is_measured': False,
    }


def estimate_reflected_pair(fine, coarse, targets):
    targets = _validate_targets(targets)
    contract, mode = _validate_pair(fine, coarse, targets, DEFAULT_TIME_TOLERANCE_FS)
    profile = fine.metadata['identity']['field_profile']
    amplitude = float(np.linalg.norm(profile['amplitude_V_A']))
    direction = np.asarray(profile['amplitude_V_A']) / amplitude
    weights = contract['weights_fine_coarse']
    result = {
        'schema': 'abacus.rt-response.pair-estimate.v1',
        'identity': copy.deepcopy(fine.metadata['identity']),
        'coarse_branch': copy.deepcopy(coarse.metadata['identity']['branch']),
        'conventions': copy.deepcopy(fine.metadata['conventions']),
        'acceptance': copy.deepcopy(fine.metadata['acceptance']),
        'baseline': 'own_initial_stage_mean', 'estimator': 'reflected_constant',
        'timesteps_fs': contract['timesteps_fs'], 'kpoint_mode': mode,
        'unit_cartesian_direction': direction.tolist(), 'targets': targets,
        'observables': {}, 'unrequested_observations': {},
        'extrapolation': {'model': 'plateau_response_h = response_0 + h^2*c',
                          'weights_fine_coarse': weights,
                          'time_alignment': 'independent_t0_interpolation_then_plateau_extrapolation'},
        'limitations': list(LIMITATIONS) + [
            'Reflection assumes approximate temporal point symmetry; the plateau is predicted, not measured.',
            'No center shift is fitted; the finite initial-window field and nonadiabatic response can bias the plateau.'],
        'scientific_acceptance': 'unassessed',
    }
    for target, name, value_key in TARGET_OBSERVABLES:
        if targets is not None and target not in targets:
            if value_key in fine.arrays or value_key in coarse.arrays:
                result['unrequested_observations'][name] = _unrequested_observations(fine, coarse, name)
            continue
        if value_key not in fine.arrays:
            continue
        one = _reflection(fine, name, value_key, amplitude, contract['time_tolerance_fs'])
        two = _reflection(coarse, name, value_key, amplitude, contract['time_tolerance_fs'])
        response = weights[0] * np.array(one['directional_response']) + weights[1] * np.array(two['directional_response'])
        result['observables'][name] = {
            'fine': one, 'coarse': two,
            'fit': {'model': 'independent_reflected_plateau_constants_then_h2',
                    'directional_response': response.tolist(),
                    'directional_response_unit': 'e' if name == 'force' else 'dimensionless_chi',
                    'scientific_acceptance': 'unassessed'},
        }
    return result
