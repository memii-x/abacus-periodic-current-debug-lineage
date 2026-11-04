"""Engineering comparison of full/reduced native RT observation branches.

``compare_observations(full, reduced)`` accepts ObservationBundle objects or
their saved JSON paths. This is a same-timestep comparison, not an h² pair:
branch/family identities must differ; source, backend, binary, mother snapshot,
material, physical settings and continuous field must match. Native layout
identities may differ. No timestamp interpolation, intersection or extension is
performed. The report measures numerical differences; it never certifies static
response accuracy, speedup, successful k reduction or scientific acceptance.

Polarization requires explicit native raw P, continuous P, integer branch shifts
and lattice quanta on both inputs. Raw and initial-baseline differences are
separate products. A further labeled view aligns only the nearest *constant
integer quantum* in the initial P difference, keeping its noninteger remainder.
No per-frame fit, correlation rescaling or subtraction of a force/charge sum is
performed. Original bundles are not changed.
"""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np

from .observations import ObservationBundle, load_bundle, validate_bundle


SCHEMA = 'abacus.rt-response.native-comparison.v1'
PHYSICAL_IDENTITIES = ('source', 'backend', 'binary', 'material', 'snapshot',
                       'physics', 'field_profile')
POLAR_DIAGNOSTICS = ('polarization_native_C_m2', 'polarization_branch_shift',
                     'polarization_quantum_C_m2')


def _same(first, second):
    return json.dumps(first, sort_keys=True, allow_nan=False) == json.dumps(second, sort_keys=True, allow_nan=False)


def _load(value):
    if isinstance(value, ObservationBundle):
        return validate_bundle(value), {'kind': 'in_memory_bundle'}
    if isinstance(value, (str, Path)):
        path = Path(value).resolve()
        bundle = load_bundle(path)
        return bundle, {'kind': 'saved_observation_bundle', 'path': str(path),
                        'json_sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
    raise TypeError('comparison inputs must be ObservationBundle objects or JSON paths')


def _clock(reference, candidate, tolerance, name):
    if reference.shape != candidate.shape:
        raise ValueError('different native sample inventories for ' + name + '; no interpolation or trimming allowed')
    error = float(np.max(abs(candidate - reference)))
    if error > tolerance:
        raise ValueError('different physical timestamps for ' + name + '; no index alignment allowed')
    return {'samples': len(reference), 'reference_time_fs': reference.tolist(),
            'candidate_time_fs': candidate.tolist(), 'max_abs_time_difference_fs': error,
            'timestamps_exactly_equal': bool(np.array_equal(reference, candidate)),
            'alignment': 'same_ordered_native_timestamp_inventory_within_declared_tolerance',
            'interpolation_or_trimming': False}


def _metrics(reference, candidate, unit, time_fs=None):
    difference = candidate - reference
    reference_l2 = float(np.linalg.norm(reference.ravel()))
    candidate_l2 = float(np.linalg.norm(candidate.ravel()))
    error_l2 = float(np.linalg.norm(difference.ravel()))
    reference_peak = float(np.max(abs(reference)))
    maximum = float(np.max(abs(difference)))
    result = {'unit': unit, 'difference_sign': 'candidate_minus_reference',
              'max_abs': maximum, 'rms': float(np.sqrt(np.mean(difference**2))),
              'l2_difference': error_l2, 'reference_l2': reference_l2,
              'candidate_l2': candidate_l2, 'reference_peak_abs': reference_peak,
              'relative_l2_to_reference': error_l2 / reference_l2 if reference_l2 > 0 else None,
              'relative_max_to_reference_peak': maximum / reference_peak if reference_peak > 0 else None,
              'relative_scale': 'observed_reference_norm_only_not_a_physical_resolution_or_acceptance_threshold'}
    if time_fs is not None:
        result['per_component_max_abs'] = np.max(abs(difference), axis=0).tolist()
        result['per_component_rms'] = np.sqrt(np.mean(difference**2, axis=0)).tolist()
        where = np.unravel_index(int(np.argmax(abs(difference))), difference.shape)
        result['max_abs_location'] = {'time_fs': float(time_fs[where[0]]),
                                      'native_sample_index': int(where[0]),
                                      'component_indices': [int(value) for value in where[1:]]}
    return result


def _initial(bundle, value_key, clock_key, tolerance):
    initial_key = 'initial_' + value_key
    if initial_key in bundle.arrays:
        return bundle.arrays[initial_key], 'explicit_accepted_initial_value'
    if bundle.arrays[clock_key][0] > tolerance:
        raise ValueError('comparison needs an accepted initial value or native t=0 for ' + value_key)
    return bundle.arrays[value_key][0], 'native_t0_observation'


def _input_evidence(bundle, descriptor):
    metadata = bundle.metadata
    return {**descriptor,
            'branch': copy.deepcopy(metadata['identity']['branch']),
            'native_layout_identity': copy.deepcopy(metadata['identity']['layout']),
            'native_layout_evidence': {key: copy.deepcopy(value) for key, value in metadata.items()
                                       if 'layout' in key.lower()},
            'native_protocol': metadata.get('native_protocol'),
            'sampling_contract': copy.deepcopy(metadata.get('execution', {}).get('sampling')),
            'native_endpoint_source': {key: copy.deepcopy(value) for key, value in metadata.get('native_endpoints', {}).items()
                                       if key in ('format', 'path', 'sha256', 'electronic_step',
                                                  'force_electronic_step', 'accepted_source_version')},
            'native_berry_source': {key: copy.deepcopy(value) for key, value in metadata.get('native_berry', {}).items()
                                    if key in ('format', 'path', 'sha256', 'link_order', 'branch_unwrap',
                                               'branch_assumption', 'maximum_fractional_step_guard',
                                               'observation_electronic_step', 'tracking_sample_count',
                                               'observation_sampling', 'native_berry_evaluation_reduced',
                                               'branch_diagnostics', 'continuity_does_not_certify_sampling_sufficient')},
            'acceptance': copy.deepcopy(metadata['acceptance'])}


def _polarization(reference, candidate, initial_reference, initial_candidate, time_fs):
    for role, bundle in (('reference', reference), ('candidate', candidate)):
        if any(key not in bundle.arrays for key in POLAR_DIAGNOSTICS):
            raise ValueError(role + ' polarization has unknown native lattice quantum/branch evidence')
    quanta = reference.arrays['polarization_quantum_C_m2']
    other_quanta = candidate.arrays['polarization_quantum_C_m2']
    if not np.allclose(quanta, other_quanta, rtol=1e-10, atol=1e-14):
        raise ValueError('different native polarization lattice quanta; no guessed rebasing allowed')
    for key in ('format', 'link_order', 'unit_conversion'):
        if not _same(reference.metadata.get('native_berry', {}).get(key),
                     candidate.metadata.get('native_berry', {}).get(key)):
            raise ValueError('different native Berry convention: ' + key)
    initial_difference = initial_candidate - initial_reference
    fractional = initial_difference @ np.linalg.inv(quanta)
    integer = np.rint(fractional)
    remainder = fractional - integer
    # A half-quantum tie has no unique nearest branch. Do not choose based on
    # NumPy rounding parity or fit a different branch independently per frame.
    if np.any(abs(abs(remainder) - 0.5) <= 1e-10):
        raise ValueError('initial polarization branch is ambiguous at half a lattice quantum')
    translation = integer @ quanta
    aligned = candidate.arrays['polarization_C_m2'] - translation
    return {
        'quantum_vectors_C_m2_rows': quanta.tolist(),
        'quantum_equality_tolerance': {'relative': 1e-10, 'absolute_C_m2': 1e-14},
        'raw_input_closure': 'validated_continuous_P_equals_native_P_plus_integer_shift_times_quanta',
        'initial_difference_in_lattice_quanta': fractional.tolist(),
        'nearest_constant_integer_quantum_translation': integer.tolist(),
        'candidate_constant_translation_subtracted_C_m2': translation.tolist(),
        'initial_noninteger_remainder_in_lattice_quanta': remainder.tolist(),
        'initial_noninteger_difference_retained_C_m2': (initial_difference - translation).tolist(),
        'alignment_assumption': 'nearest_constant_initial_quantum_only; a different initial physical state is not ruled out',
        'alignment_certifies_physical_equivalence': False,
        'raw_continuous_metrics_are_branch_dependent': True,
        'initial_baseline_response_invariant_to_constant_quantum_offset': True,
        'initial_quantum_aligned_raw': {
            'difference': (aligned - reference.arrays['polarization_C_m2']).tolist(),
            'metrics': _metrics(reference.arrays['polarization_C_m2'], aligned, 'C/m^2', time_fs)},
        'native_branch_dependent_raw': {
            'difference': (candidate.arrays['polarization_native_C_m2']
                           - reference.arrays['polarization_native_C_m2']).tolist(),
            'metrics': _metrics(reference.arrays['polarization_native_C_m2'],
                                candidate.arrays['polarization_native_C_m2'], 'C/m^2', time_fs)},
        'integer_branch_shift_difference': (candidate.arrays['polarization_branch_shift']
                                             - reference.arrays['polarization_branch_shift']).tolist(),
    }


def compare_observations(reference, candidate, *, time_tolerance_fs=1e-9,
                         field_rtol=0.0, field_atol_V_A=0.0):
    """Compare same-h native branches without relaxing extrapolation identities.

    ``reference`` is normally the full-BZ branch; ``candidate`` is normally its
    reduced-k counterpart. Both can be in-memory bundles or saved JSON paths.
    Native clocks must have the same ordered sample inventory, each timestamp
    within ``time_tolerance_fs``; no samples are interpolated or discarded.
    Native Cartesian E must agree exactly by default. Optional explicit E
    encoding tolerances are reported and cannot establish scientific accuracy.

    Raw, initial-value and independently initial-baseline-corrected differences
    are always reported. P additionally has a labeled constant-integer quantum
    alignment; no noninteger initial error is subtracted from that raw view.
    Relative norms are null for a zero reference scale and are never thresholds.
    The function returns JSON-compatible data and does not write or mutate inputs.
    """
    full, full_descriptor = _load(reference)
    reduced, reduced_descriptor = _load(candidate)
    first, second = full.metadata, reduced.metadata
    for key in PHYSICAL_IDENTITIES:
        if not _same(first['identity'][key], second['identity'][key]):
            raise ValueError('incompatible full/reduced physical identity: ' + key)
    timestep_fs = float(first['timestep_fs'])
    if timestep_fs != float(second['timestep_fs']):
        raise ValueError('full/reduced comparison requires the same physical propagation timestep')
    if not _same(first['conventions'], second['conventions']):
        raise ValueError('different force/polarization observable conventions')
    if first['acceptance']['evidence_kind'] != second['acceptance']['evidence_kind']:
        raise ValueError('cannot mix synthetic, historical and backend-observed comparison evidence')
    branch_full = first['identity']['branch']
    branch_reduced = second['identity']['branch']
    if (branch_full['id'] == branch_reduced['id']
            or branch_full['family_id'] == branch_reduced['family_id']):
        raise ValueError('full/reduced modes require distinct branch and h^2-family identities')
    if (not np.isfinite([time_tolerance_fs, field_rtol, field_atol_V_A]).all()
            or min(time_tolerance_fs, field_rtol, field_atol_V_A) < 0
            or time_tolerance_fs >= timestep_fs * 1e-4):
        raise ValueError('comparison tolerances must be finite, nonnegative and small relative to timestep')
    field_clock = _clock(full.arrays['field_time_fs'], reduced.arrays['field_time_fs'],
                         time_tolerance_fs, 'field')
    full_field, reduced_field = full.arrays['field_V_A'], reduced.arrays['field_V_A']
    if not np.allclose(full_field, reduced_field, rtol=field_rtol, atol=field_atol_V_A):
        raise ValueError('different native Cartesian E histories')
    amplitude = np.array(first['identity']['field_profile']['amplitude_V_A'], dtype=float)
    magnitude = float(np.linalg.norm(amplitude))
    result = {
        'schema': SCHEMA, 'scope': 'same_timestep_native_layout_engineering_comparison',
        'identity': {key: copy.deepcopy(first['identity'][key]) for key in PHYSICAL_IDENTITIES},
        'timestep_fs': timestep_fs,
        'unit_cartesian_direction': (amplitude / magnitude).tolist() if magnitude else None,
        'inputs': {'reference': _input_evidence(full, full_descriptor),
                   'candidate': _input_evidence(reduced, reduced_descriptor)},
        'layout_identities_equal': _same(first['identity']['layout'], second['identity']['layout']),
        'native_layout_reduction_verified_by_comparator': False,
        'time_tolerance_fs': time_tolerance_fs,
        'field_tolerance': {'relative': field_rtol, 'absolute_V_A': field_atol_V_A},
        'field': {'clock': field_clock, 'difference_V_A': (reduced_field - full_field).tolist(),
                  'metrics': _metrics(full_field, reduced_field, 'V/angstrom', full.arrays['field_time_fs'])},
        'observables': {}, 'numerical_acceptance': 'not_automatically_assessed',
        'scientific_acceptance': 'unassessed',
        'limitations': [
            'Numerical differences and relative norms are engineering diagnostics, not physical accuracy thresholds.',
            'The comparator retains supplied native layout evidence; it does not certify actual k reduction or speedup.',
            'Initial-baseline subtraction can hide constant initial errors; raw and initial differences remain separate.',
            'Two layouts agreeing does not establish timestep, field-amplitude, spatial or quasistatic convergence.',
            'A nonzero reference norm is not proof that the reference signal is physically resolved.',
        ],
    }
    for name, value_key, unit in (('force', 'force_eV_A', 'eV/angstrom'),
                                   ('polarization', 'polarization_C_m2', 'C/m^2')):
        if (value_key in full.arrays) != (value_key in reduced.arrays):
            raise ValueError('different requested/native observable inventory: ' + name)
        if value_key not in full.arrays:
            continue
        clock_key = name + '_time_fs'
        clock = _clock(full.arrays[clock_key], reduced.arrays[clock_key], time_tolerance_fs, name)
        time_fs = full.arrays[clock_key]
        raw_full, raw_reduced = full.arrays[value_key], reduced.arrays[value_key]
        initial_full, initial_full_source = _initial(full, value_key, clock_key, time_tolerance_fs)
        initial_reduced, initial_reduced_source = _initial(reduced, value_key, clock_key, time_tolerance_fs)
        corrected_full = raw_full - initial_full
        corrected_reduced = raw_reduced - initial_reduced
        result['observables'][name] = {
            'unit': unit, 'clock': clock,
            'raw': {'difference': (raw_reduced - raw_full).tolist(),
                     'metrics': _metrics(raw_full, raw_reduced, unit, time_fs)},
            'initial': {'reference': initial_full.tolist(), 'candidate': initial_reduced.tolist(),
                         'difference': (initial_reduced - initial_full).tolist(),
                         'metrics': _metrics(initial_full, initial_reduced, unit),
                         'sources': {'reference': initial_full_source, 'candidate': initial_reduced_source}},
            'initial_baseline_response': {
                'reference': corrected_full.tolist(), 'candidate': corrected_reduced.tolist(),
                'difference': (corrected_reduced - corrected_full).tolist(),
                'metrics': _metrics(corrected_full, corrected_reduced, unit, time_fs),
                'baseline_policy': 'each_branch_own_accepted_initial_constant'},
        }
        if name == 'polarization':
            result['observables'][name]['branch_quantum'] = _polarization(
                full, reduced, initial_full, initial_reduced, time_fs)
    return result
