import copy
import hashlib
import json

import numpy as np
import pytest

from rt_response_solver.comparison import SCHEMA, compare_observations
from rt_response_solver.observations import ObservationBundle, save_bundle
from response_fixtures import make_bundle


QUANTA = np.array([[2.0, 0, 0], [0.2, 3.0, 0], [0.1, 0.3, 4.0]])


def comparison_pair(force_only=False, zero_values=False):
    base = make_bundle(0.05)
    arrays = {key: value.copy() for key, value in base.arrays.items()}
    metadata = copy.deepcopy(base.metadata)
    if force_only:
        arrays = {key: value for key, value in arrays.items() if 'polarization' not in key}
    else:
        arrays['polarization_native_C_m2'] = arrays['polarization_C_m2'].copy()
        arrays['polarization_branch_shift'] = np.zeros_like(arrays['polarization_C_m2'])
        arrays['polarization_quantum_C_m2'] = QUANTA
    if zero_values:
        for key in ('force_eV_A', 'initial_force_eV_A', 'polarization_C_m2',
                    'initial_polarization_C_m2', 'polarization_native_C_m2'):
            if key in arrays:
                arrays[key] = np.zeros_like(arrays[key])
    bundles = []
    for mode in ('full', 'reduced'):
        current = copy.deepcopy(metadata)
        current['identity']['branch']['id'] = mode + '_y_h005'
        current['identity']['branch']['family_id'] = mode + '_y'
        current['identity']['layout'] = {'id': mode + '_layout'}
        current['native_layout_evidence'] = {'mode': mode, 'representatives': 8 if mode == 'full' else 4,
                                               'status': 'synthetic_evidence_not_backend_verification'}
        bundles.append(ObservationBundle(current, arrays))
    return bundles


def altered(bundle, change_arrays=None, change_metadata=None):
    arrays = {key: value.copy() for key, value in bundle.arrays.items()}
    metadata = copy.deepcopy(bundle.metadata)
    if change_arrays:
        change_arrays(arrays)
    if change_metadata:
        change_metadata(metadata)
    return ObservationBundle(metadata, arrays)


def test_identical_values_allow_different_branch_family_and_layout_without_certification():
    full, reduced = comparison_pair()
    before = {key: value.copy() for key, value in full.arrays.items()}
    report = compare_observations(full, reduced)
    assert report['schema'] == SCHEMA
    assert not report['layout_identities_equal']
    assert not report['native_layout_reduction_verified_by_comparator']
    assert report['inputs']['candidate']['native_layout_evidence']['native_layout_evidence']['mode'] == 'reduced'
    for quantity in ('force', 'polarization'):
        assert report['observables'][quantity]['raw']['metrics']['max_abs'] == 0
        assert report['observables'][quantity]['initial']['metrics']['max_abs'] == 0
        assert report['observables'][quantity]['initial_baseline_response']['metrics']['rms'] == 0
    assert report['numerical_acceptance'] == 'not_automatically_assessed'
    assert report['scientific_acceptance'] == 'unassessed'
    json.dumps(report, allow_nan=False)
    for key, value in before.items():
        np.testing.assert_array_equal(full.arrays[key], value)


def test_force_initial_offset_stays_visible_beside_baseline_response():
    full, reduced = comparison_pair(force_only=True)
    offset = np.array([[1e-7, -2e-7, 0], [3e-7, 0, 0]])
    def perturb(arrays):
        arrays['force_eV_A'] += offset
        arrays['initial_force_eV_A'] += offset
    reduced = altered(reduced, perturb)
    result = compare_observations(full, reduced)['observables']['force']
    np.testing.assert_allclose(result['initial']['difference'], offset, atol=3e-17)
    assert result['raw']['metrics']['max_abs'] == pytest.approx(3e-7)
    assert result['raw']['metrics']['rms'] == pytest.approx(np.sqrt(np.mean(offset**2)))
    assert result['initial_baseline_response']['metrics']['max_abs'] < 5e-17
    assert result['initial']['metrics']['max_abs'] > 0


def test_force_dynamic_difference_has_independent_rms_and_relative_norm():
    full, reduced = comparison_pair(force_only=True)
    delta = np.zeros_like(reduced.arrays['force_eV_A'])
    delta[:, 1, 2] = np.linspace(0, 1e-6, len(delta))
    reduced = altered(reduced, lambda arrays: arrays['force_eV_A'].__iadd__(delta))
    metrics = compare_observations(full, reduced)['observables']['force']['raw']['metrics']
    assert metrics['max_abs'] == pytest.approx(1e-6)
    assert metrics['rms'] == pytest.approx(np.sqrt(np.mean(delta**2)))
    assert metrics['relative_l2_to_reference'] == pytest.approx(
        np.linalg.norm(delta) / np.linalg.norm(full.arrays['force_eV_A']))
    assert metrics['max_abs_location']['component_indices'] == [1, 2]
    assert metrics['max_abs_location']['time_fs'] == 4.0


def test_zero_reference_scale_has_null_relative_error():
    full, reduced = comparison_pair(force_only=True, zero_values=True)
    def perturb(arrays):
        arrays['force_eV_A'][:, 0, 0] = np.linspace(0, 1e-8, len(arrays['force_eV_A']))
    reduced = altered(reduced, perturb)
    metrics = compare_observations(full, reduced)['observables']['force']['raw']['metrics']
    assert metrics['reference_l2'] == 0
    assert metrics['relative_l2_to_reference'] is None
    assert metrics['relative_max_to_reference_peak'] is None
    assert metrics['max_abs'] == 1e-8


@pytest.mark.parametrize('key', ['source', 'backend', 'binary', 'material', 'snapshot', 'physics', 'field_profile'])
def test_changed_physical_identity_is_not_masked_by_layout_comparison(key):
    full, reduced = comparison_pair(force_only=True)
    def change(metadata):
        if key == 'material':
            metadata['identity'][key]['fingerprint'] = 'other-material'
        elif key == 'snapshot':
            metadata['identity'][key] = {'id': 'other-mother'}
            metadata['identity']['branch']['parent_snapshot_id'] = 'other-mother'
        elif key == 'field_profile':
            metadata['identity'][key]['id'] = 'different-continuous-field'
        else:
            metadata['identity'][key] = 'different-identity'
    with pytest.raises(ValueError, match='physical identity'):
        compare_observations(full, altered(reduced, change_metadata=change))


@pytest.mark.parametrize('key', ['id', 'family_id'])
def test_cross_mode_comparison_requires_distinct_branch_and_h2_families(key):
    full, reduced = comparison_pair(force_only=True)
    def change(metadata):
        metadata['identity']['branch'][key] = full.metadata['identity']['branch'][key]
    with pytest.raises(ValueError, match=r'distinct branch and h\^2-family'):
        compare_observations(full, altered(reduced, change_metadata=change))


def test_different_h_is_rejected_even_for_coincident_native_clocks():
    full, reduced = comparison_pair(force_only=True)
    reduced = altered(reduced, change_metadata=lambda metadata: metadata.update(timestep_fs=0.1))
    with pytest.raises(ValueError, match='same physical propagation timestep'):
        compare_observations(full, reduced)


def test_missing_samples_are_not_interpolated_or_trimmed():
    full, reduced = comparison_pair(force_only=True)
    def drop(arrays):
        arrays['force_time_fs'] = arrays['force_time_fs'][:-1]
        arrays['force_eV_A'] = arrays['force_eV_A'][:-1]
    with pytest.raises(ValueError, match='native sample inventories'):
        compare_observations(full, altered(reduced, drop))


def test_time_offset_is_not_index_aligned_and_encoding_tolerance_is_reported():
    full, reduced = comparison_pair(force_only=True)
    def shift(arrays):
        arrays['force_time_fs'][1] += 1e-4
    with pytest.raises(ValueError, match='physical timestamps'):
        compare_observations(full, altered(reduced, shift))
    def encoding(arrays):
        arrays['force_time_fs'][1] += 1e-13
    result = compare_observations(full, altered(reduced, encoding))['observables']['force']['clock']
    assert not result['timestamps_exactly_equal']
    assert not result['interpolation_or_trimming']
    assert 0 < result['max_abs_time_difference_fs'] < 1e-9


def test_native_field_must_match_exactly_unless_explicit_tolerance_supplied():
    full, reduced = comparison_pair(force_only=True)
    def change(arrays):
        arrays['field_V_A'][40, 1] += 1e-17
    reduced = altered(reduced, change)
    with pytest.raises(ValueError, match='Cartesian E histories'):
        compare_observations(full, reduced)
    result = compare_observations(full, reduced, field_atol_V_A=1e-16)
    assert result['field']['metrics']['max_abs'] > 0
    assert result['field_tolerance']['absolute_V_A'] == 1e-16


def test_unknown_or_changed_polarization_quanta_are_rejected():
    full, reduced = comparison_pair()
    def unknown(arrays):
        for key in ('polarization_native_C_m2', 'polarization_branch_shift', 'polarization_quantum_C_m2'):
            arrays.pop(key)
    with pytest.raises(ValueError, match='unknown native lattice quantum'):
        compare_observations(full, altered(reduced, unknown))
    def changed(arrays):
        arrays['polarization_quantum_C_m2'] *= 1.01
    with pytest.raises(ValueError, match='different native polarization lattice quanta'):
        compare_observations(full, altered(reduced, changed))


def test_polarization_initial_quantum_alignment_retains_noninteger_initial_error():
    full, reduced = comparison_pair()
    integer = np.array([1, -2, 1])
    noninteger = np.array([1e-8, -2e-8, 0])
    translation = integer @ QUANTA
    def change(arrays):
        arrays['polarization_C_m2'] += translation + noninteger
        arrays['initial_polarization_C_m2'] += translation + noninteger
        arrays['polarization_native_C_m2'] += translation + noninteger
    report = compare_observations(full, altered(reduced, change))
    result = report['observables']['polarization']
    branch = result['branch_quantum']
    np.testing.assert_array_equal(branch['nearest_constant_integer_quantum_translation'], integer)
    np.testing.assert_allclose(branch['initial_noninteger_difference_retained_C_m2'], noninteger, atol=2e-15)
    assert result['raw']['metrics']['max_abs'] > 5
    assert result['initial_baseline_response']['metrics']['max_abs'] < 2e-15
    assert branch['initial_quantum_aligned_raw']['metrics']['max_abs'] == pytest.approx(2e-8, rel=1e-7)
    assert not branch['alignment_certifies_physical_equivalence']
    assert report['scientific_acceptance'] == 'unassessed'


def test_per_frame_native_branch_jumps_do_not_change_continuous_P_comparison():
    full, reduced = comparison_pair()
    def wrap(arrays):
        shifts = np.zeros_like(arrays['polarization_C_m2'])
        shifts[len(shifts)//2:, 0] = 1
        arrays['polarization_branch_shift'] = shifts
        arrays['polarization_native_C_m2'] -= shifts @ QUANTA
    result = compare_observations(full, altered(reduced, wrap))['observables']['polarization']
    assert result['raw']['metrics']['max_abs'] == 0
    assert result['branch_quantum']['native_branch_dependent_raw']['metrics']['max_abs'] == pytest.approx(2.0)
    assert result['initial_baseline_response']['metrics']['max_abs'] == 0


def test_half_quantum_initial_branch_ambiguity_is_not_rounded_arbitrarily():
    full, reduced = comparison_pair()
    def change(arrays):
        for key in ('polarization_C_m2', 'initial_polarization_C_m2', 'polarization_native_C_m2'):
            arrays[key] += QUANTA[0] / 2
    with pytest.raises(ValueError, match='ambiguous at half a lattice quantum'):
        compare_observations(full, altered(reduced, change))


def test_changed_native_berry_convention_is_rejected():
    full, reduced = comparison_pair()
    full = altered(full, change_metadata=lambda metadata: metadata.update(native_berry={'format': 'native', 'link_order': 2}))
    reduced = altered(reduced, change_metadata=lambda metadata: metadata.update(native_berry={'format': 'native', 'link_order': 3}))
    with pytest.raises(ValueError, match='native Berry convention'):
        compare_observations(full, reduced)


def test_saved_bundle_paths_are_verified_and_inputs_remain_unchanged(tmp_path):
    full, reduced = comparison_pair()
    first, second = tmp_path / 'full.json', tmp_path / 'reduced.json'
    save_bundle(full, first)
    save_bundle(reduced, second)
    hashes = {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in tmp_path.iterdir()}
    result = compare_observations(first, second)
    assert result['inputs']['reference']['path'] == str(first.resolve())
    assert result['inputs']['candidate']['json_sha256'] == hashes[second]
    assert hashes == {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in tmp_path.iterdir()}


def test_comparison_does_not_relax_h2_pair_layout_or_family_identity():
    from rt_response_solver.estimator import estimate_pair
    full, reduced = comparison_pair(force_only=True)
    assert compare_observations(full, reduced)['observables']['force']['raw']['metrics']['max_abs'] == 0
    reduced_coarse = altered(reduced, change_metadata=lambda metadata: metadata.update(timestep_fs=0.1))
    with pytest.raises(ValueError, match='incompatible accepted identity: layout'):
        estimate_pair(full, reduced_coarse)


def test_observable_inventory_and_evidence_kind_are_not_silently_mixed():
    full, reduced = comparison_pair()
    def remove_polarization(arrays):
        for key in list(arrays):
            if 'polarization' in key:
                arrays.pop(key)
    with pytest.raises(ValueError, match='observable inventory'):
        compare_observations(full, altered(reduced, remove_polarization))
    def change_kind(metadata):
        metadata['acceptance']['evidence_kind'] = 'backend_observed'
    with pytest.raises(ValueError, match='cannot mix synthetic'):
        compare_observations(full, altered(reduced, change_metadata=change_kind))


@pytest.mark.parametrize('tolerance', [-1, float('nan'), float('inf'), 1])
def test_invalid_time_tolerance_is_rejected(tolerance):
    full, reduced = comparison_pair(force_only=True)
    with pytest.raises(ValueError, match='comparison tolerances'):
        compare_observations(full, reduced, time_tolerance_fs=tolerance)
