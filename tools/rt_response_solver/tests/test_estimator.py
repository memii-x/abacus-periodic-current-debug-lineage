import copy
import json

import numpy as np
import pytest

from rt_response_solver.estimator import analyze_manifest, estimate_pair, recover_tensors
from rt_response_solver.material import Material, read_material
from rt_response_solver.observations import ObservationBundle, save_bundle
from rt_response_solver.symmetry import Operation, invariant_basis, tensor_orbits
from response_fixtures import CHI, ZSTAR, make_bundle


def test_h2_recovers_known_force_and_chi_on_separate_native_clocks():
    fine, coarse = make_bundle(0.05), make_bundle(0.1)
    estimate = estimate_pair(fine, coarse)
    force = estimate['observables']['force']
    polarization = estimate['observables']['polarization']
    np.testing.assert_allclose(force['fit']['directional_response'], ZSTAR[:, :, 1], atol=2e-11)
    np.testing.assert_allclose(polarization['fit']['directional_response'], CHI[:, 1], atol=2e-10)
    assert force['time_fs'] != polarization['time_fs']
    assert force['time_fs'] == pytest.approx(coarse.arrays['force_time_fs'])
    assert force['dropped_native_samples_fine_coarse'][0] > 0
    np.testing.assert_array_equal(force['raw_fine'], fine.arrays['force_eV_A'][::2])
    assert not estimate['extrapolation']['symmetry_applied_to_finite_h']
    assert estimate['scientific_acceptance'] == 'unassessed'


def test_matched_zero_is_optional_and_retains_different_result_from_initial():
    fine, coarse = make_bundle(0.05), make_bundle(0.1)
    raw = estimate_pair(fine, coarse, baseline='raw')
    def add_common_drift(bundle):
        arrays = {key: value.copy() for key, value in bundle.arrays.items()}
        arrays['force_eV_A'] += np.sin(arrays['force_time_fs'][:, None, None]) * 2e-6
        return ObservationBundle(bundle.metadata, arrays)
    fine, coarse = add_common_drift(fine), add_common_drift(coarse)
    initial = estimate_pair(fine, coarse)
    matched = estimate_pair(fine, coarse, baseline='matched_zero',
                            zero_fine=add_common_drift(make_bundle(0.05, zero=True)),
                            zero_coarse=add_common_drift(make_bundle(0.1, zero=True)))
    np.testing.assert_allclose(matched['observables']['force']['fit']['directional_response'], ZSTAR[:, :, 1], atol=2e-11)
    np.testing.assert_allclose(raw['observables']['force']['fit']['directional_response'], ZSTAR[:, :, 1], atol=2e-11)
    assert not np.allclose(initial['observables']['force']['extrapolated_unconstrained'],
                           matched['observables']['force']['extrapolated_unconstrained'])
    assert not np.allclose(initial['observables']['force']['extrapolated_unconstrained'],
                           raw['observables']['force']['extrapolated_unconstrained'])


def test_common_bias_survives_h2_and_good_fit_is_not_acceptance():
    estimate = estimate_pair(make_bundle(0.05, common_bias=0.4), make_bundle(0.1, common_bias=0.4))
    expected = ZSTAR[:, :, 1] + [0, 0.4, 0]
    np.testing.assert_allclose(estimate['observables']['force']['fit']['directional_response'], expected, atol=2e-11)
    np.testing.assert_allclose(estimate['observables']['force']['fit']['r2'], 1, atol=1e-12)
    assert estimate['scientific_acceptance'] == 'unassessed'


@pytest.mark.parametrize('key', ['source', 'backend', 'binary', 'material', 'snapshot',
                                 'branch', 'field_profile', 'layout', 'physics'])
def test_incompatible_extrapolation_identity_fails_closed(key):
    fine, coarse = make_bundle(0.05), make_bundle(0.1)
    metadata = copy.deepcopy(coarse.metadata)
    if key == 'branch':
        metadata['identity'][key]['family_id'] = 'different'
    elif key == 'material':
        metadata['identity'][key]['fingerprint'] = 'different'
    elif key == 'snapshot':
        metadata['identity'][key]['id'] = 'different'
        metadata['identity']['branch']['parent_snapshot_id'] = 'different'
    elif key == 'field_profile':
        metadata['identity'][key]['id'] = 'different'
    else:
        metadata['identity'][key] = 'different'
    with pytest.raises(ValueError, match='identity|branches'):
        estimate_pair(fine, ObservationBundle(metadata, coarse.arrays))


def test_no_index_alignment_extrapolation_or_fabricated_initial_baseline():
    fine = make_bundle(0.05)
    coarse = make_bundle(0.1, force_time=np.arange(20) * 0.2 + 0.03)
    with pytest.raises(ValueError, match='common physical-time'):
        estimate_pair(fine, coarse)
    fine = make_bundle(0.05, force_time=np.arange(1, 31) * 0.1)
    coarse = make_bundle(0.1, force_time=np.arange(1, 16) * 0.2)
    arrays = dict(fine.arrays)
    arrays.pop('initial_force_eV_A')
    arrays_coarse = dict(coarse.arrays)
    arrays_coarse.pop('initial_force_eV_A')
    with pytest.raises(ValueError, match='initial baseline'):
        estimate_pair(ObservationBundle(fine.metadata, arrays), ObservationBundle(coarse.metadata, arrays_coarse))


def test_tensor_recovery_does_not_symmetrize_bec_or_enforce_neutrality():
    pairs = [estimate_pair(make_bundle(0.05, direction=n, family=str(i)),
                           make_bundle(0.1, direction=n, family=str(i)))
             for i, n in enumerate(np.eye(3))]
    material = Material(np.eye(3), [[0, 0, 0], [0.2, 0.3, 0.4]], ['X', 'Y'], ['X0', 'X1'], {})
    identity = Operation(np.eye(3), np.zeros(3), np.eye(3), [0, 1])
    report = recover_tensors(pairs, tensor_orbits(material, [identity]),
                              invariant_basis([np.eye(3)], symmetric=True))
    np.testing.assert_allclose(report['bec']['unconstrained_tensor'], ZSTAR, atol=3e-11)
    np.testing.assert_allclose(report['bec']['symmetry_reconstructed_tensor'], ZSTAR, atol=3e-11)
    assert not np.allclose(ZSTAR[0], ZSTAR[0].T)
    np.testing.assert_allclose(report['bec']['symmetry_reconstructed_neutrality_sum_e'], ZSTAR.sum(axis=0), atol=3e-11)
    np.testing.assert_allclose(report['epsilon_infinity'], np.eye(3) + CHI, atol=2e-10)
    assert not report['bec']['neutrality_or_acoustic_sum_rule_enforced']


def test_single_direction_is_recoverable_only_with_full_rank_static_basis():
    rotations = [np.eye(3), np.diag([1, -1, -1]), np.diag([-1, 1, -1]), np.diag([-1, -1, 1])]
    operations = [Operation(r, np.zeros(3), r, [0]) for r in rotations]
    material = Material(np.eye(3), [[0, 0, 0]], ['X'], ['X0'], {})
    zstar = np.array([np.diag([1.2, 2.3, 3.4])])
    chi = np.diag([2.4, 3.2, 4.0])
    direction = np.array([1, 2, 3])
    pairs = [estimate_pair(make_bundle(0.05, direction, zstar, chi),
                           make_bundle(0.1, direction, zstar, chi))]
    result = recover_tensors(pairs, tensor_orbits(material, operations),
                              invariant_basis(rotations, symmetric=True))
    assert result['bec']['unconstrained_tensor'] is None
    assert not result['bec']['minimum_norm_is_unique_full_tensor']
    np.testing.assert_allclose(result['bec']['symmetry_reconstructed_tensor'], zstar, atol=2e-11)
    # A generic site has nine independent BEC entries: one direction is insufficient.
    with pytest.raises(ValueError, match='do not identify'):
        recover_tensors(pairs, tensor_orbits(material, [operations[0]]), invariant_basis([np.eye(3)], symmetric=True))


def test_orbit_reconstruction_rotates_equivalent_atoms_instead_of_species_average():
    rotation = np.diag([-1, 1, -1])
    first = Operation(np.eye(3), np.zeros(3), np.eye(3), [0, 1])
    second = Operation(rotation, np.zeros(3), rotation, [1, 0])
    material = Material(np.eye(3), [[0.1, 0.2, 0.3], [0.9, 0.2, 0.7]], ['X', 'X'], ['X0', 'X1'], {})
    zstar = np.array([ZSTAR[0], rotation @ ZSTAR[0] @ rotation.T])
    pairs = [estimate_pair(make_bundle(0.05, direction=n, family=str(i), zstar=zstar),
                           make_bundle(0.1, direction=n, family=str(i), zstar=zstar))
             for i, n in enumerate(np.eye(3))]
    result = recover_tensors(pairs, tensor_orbits(material, [first, second]),
                              invariant_basis([np.eye(3)], symmetric=True))
    np.testing.assert_allclose(result['bec']['symmetry_reconstructed_tensor'], zstar, atol=3e-11)
    assert not np.allclose(zstar[0], zstar[1])


def test_analysis_manifest_is_explicit_offline_and_paths_are_relative(tmp_path):
    save_bundle(make_bundle(0.05), tmp_path / 'fine.json')
    save_bundle(make_bundle(0.1), tmp_path / 'coarse.json')
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps({'schema': 'abacus.rt-response.analysis.v1',
                                'pairs': [{'fine': 'fine.json', 'coarse': 'coarse.json'}]}))
    report = analyze_manifest(path)
    assert report['evidence_kind'] == 'synthetic'
    assert report['tensor_state'].startswith('not_reconstructed')
    assert report['scientific_acceptance'] == 'unassessed'
    json.dumps(report, allow_nan=False)


def test_analysis_geometry_identity_and_spglib_tensor_recovery(tmp_path):
    pytest.importorskip('spglib')
    geometry = tmp_path / 'material.json'
    geometry.write_text(json.dumps({'lattice_A': [[3.1, 0, 0], [0.3, 4.2, 0], [0.2, 0.7, 5.4]],
                                    'fractional_positions': [[0.12, 0.23, 0.34]],
                                    'physical_types': ['X'], 'labels': ['X0']}))
    material = read_material(geometry)
    pairs = []
    for index, direction in enumerate(np.eye(3)):
        for h in (0.05, 0.1):
            bundle = make_bundle(h, direction, zstar=ZSTAR[:1], family=str(index))
            metadata = copy.deepcopy(bundle.metadata)
            metadata['identity']['material'] = {'fingerprint': material.fingerprint,
                                                 'atom_labels': material.labels,
                                                 'lattice_A': material.lattice.tolist()}
            save_bundle(ObservationBundle(metadata, bundle.arrays), tmp_path / f'{index}-{h}.json')
        pairs.append({'fine': f'{index}-0.05.json', 'coarse': f'{index}-0.1.json'})
    path = tmp_path / 'analysis.json'
    manifest = {'schema': 'abacus.rt-response.analysis.v1', 'pairs': pairs,
                'geometry': {'material_path': 'material.json'}}
    path.write_text(json.dumps(manifest))
    report = analyze_manifest(path)
    np.testing.assert_allclose(report['tensors']['bec']['symmetry_reconstructed_tensor'], ZSTAR[:1], atol=5e-10)
    np.testing.assert_allclose(report['tensors']['epsilon_infinity'], np.eye(3) + CHI, atol=2e-9)
    data = json.loads(geometry.read_text())
    data['lattice_A'][0][0] += 0.01
    geometry.write_text(json.dumps(data))
    with pytest.raises(ValueError, match='fingerprint differs'):
        analyze_manifest(path)


def test_epsilon_target_skips_unrequested_underdetermined_force_tensor():
    pair = estimate_pair(make_bundle(0.05, zstar=ZSTAR[:1], chi=np.eye(3) * 2.4),
                         make_bundle(0.1, zstar=ZSTAR[:1], chi=np.eye(3) * 2.4))
    # Explicit synthetic target bases have deliberately different information
    # requirements: nine free BEC entries versus one isotropic susceptibility.
    orbits = [{'indices': [0], 'basis': np.eye(9).reshape(1, 3, 3, 9)}]
    dielectric = (np.eye(3) / np.sqrt(3))[:, :, None]
    result = recover_tensors([pair], orbits, dielectric, targets=['epsilon'])
    assert 'force' in pair['observables']
    assert 'bec' not in result
    np.testing.assert_allclose(result['epsilon_infinity'], np.eye(3) * 3.4, atol=3e-10)
    with pytest.raises(ValueError, match='do not identify'):
        recover_tensors([pair], orbits, dielectric, targets=['bec', 'epsilon'])


def test_bec_target_does_not_require_or_recover_extra_dielectric_basis():
    pairs = [estimate_pair(make_bundle(0.05, direction=n, family=str(i)),
                           make_bundle(0.1, direction=n, family=str(i)))
             for i, n in enumerate(np.eye(3))]
    orbits = [{'indices': [i], 'basis': np.eye(9).reshape(1, 3, 3, 9)} for i in range(2)]
    result = recover_tensors(pairs, orbits, None, targets=['bec'])
    assert 'polarization' in pairs[0]['observables']
    assert 'epsilon_infinity' not in result
    np.testing.assert_allclose(result['bec']['symmetry_reconstructed_tensor'], ZSTAR, atol=5e-10)


def test_epsilon_only_manifest_retains_raw_force_without_building_bec_basis(tmp_path, monkeypatch):
    pytest.importorskip('spglib')
    geometry = tmp_path / 'cubic.json'
    geometry.write_text(json.dumps({'lattice_A': (np.eye(3) * 4).tolist(),
                                    'fractional_positions': [[0, 0, 0]],
                                    'physical_types': ['X'], 'labels': ['X0']}))
    material = read_material(geometry)
    for h in (0.05, 0.1):
        bundle = make_bundle(h, zstar=ZSTAR[:1], chi=np.eye(3) * 2.4)
        metadata = copy.deepcopy(bundle.metadata)
        metadata['identity']['material'] = {'fingerprint': material.fingerprint,
                                             'atom_labels': material.labels}
        save_bundle(ObservationBundle(metadata, bundle.arrays), tmp_path / f'{h}.json')
    def unexpected_bec_basis(*args):
        raise AssertionError('epsilon-only analysis must not build an unrequested BEC basis')
    monkeypatch.setattr('rt_response_solver.symmetry.tensor_orbits', unexpected_bec_basis)
    manifest = {'schema': 'abacus.rt-response.analysis.v1', 'targets': ['epsilon'],
                'pairs': [{'fine': '0.05.json', 'coarse': '0.1.json'}],
                'geometry': {'material_path': 'cubic.json'}}
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps(manifest))
    report = analyze_manifest(path)
    assert report['targets'] == ['epsilon']
    estimate = report['pair_estimates'][0]
    assert 'force' not in estimate['observables']
    retained = estimate['unrequested_observations']['force']
    assert retained['fit_state'] == 'not_requested'
    assert retained['fine']['force_eV_A']['unit'] == 'eV/angstrom'
    assert retained['fine']['force_time_fs']['values']
    assert 'bec' not in report['tensors']
    np.testing.assert_allclose(report['tensors']['epsilon_infinity'], np.eye(3) * 3.4, atol=3e-10)


def test_missing_requested_observable_and_invalid_targets_fail_clearly():
    bundles = []
    for h in (0.05, 0.1):
        bundle = make_bundle(h)
        arrays = {key: value for key, value in bundle.arrays.items() if 'polarization' not in key}
        bundles.append(ObservationBundle(bundle.metadata, arrays))
    pair = estimate_pair(*bundles)
    with pytest.raises(ValueError, match='requested epsilon.*polarization'):
        recover_tensors([pair], [], None, targets=['epsilon'])
    for targets in ([], ['unknown'], ['bec', 'bec'], 'bec'):
        with pytest.raises(ValueError, match='analysis targets'):
            recover_tensors([pair], [], None, targets=targets)


def test_bec_only_skips_sparse_polarization_fit_but_retains_native_evidence(tmp_path):
    bundles = []
    for h in (.05, .1):
        bundle = make_bundle(h, polarization_time=[.05, .25])
        metadata = copy.deepcopy(bundle.metadata)
        metadata['native_berry'] = {'format': 'test-log', 'link_order': 2 if h == .05 else 4}
        arrays = dict(bundle.arrays)
        arrays.pop('initial_polarization_C_m2')
        arrays['polarization_native_C_m2'] = arrays['polarization_C_m2']
        arrays['polarization_quantum_C_m2'] = np.eye(3) * h
        arrays['polarization_branch_shift'] = np.zeros((2, 3))
        bundles.append(ObservationBundle(metadata, arrays))
        save_bundle(bundles[-1], tmp_path / f'{h}.json')
    # An explicit BEC target never uses the unrequested P clock, its baseline,
    # or cross-h Berry compatibility to estimate forces.
    estimate = estimate_pair(*bundles, targets=['bec'])
    np.testing.assert_allclose(estimate['observables']['force']['fit']['directional_response'],
                               ZSTAR[:, :, 1], atol=2e-11)
    assert 'polarization' not in estimate['observables']
    retained = estimate['unrequested_observations']['polarization']
    np.testing.assert_array_equal(retained['fine']['polarization_native_C_m2']['values'],
                                  bundles[0].arrays['polarization_native_C_m2'])
    assert retained['coarse']['polarization_quantum_C_m2']['unit'] == 'C/m^2'
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps({'schema': 'abacus.rt-response.analysis.v1', 'targets': ['bec'],
                                'pairs': [{'fine': '0.05.json', 'coarse': '0.1.json'}]}))
    assert analyze_manifest(path)['targets'] == ['bec']
    with pytest.raises(ValueError, match='native Berry convention'):
        estimate_pair(*bundles)


@pytest.mark.parametrize('targets,keep,sparse', [
    (['bec'], 'force', 'polarization'), (['epsilon'], 'polarization', 'force'),
])
def test_requested_fit_ignores_unrequested_clock_and_observable_inventory(targets, keep, sparse):
    kwargs = {sparse + '_time': [.05, .25]}
    fine, coarse = make_bundle(.05, **kwargs), make_bundle(.1, **kwargs)
    estimate = estimate_pair(fine, coarse, targets=targets)
    assert set(estimate['observables']) == {keep}
    assert set(estimate['unrequested_observations']) == {sparse}
    arrays = {key: value for key, value in coarse.arrays.items() if sparse not in key}
    metadata = copy.deepcopy(coarse.metadata)
    metadata['conventions'].pop(sparse)
    estimate = estimate_pair(fine, ObservationBundle(metadata, arrays), targets=targets)
    assert estimate['unrequested_observations'][sparse]['coarse'] == {}
    with pytest.raises(ValueError, match='same observables|observable conventions|common physical-time'):
        estimate_pair(fine, ObservationBundle(metadata, arrays))


def test_bec_matched_zero_needs_only_force_observations():
    controls = []
    for h in (.05, .1):
        zero = make_bundle(h, zero=True)
        arrays = {key: value for key, value in zero.arrays.items() if 'polarization' not in key}
        metadata = copy.deepcopy(zero.metadata)
        metadata['conventions'].pop('polarization')
        controls.append(ObservationBundle(metadata, arrays))
    estimate = estimate_pair(make_bundle(.05), make_bundle(.1), targets=['bec'],
                              baseline='matched_zero', zero_fine=controls[0], zero_coarse=controls[1])
    np.testing.assert_allclose(estimate['observables']['force']['fit']['directional_response'],
                               ZSTAR[:, :, 1], atol=2e-11)


def test_requested_missing_observable_and_targets_rejected_before_fitting(tmp_path):
    fine = make_bundle(.05)
    coarse = make_bundle(.1)
    arrays = {key: value for key, value in coarse.arrays.items() if 'force' not in key}
    with pytest.raises(ValueError, match='requested bec.*force observations in both'):
        estimate_pair(fine, ObservationBundle(coarse.metadata, arrays), targets=['bec'])
    for targets in ([], ['unknown'], ['bec', 'bec'], 'bec'):
        with pytest.raises(ValueError, match='analysis targets'):
            estimate_pair(fine, coarse, targets=targets)
    manifest = {'schema': 'abacus.rt-response.analysis.v1', 'targets': ['unknown'],
                'pairs': [{'fine': 'missing.json', 'coarse': 'also-missing.json'}]}
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match='analysis targets'):
        analyze_manifest(path)


def test_estimator_uses_shared_step_gate_and_actual_window_intersection():
    with pytest.raises(ValueError, match='timesteps too close'):
        estimate_pair(make_bundle(.05), make_bundle(.051))
    # Planned native cadence cannot guarantee that a saved observable or a
    # user-selected fit window has retained enough actual common samples.
    with pytest.raises(ValueError, match='three common physical-time.*force'):
        estimate_pair(make_bundle(.05), make_bundle(.1), window_fs=[0, .2])


def _with_native_mode(bundle, mode):
    metadata = copy.deepcopy(bundle.metadata)
    metadata['identity']['layout'] = 'native-' + mode
    metadata['execution'] = {'kpoint_mode': mode}
    metadata['native_protocol'] = 'abacus.rt-response.worker.v2'
    metadata['native_layout'] = {
        'requested_mode': mode, 'effective_mode': mode,
        'branch_layout_id': 'native-' + mode,
        'branch_id': metadata['identity']['branch']['id'],
    }
    return ObservationBundle(metadata, bundle.arrays)


def _mode_pair(mode, direction=(0, 1, 0), family=None):
    return [_with_native_mode(make_bundle(h, direction=direction, family=family or mode), mode)
            for h in (.05, .1)]


@pytest.mark.parametrize('declared', [None, 'full_bz'])
def test_handwritten_manifest_cannot_mix_native_full_and_subgroup_families(tmp_path, declared):
    pairs = []
    for mode in ('full_bz', 'field_subgroup'):
        for label, bundle in zip(('fine', 'coarse'), _mode_pair(mode)):
            save_bundle(bundle, tmp_path / f'{mode}-{label}.json')
        pairs.append({label: f'{mode}-{label}.json' for label in ('fine', 'coarse')})
    manifest = {'schema': 'abacus.rt-response.analysis.v1', 'pairs': pairs, 'targets': ['bec']}
    if declared:
        manifest['kpoint_mode'] = declared
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match='cannot mix.*kpoint_mode'):
        analyze_manifest(path)


def test_direct_tensor_recovery_cannot_average_different_native_modes_or_unknown_mode():
    full = estimate_pair(*_mode_pair('full_bz'))
    subgroup = estimate_pair(*_mode_pair('field_subgroup'))
    unknown = estimate_pair(make_bundle(.05), make_bundle(.1))
    for pairs in ([full, subgroup], [full, unknown]):
        with pytest.raises(ValueError, match='cannot mix.*kpoint_mode'):
            recover_tensors(pairs, [], None, targets=['bec'])


def test_same_mode_different_direction_families_remain_valid_for_recovery():
    pairs = [estimate_pair(*_mode_pair('field_subgroup', direction=n, family=str(i)))
             for i, n in enumerate(np.eye(3))]
    orbits = [{'indices': [i], 'basis': np.eye(9).reshape(1, 3, 3, 9)} for i in range(2)]
    result = recover_tensors(pairs, orbits, None, targets=['bec'])
    assert result['kpoint_mode'] == 'field_subgroup'
    np.testing.assert_allclose(result['bec']['symmetry_reconstructed_tensor'], ZSTAR, atol=5e-10)


@pytest.mark.parametrize('declared', ['field_subgroup', 'invalid'])
def test_manifest_mode_must_match_bundle_evidence(tmp_path, declared):
    for label, bundle in zip(('fine', 'coarse'), _mode_pair('full_bz')):
        save_bundle(bundle, tmp_path / f'{label}.json')
    manifest = {'schema': 'abacus.rt-response.analysis.v1', 'kpoint_mode': declared,
                'pairs': [{'fine': 'fine.json', 'coarse': 'coarse.json'}]}
    path = tmp_path / 'analysis.json'
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match='kpoint_mode'):
        analyze_manifest(path)


@pytest.mark.parametrize('change', ['branch_id', 'branch_layout_id', 'effective_mode', 'missing'])
def test_native_mode_evidence_is_bound_to_the_accepted_branch(change):
    fine, coarse = _mode_pair('full_bz')
    metadata = copy.deepcopy(coarse.metadata)
    if change == 'missing':
        metadata.pop('native_layout')
    else:
        metadata['native_layout'][change] = 'different'
    with pytest.raises(ValueError, match='native.*layout|kpoint_mode'):
        estimate_pair(fine, ObservationBundle(metadata, coarse.arrays))
