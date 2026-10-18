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
