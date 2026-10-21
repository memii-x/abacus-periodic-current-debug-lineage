import copy
import json

import numpy as np
import pytest

from rt_response_solver.bec_output import export_bec, finalize_bec
from rt_response_solver.estimator import estimate_pair, recover_tensors
from rt_response_solver.material import Material
from rt_response_solver.symmetry import Operation, invariant_basis, tensor_orbits
from response_fixtures import CHI, ZSTAR, make_bundle


def complete_report():
    material = Material(np.eye(3), [[0, 0, 0], [0.2, 0.3, 0.4]], ['X', 'Y'], ['X1', 'Y1'], {})
    op = Operation(np.eye(3), np.zeros(3), np.eye(3), [0, 1])
    orbits = tensor_orbits(material, [op])
    pairs = [estimate_pair(make_bundle(0.05, direction=n, family=str(i)),
                           make_bundle(0.1, direction=n, family=str(i)))
             for i, n in enumerate(np.eye(3))]
    tensors = recover_tensors(pairs, orbits, invariant_basis([np.eye(3)], symmetric=True))
    return material, orbits, tensors


def test_uniform_asr_keeps_raw_and_epsilon_and_exports_without_transpose(tmp_path):
    material, orbits, tensors = complete_report()
    original = copy.deepcopy(tensors)
    finalize_bec(tensors, material, orbits, 'uniform')
    np.testing.assert_array_equal(tensors['bec']['symmetry_reconstructed_tensor'],
                                  original['bec']['symmetry_reconstructed_tensor'])
    np.testing.assert_allclose(np.sum(tensors['bec']['final_tensor'], axis=0), 0, atol=1e-14)
    np.testing.assert_allclose(tensors['bec']['final_tensor'], ZSTAR - ZSTAR.mean(axis=0), atol=5e-11)
    assert tensors['epsilon_infinity'] == original['epsilon_infinity']
    np.testing.assert_allclose(tensors['epsilon_infinity'], np.eye(3) + CHI, atol=2e-10)
    report = {'tensors': tensors}
    output = export_bec(report, tmp_path / 'bec')
    assert len(output['files']) == 5
    lines = (tmp_path / 'bec/BEC.dat').read_text().splitlines()
    row = np.array([float(x) for x in lines[1].lstrip('* ').split()[2:]]).reshape(3, 3)
    np.testing.assert_allclose(row, np.array(tensors['bec']['final_tensor'])[0], atol=1e-12)
    assert row[0, 1] != row[1, 0]
    metadata = json.loads((tmp_path / 'bec/BEC.metadata.json').read_text())
    assert metadata['asr']['force_trajectories_modified'] is False
    with pytest.raises(FileExistsError):
        export_bec(report, tmp_path / 'bec')


def test_asr_cannot_remove_balanced_atom_errors_and_none_is_explicit():
    material, orbits, tensors = complete_report()
    balanced = np.array([np.eye(3) * 2.001, -np.eye(3) * 2.001])
    tensors['bec']['symmetry_reconstructed_tensor'] = balanced.tolist()
    finalize_bec(tensors, material, orbits, 'uniform')
    np.testing.assert_array_equal(tensors['bec']['final_tensor'], balanced)
    finalize_bec(tensors, material, orbits, 'none')
    assert not tensors['bec']['neutrality_or_acoustic_sum_rule_enforced']
    with pytest.raises(ValueError, match='policy'):
        finalize_bec(tensors, material, orbits, 'mass_weighted')


def test_asr_refuses_partial_or_nonfinite_tensors():
    material, orbits, tensors = complete_report()
    tensors['bec']['symmetry_reconstructed_tensor'] = [[[1.0]]]
    with pytest.raises(ValueError, match='complete'):
        finalize_bec(tensors, material, orbits, 'uniform')


def test_asr_preserves_complete_rotated_orbits():
    rotation = np.diag([-1, 1, -1])
    material = Material(np.eye(3), [[0.2, 0, 0.2], [0.8, 0, 0.8]], ['X', 'X'], ['X1', 'X2'], {})
    ops = [Operation(np.eye(3), np.zeros(3), np.eye(3), [0, 1]),
           Operation(rotation, np.zeros(3), rotation, [1, 0])]
    orbits = tensor_orbits(material, ops)
    raw = np.array([ZSTAR[0], rotation @ ZSTAR[0] @ rotation.T])
    tensors = {'bec': {'symmetry_reconstructed_tensor': raw.tolist()}}
    finalize_bec(tensors, material, orbits, 'uniform')
    final = np.array(tensors['bec']['final_tensor'])
    np.testing.assert_allclose(final[1], rotation @ final[0] @ rotation.T, atol=1e-14)

