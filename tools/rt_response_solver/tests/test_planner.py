import json

import numpy as np
import pytest

from rt_response_solver.material import digest
from rt_response_solver.planner import (empirical_common_fraction, matrix_spectrum,
                                       plan, response_design, score_design)
from rt_response_solver.symmetry import inspect, invariant_basis, tensor_orbits


def test_triclinic_requires_three_independent_fields_for_both_targets(triclinic, gamma_grid):
    result = plan(triclinic, gamma_grid)
    assert result['field_amplitude_V_A'] == 5e-5
    assert result['geometry']['operation_count'] == 1
    assert result['chosen']['direction_count'] == 3
    assert result['chosen']['trajectory_count'] == 6
    assert result['chosen']['bec']['dimension'] == 18
    assert result['chosen']['epsilon']['dimension'] == 6
    assert result['chosen']['bec']['full_rank']
    assert result['chosen']['epsilon']['full_rank']
    assert all(row['k_grid']['representatives_spin_free'] == 64 for row in result['direction_candidates'])
    # This checks deterministic package serialization as well as all native
    # bool/int conversions required for a transferable plan artifact.
    encoded = json.loads(json.dumps(result, allow_nan=False))
    plan_id = encoded.pop('plan_id')
    assert digest(encoded) == plan_id


def test_cubic_full_response_needs_only_one_trajectory_pair(cubic, gamma_grid):
    result = plan(cubic, gamma_grid)
    assert result['chosen']['trajectory_count'] == 2
    assert result['chosen']['bec']['dimension'] == 1
    assert result['chosen']['epsilon']['dimension'] == 1
    assert result['candidate_pool_global_optimum_proven'] is False
    assert result['cost_model']['status'] == 'user_empirical_seed_not_material_calibration'
    assert result['scientific_acceptance'] == 'unassessed'
    assert result['snapshot_contract']['first_layout'] == 'full_bz'
    assert result['snapshot_contract']['branch_layouts'] == ['full_bz', 'field_subgroup']
    assert result['snapshot_contract']['direction_reduction_state'] == 'requires_native_field_subgroup_evidence'
    assert all(not row['k_grid']['backend_confirmed'] for row in result['direction_candidates'])


def test_rank_and_conditioning_gate_precedes_fewest_trajectories(axial, gamma_grid, monkeypatch):
    import rt_response_solver.planner as module
    poor = np.array([0, 1, 1e-5])
    poor /= np.linalg.norm(poor)
    pool = [{'name': 'ill_conditioned_single', 'direction': poor},
            {'name': 'y', 'direction': np.array([0., 1, 0])},
            {'name': 'z', 'direction': np.array([0., 0, 1])}]
    monkeypatch.setattr(module, 'candidate_directions', lambda operations: pool)
    result = plan(axial, gamma_grid, condition_limit=2)
    row = result['direction_candidates'][0]
    assert row['bec']['full_rank'] and row['epsilon']['full_rank']
    assert max(row['bec']['condition'], row['epsilon']['condition']) > 2
    assert result['chosen']['trajectory_count'] == 4
    assert result['chosen']['worst_target_condition'] <= 2


def test_least_trajectory_policy_is_not_replaced_by_k_sum(axial, gamma_grid):
    result = plan(axial, gamma_grid)
    assert result['chosen']['trajectory_count'] == 2
    assert result['chosen']['bec']['full_rank'] and result['chosen']['epsilon']['full_rank']
    assert all(item['trajectory_count'] == 2 for item in result['same_trajectory_count_alternatives'])


def test_noncompatible_offset_keeps_original_mesh_and_explicit_full_bz(cubic):
    grid = {'mesh': [4] * 3, 'offset': [.125, .25, .375], 'type': 'Gamma'}
    result = plan(cubic, grid)
    fallback = [row for row in result['direction_candidates'] if not row['k_grid']['compatible']]
    assert fallback
    for row in fallback:
        assert row['execution_k_mode'] == 'full_bz_fallback'
        assert row['representatives_for_cost'] == 64
        assert row['per_step_relative_cost_seed'] == 1
    assert result['grid'] == grid


def test_tensor_measurements_reconstruct_general_nonsymmetric_bec(triclinic):
    operations, _ = inspect(triclinic)
    orbits = tensor_orbits(triclinic, operations)
    dielectric = invariant_basis([op.cartesian for op in operations], symmetric=True)
    directions = np.eye(3)
    bec, epsilon = score_design(orbits, dielectric, directions)
    assert bec['full_rank'] and epsilon['full_rank']
    for block in orbits:
        basis = block['basis']
        coefficient = np.arange(1., basis.shape[-1] + 1)
        tensor = np.einsum('aijp,p->aij', basis, coefficient)
        observations = np.concatenate([(tensor @ direction).ravel() for direction in directions])
        recovered, _, _, _ = np.linalg.lstsq(response_design(basis, directions), observations, rcond=None)
        np.testing.assert_allclose(recovered, coefficient, atol=1e-13)


def test_underdetermined_spectrum_does_not_claim_condition_or_information():
    report = matrix_spectrum(np.array([[1, 0, 0], [0, 1, 0]]))
    assert report['rank'] == 2 and report['dimension'] == 3
    assert not report['full_rank']
    assert report['condition'] is None
    assert report['minimum_information'] == 0


@pytest.mark.parametrize('matrix', [np.empty((0, 2)), np.array([[np.inf]]), np.ones(3)])
def test_invalid_spectrum_input(matrix):
    with pytest.raises(ValueError, match='matrix'):
        matrix_spectrum(matrix)


def test_empirical_cost_preserves_stated_observation():
    common = empirical_common_fraction(.5, 1.5)
    assert common == pytest.approx(1 / 3)
    assert 1 / (common + (1 - common) * .5) == pytest.approx(1.5)


@pytest.mark.parametrize('fraction,speedup', [(0, 1.5), (1, 1.5), (.5, 3), (.5, .5), (.5, np.nan)])
def test_impossible_empirical_cost_observation_is_rejected(fraction, speedup):
    with pytest.raises(ValueError):
        empirical_common_fraction(fraction, speedup)


@pytest.mark.parametrize('change', [
    {'targets': ()}, {'targets': ('force',)}, {'targets': ('bec', 'bec')},
    {'timesteps': (.1, .05)}, {'timesteps': (.05, .05)}, {'duration_fs': .13},
    {'timesteps': (.05, .051), 'duration_fs': 2.55},
    {'timesteps': (.05, .06), 'duration_fs': .30}, {'duration_fs': .10},
    {'duration_fs': np.inf}, {'amplitude_V_A': 0}, {'condition_limit': .5}, {'tolerance': np.nan},
])
def test_invalid_plan_input_is_rejected_before_material_work(cubic, gamma_grid, change):
    with pytest.raises(ValueError):
        plan(cubic, gamma_grid, **change)
