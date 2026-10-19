import numpy as np
import pytest

from rt_response_solver.grid import count_orbits, grid_from_kspacing, points, read_kpt
from rt_response_solver.symmetry import Operation


def operation(rotation):
    return Operation(np.asarray(rotation), np.zeros(3), np.asarray(rotation), [0])


def test_unitary_identity_never_adds_time_reversal(gamma_grid):
    report = count_orbits(gamma_grid, [operation(np.eye(3))])
    assert report['representatives_spin_free'] == 64
    assert report['time_reversal'] is False
    assert report['backend_confirmed'] is False


@pytest.mark.parametrize(('kind', 'expected'), [('Gamma', 36), ('MP', 32)])
def test_actual_discrete_inversion_orbits_and_fixed_points(kind, expected):
    grid = {'mesh': [4, 4, 4], 'offset': [0, 0, 0], 'type': kind}
    report = count_orbits(grid, [operation(np.eye(3)), operation(-np.eye(3))])
    assert report['compatible']
    assert report['representatives_spin_free'] == expected


@pytest.mark.parametrize(('kind', 'expected'), [('Gamma', 1 / 8), ('MP', -5.5 / 14)])
def test_offset_formula_matches_abacus_reciprocal_grid_cpp(kind, expected):
    # ABACUS uses offset/n for Gamma and offset/(2n) for MP.
    n = 4 if kind == 'Gamma' else 7
    values, _, _ = points({'mesh': [n] * 3, 'offset': [.5] * 3, 'type': kind})
    np.testing.assert_allclose(values[0], [expected] * 3, atol=1e-14)


def test_shifted_mesh_incompatibility_reports_full_bz_fallback():
    grid = {'mesh': [4] * 3, 'offset': [.25, 0, 0], 'type': 'Gamma'}
    report = count_orbits(grid, [operation(np.eye(3)), operation(-np.eye(3))])
    assert not report['compatible']
    assert report['fallback'] == 'full_bz_same_mesh'
    assert report['representatives_spin_free'] == report['full_spin_free'] == 64


def test_non_cubic_grid_does_not_silently_drop_an_incompatible_operation():
    swap = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    grid = {'mesh': [2, 3, 1], 'offset': [0, 0, 0], 'type': 'Gamma'}
    report = count_orbits(grid, [operation(np.eye(3)), operation(swap)])
    assert not report['compatible']
    assert report['unitary_operations'] == 2


def test_translation_duplicates_preserve_burnside_count(gamma_grid):
    ops = [operation(np.eye(3)), operation(-np.eye(3))] * 3
    report = count_orbits(gamma_grid, ops)
    assert report['unitary_operations'] == 6
    assert report['representatives_spin_free'] == 36


def test_non_group_operations_cannot_pass_orbit_verification(gamma_grid):
    quarter_turn = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    with pytest.raises(ValueError, match='Burnside'):
        count_orbits(gamma_grid, [operation(np.eye(3)), operation(quarter_turn)])


@pytest.mark.parametrize('rotation', [np.eye(3) * 2, np.eye(3) * .5, np.full((3, 3), np.nan)])
def test_invalid_fractional_rotation_is_rejected(gamma_grid, rotation):
    with pytest.raises(ValueError, match='unimodular'):
        count_orbits(gamma_grid, [operation(rotation)])


@pytest.mark.parametrize('change', [
    {'mesh': [0, 4, 4]}, {'mesh': [2.5, 4, 4]}, {'mesh': [np.nan, 4, 4]},
    {'mesh': [4, 4]}, {'offset': [np.inf, 0, 0]}, {'offset': [0, 0]}, {'type': 'Line'},
])
def test_invalid_grid_is_rejected_without_rounding(gamma_grid, change):
    gamma_grid.update(change)
    with pytest.raises(ValueError):
        points(gamma_grid)


def test_empty_operation_list_is_explicit_error(gamma_grid):
    with pytest.raises(ValueError, match='nonempty'):
        count_orbits(gamma_grid, [])


def test_kpt_reader_checks_dimensions_before_planning(tmp_path):
    path = tmp_path / 'KPT'
    path.write_text('K_POINTS\n0\nGamma\n0 4 4 0 0 0\n', encoding='utf-8-sig')
    with pytest.raises(ValueError, match='positive integers'):
        read_kpt(path)
    path.write_text('K_POINTS\n0\nGamma\n4 4 4 .5 0 0 # shifted\n', encoding='utf-8-sig')
    assert read_kpt(path)['offset'] == [.5, 0, 0]


def test_kspacing_grid_uses_material_cell_and_input_only(cubic):
    grid = grid_from_kspacing(cubic, {'kspacing': '0.5'})
    assert grid['mesh'] == [2, 2, 2]
    assert grid['type'] == 'Gamma'
    assert grid['offset'] == [0.0, 0.0, 0.0]
