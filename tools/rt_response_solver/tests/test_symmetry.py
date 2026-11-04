import numpy as np
import pytest

from rt_response_solver.material import Material
from rt_response_solver.symmetry import Operation, atom_mapping, inspect, invariant_basis, tensor_orbits


def test_nonorthogonal_cartesian_rotation_and_atom_permutation():
    lattice = np.array([[3, 0, 0], [-1.5, 1.5 * 3**.5, 0], [0, 0, 5]])
    material = Material(lattice, [[.2, .1, .3], [-.1, .1, .3], [-.1, -.2, .3]],
                        ['A'] * 3, ['A1', 'A2', 'A3'], {})
    rotation = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    assert atom_mapping(material, rotation, [1, -2, 0], 1e-7) == [1, 2, 0]
    operations, report = inspect(material)
    op = next(op for op in operations if np.array_equal(op.fractional, rotation))
    assert op.mapping == [1, 2, 0]
    np.testing.assert_allclose(op.cartesian.T @ op.cartesian, np.eye(3), atol=1e-14)
    assert report['backend_support'] == 'geometry_only_not_confirmed'


def test_skew_cell_nearest_image_is_not_fractional_component_rounding():
    material = Material([[1, 0, 0], [.99, .01, 0], [0, 0, 1]], [[0, 0, 0]], ['A'], ['A1'], {})
    assert atom_mapping(material, np.eye(3), [.49, .49, 0], .03) == [0]


def test_periodic_duplicate_sites_are_rejected():
    material = Material(np.eye(3), [[0, 0, 0], [1, 0, 0]], ['A', 'A'], ['A1', 'A2'], {})
    with pytest.raises(ValueError, match='ambiguous'):
        atom_mapping(material, np.eye(3), [0, 0, 0], 1e-6)


def test_primitive_and_supercell_diagnosis_preserves_input(cubic):
    _, primitive = inspect(cubic)
    assert primitive['is_primitive'] and primitive['primitive_atom_count'] == 1
    positions = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
    conventional = Material(np.eye(3) * 4, positions, ['A'] * 4, [f'A{i}' for i in range(4)], {})
    identity = conventional.fingerprint
    _, report = inspect(conventional)
    assert not report['is_primitive']
    assert report['translation_multiplicity'] == 4
    assert report['primitive_atom_count'] == 1
    assert report['input_cell_modified'] is False
    assert report['tolerance_stability']['stable']
    assert conventional.fingerprint == identity
    np.testing.assert_array_equal(conventional.positions, positions)


def test_physical_type_identity_breaks_species_exchange():
    material = Material(np.eye(3), [[0, 0, 0], [.5, .5, .5]],
                        ['A|one.upf', 'A|two.upf'], ['A1', 'A2'], {})
    operations, report = inspect(material)
    assert report['primitive_atom_count'] == 2
    assert all(op.mapping == [0, 1] for op in operations)


def test_tolerance_sensitivity_is_diagnostic_not_cell_replacement():
    material = Material([[4, 0, 0], [0, 4.00004, 0], [0, 0, 4]], [[0, 0, 0]], ['A'], ['A1'], {})
    identity = material.fingerprint
    _, report = inspect(material, tolerance=1e-5)
    assert not report['tolerance_stability']['stable']
    assert material.fingerprint == identity


@pytest.mark.parametrize('tolerance', [0, -1e-6, np.nan, np.inf])
def test_invalid_symmetry_tolerance(cubic, tolerance):
    with pytest.raises(ValueError, match='tolerance'):
        inspect(cubic, tolerance)


def test_site_orbit_tensor_covariance_and_coefficient_normalization():
    material = Material(np.eye(3), [[.25, 0, 0], [.75, 0, 0]], ['A', 'A'], ['A1', 'A2'], {})
    rotation = np.diag([-1, -1, 1])
    operations = [Operation(np.eye(3), np.zeros(3), np.eye(3), [0, 1]),
                  Operation(rotation, np.zeros(3), rotation, [1, 0])]
    block, = tensor_orbits(material, operations)
    assert block['basis'].shape == (2, 3, 3, 9)
    basis = block['basis'].reshape(18, 9)
    np.testing.assert_allclose(basis.T @ basis, np.eye(9), atol=1e-14)
    np.testing.assert_allclose(block['basis'][1],
                               np.einsum('ik,klp,jl->ijp', rotation, block['basis'][0], rotation))
    # BEC is not forcibly symmetrized: all nine entries remain for this orbit.
    assert not np.allclose(block['basis'][0], block['basis'][0].swapaxes(0, 1))


def test_many_equivalent_atoms_never_allocate_global_tensor_projector(monkeypatch):
    count = 128
    material = Material(np.diag([count, 1, 1]), [[i / count, 0, 0] for i in range(count)],
                        ['A'] * count, [f'A{i}' for i in range(count)], {})
    operations = [Operation(np.eye(3), [shift / count, 0, 0], np.eye(3),
                            [(atom + shift) % count for atom in range(count)]) for shift in range(count)]
    original_eye = np.eye

    def bounded_eye(size, *args, **kwargs):
        assert size <= 9, 'dense global (9N)^2 projector allocation'
        return original_eye(size, *args, **kwargs)

    monkeypatch.setattr(np, 'eye', bounded_eye)
    block, = tensor_orbits(material, operations)
    assert block['basis'].shape == (count, 3, 3, 9)
    basis = block['basis'].reshape(9 * count, 9)
    np.testing.assert_allclose(basis.T @ basis, original_eye(9), atol=1e-14)


def test_cubic_second_rank_invariants_are_isotropic(cubic):
    operations, _ = inspect(cubic)
    for symmetric in (False, True):
        basis = invariant_basis([op.cartesian for op in operations], symmetric=symmetric)
        assert basis.shape == (3, 3, 1)
        np.testing.assert_allclose(abs(basis[:, :, 0]), np.eye(3) / np.sqrt(3), atol=1e-14)
