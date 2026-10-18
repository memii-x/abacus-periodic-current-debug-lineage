import json

import numpy as np
import pytest

from rt_response_solver.material import BOHR_ANGSTROM, Material, read_material, read_stru


def stru_text(coordinate, position, count=1, moment='0'):
    return f'''ATOMIC_SPECIES
A 1 A.upf
NUMERICAL_ORBITAL
A.orb
LATTICE_CONSTANT
2
LATTICE_VECTORS
1 0 0
0.2 1.4 0
0.1 0.3 1.8
ATOMIC_POSITIONS
{coordinate}
A
{moment}
{count}
{position}
'''


@pytest.mark.parametrize('coordinate', ['Direct', 'Cartesian', 'Cartesian_angstrom', 'Cartesian_au'])
def test_stru_nonorthogonal_coordinate_conventions(tmp_path, coordinate):
    fractional = np.array([.13, .27, .41])
    dimensionless = np.array([[1, 0, 0], [.2, 1.4, 0], [.1, .3, 1.8]])
    lattice = dimensionless * 2 * BOHR_ANGSTROM
    if coordinate == 'Direct':
        raw = fractional
    else:
        unit = {'Cartesian': 2 * BOHR_ANGSTROM, 'Cartesian_angstrom': 1,
                'Cartesian_au': BOHR_ANGSTROM}[coordinate]
        raw = fractional @ lattice / unit
    path = tmp_path / 'STRU'
    path.write_text(stru_text(coordinate, ' '.join(map(str, raw)) + ' 0 0 0'), encoding='utf-8-sig')
    material = read_stru(path)
    np.testing.assert_allclose(material.lattice, lattice, atol=1e-14)
    np.testing.assert_allclose(material.positions, [fractional], atol=1e-14)
    assert material.types == ['A|A.upf|A.orb']
    assert len(material.source['sha256']) == 64


def test_material_owns_original_arrays_and_identity_lists():
    lattice = np.eye(3)
    position = np.array([[1.2, -.1, .3]])
    kinds, labels = ['A'], ['A1']
    source = {'nested': {'id': 'original'}}
    material = Material(lattice, position, kinds, labels, source)
    before = material.fingerprint
    lattice[:] = 2
    position[:] = 0
    kinds[0] = 'B'
    labels[0] = 'B1'
    source['nested']['id'] = 'changed'
    assert material.fingerprint == before
    assert material.source['nested']['id'] == 'original'
    np.testing.assert_allclose(material.positions, [[.2, .9, .3]])
    with pytest.raises(ValueError):
        material.positions[0, 0] = 0


@pytest.mark.parametrize('format_name', ['STRU', 'json'])
def test_staged_source_copy_has_same_material_fingerprint(tmp_path, format_name):
    original = tmp_path / 'original'
    staged = tmp_path / 'staged'
    original.mkdir()
    staged.mkdir()
    if format_name == 'STRU':
        name = 'STRU'
        text = stru_text('Direct', '.13 .27 .41 0 0 0')
    else:
        name = 'material.json'
        text = json.dumps({'lattice_A': np.eye(3).tolist(), 'fractional_positions': [[.13, .27, .41]],
                           'physical_types': ['A'], 'labels': ['A1']})
    (original / name).write_text(text, encoding='utf-8')
    (staged / name).write_bytes((original / name).read_bytes())
    first = read_material(original / name)
    second = read_material(staged / name)
    assert first.fingerprint == second.fingerprint
    assert first.source['path'] != second.source['path']
    assert first.source['sha256'] == second.source['sha256']


def test_changed_source_bytes_reject_identity_even_with_same_parsed_geometry(tmp_path):
    path = tmp_path / 'STRU'
    path.write_text(stru_text('Direct', '.13 .27 .41 0 0 0'), encoding='utf-8')
    first = read_stru(path)
    with path.open('a', encoding='utf-8') as stream:
        stream.write('# changed source content\n')
    second = read_stru(path)
    np.testing.assert_array_equal(first.lattice, second.lattice)
    np.testing.assert_array_equal(first.positions, second.positions)
    assert first.source['sha256'] != second.source['sha256']
    assert first.fingerprint != second.fingerprint


@pytest.mark.parametrize('change', [
    {'lattice': np.eye(3) * 2}, {'positions': [[.21, .27, .41]]},
    {'types': ['B|another.upf']}, {'labels': ['B1']}, {'source': {'sha256': 'b' * 64}},
])
def test_geometry_types_labels_and_byte_hash_each_bind_material_identity(change):
    args = dict(lattice=np.eye(3), positions=[[.13, .27, .41]], types=['A'], labels=['A1'],
                source={'path': 'original/STRU', 'sha256': 'a' * 64})
    first = Material(**args)
    args.update(change)
    assert Material(**args).fingerprint != first.fingerprint


def test_nonphysical_provenance_is_retained_without_changing_identity():
    first = Material(np.eye(3), [[0, 0, 0]], ['A'], ['A1'],
                     {'path': 'original/STRU', 'sha256': 'a' * 64, 'note': 'original source'})
    second = Material(np.eye(3), [[0, 0, 0]], ['A'], ['A1'],
                      {'path': 'staged/STRU', 'sha256': 'a' * 64, 'note': 'staged copy'})
    assert first.fingerprint == second.fingerprint
    assert first.source['note'] == 'original source'
    assert second.source['note'] == 'staged copy'


@pytest.mark.parametrize('count', [-2, 0, 2])
def test_invalid_stru_atom_count_fails_explicitly(tmp_path, count):
    path = tmp_path / 'STRU'
    path.write_text(stru_text('Direct', '0 0 0', count=count), encoding='utf-8')
    with pytest.raises(ValueError, match='atom count'):
        read_stru(path)


@pytest.mark.parametrize('moment', ['nan', 'inf', '1'])
def test_magnetic_or_nonfinite_stru_moment_rejected(tmp_path, moment):
    path = tmp_path / 'STRU'
    path.write_text(stru_text('Direct', '0 0 0', moment=moment), encoding='utf-8')
    with pytest.raises(ValueError, match='nonmagnetic'):
        read_stru(path)


def test_json_magnetic_moments_do_not_silently_become_geometry_symmetry(tmp_path):
    path = tmp_path / 'material.json'
    path.write_text(json.dumps({'lattice_A': np.eye(3).tolist(), 'fractional_positions': [[0, 0, 0]],
                                'physical_types': ['A'], 'labels': ['A1'], 'magnetic_moments': [1]}))
    with pytest.raises(ValueError, match='magnetic'):
        read_material(path)


@pytest.mark.parametrize('text', ['', 'LATTICE_CONSTANT\n', 'LATTICE_CONSTANT\n1\nLATTICE_VECTORS\n1 0 0\n'])
def test_truncated_stru_fails_with_value_error_instead_of_index_error(tmp_path, text):
    path = tmp_path / 'STRU'
    path.write_text(text, encoding='utf-8')
    with pytest.raises(ValueError, match='STRU'):
        read_stru(path)


def test_nonobject_material_json_is_explicit_error(tmp_path):
    path = tmp_path / 'material.json'
    path.write_text('[]', encoding='utf-8')
    with pytest.raises(ValueError, match='JSON'):
        read_material(path)


@pytest.mark.parametrize('change', [
    {'labels': ['A1', 'A1']}, {'types': ['A', '']}, {'positions': [[0, 0, np.nan], [0, 0, 0]]},
    {'lattice': [[1, 0, 0], [1, 0, 0], [0, 0, 1]]},
])
def test_invalid_material_identity_and_geometry_rejected(change):
    args = dict(lattice=np.eye(3), positions=[[0, 0, 0], [.5, .5, .5]],
                types=['A', 'B'], labels=['A1', 'B1'], source={})
    args.update(change)
    with pytest.raises(ValueError):
        Material(**args)
