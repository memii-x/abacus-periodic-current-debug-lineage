import copy
import json

import numpy as np
import pytest

from rt_response_solver.observations import (ObservationBundle, field_profile_values,
                                           load_bundle, save_bundle, validate_bundle)
from response_fixtures import make_bundle


def test_bundle_roundtrip_preserves_raw_values_and_identity(tmp_path):
    bundle = make_bundle(0.05)
    path = save_bundle(bundle, tmp_path / 'native.json')
    restored = load_bundle(path)
    assert restored.metadata == bundle.metadata
    for name, value in bundle.arrays.items():
        np.testing.assert_array_equal(restored.arrays[name], value)
        assert not restored.arrays[name].flags.writeable
    with pytest.raises(FileExistsError):
        save_bundle(bundle, path)


def test_npz_integrity_and_units_are_checked(tmp_path):
    path = save_bundle(make_bundle(0.05), tmp_path / 'native.json')
    metadata = json.loads(path.read_text())
    metadata['arrays']['members']['force_eV_A']['unit'] = 'Ry/bohr'
    path.write_text(json.dumps(metadata))
    with pytest.raises(ValueError, match='shape/dtype/unit'):
        load_bundle(path)
    metadata['arrays']['members']['force_eV_A']['unit'] = 'eV/angstrom'
    path.write_text(json.dumps(metadata))
    with path.with_suffix('.npz').open('ab') as stream:
        stream.write(b'corrupted')
    with pytest.raises(ValueError, match='sha256'):
        load_bundle(path)


def test_continuous_profile_is_normalized_in_physical_time():
    profile = make_bundle(0.05).metadata['identity']['field_profile']
    values = field_profile_values(profile, [0, 100])
    np.testing.assert_array_equal(values[0], [0, 0, 0])
    np.testing.assert_allclose(values[-1], profile['amplitude_V_A'])


@pytest.mark.parametrize('kind', ['duplicate', 'nonfinite', 'shape', 'wrong_profile'])
def test_invalid_native_data_is_rejected(kind):
    bundle = make_bundle(0.05)
    arrays = {key: value.copy() for key, value in bundle.arrays.items()}
    if kind == 'duplicate':
        arrays['force_time_fs'][2] = arrays['force_time_fs'][1]
    elif kind == 'nonfinite':
        arrays['force_eV_A'][1, 0, 1] = np.nan
    elif kind == 'shape':
        arrays['force_eV_A'] = arrays['force_eV_A'][:, :1]
    else:
        arrays['field_V_A'] *= 1.001
    with pytest.raises(ValueError):
        validate_bundle(ObservationBundle(bundle.metadata, arrays))


@pytest.mark.parametrize('key', ['source', 'backend', 'binary', 'material', 'snapshot',
                                 'branch', 'field_profile', 'layout', 'physics'])
def test_missing_identity_is_rejected(key):
    bundle = make_bundle(0.05)
    metadata = copy.deepcopy(bundle.metadata)
    metadata['identity'].pop(key)
    with pytest.raises(ValueError, match='identity'):
        validate_bundle(ObservationBundle(metadata, bundle.arrays))


def test_unverified_force_and_polarization_conventions_are_rejected():
    bundle = make_bundle(0.05)
    metadata = copy.deepcopy(bundle.metadata)
    metadata['conventions']['force'] = 'electronic_only'
    with pytest.raises(ValueError, match='force'):
        validate_bundle(ObservationBundle(metadata, bundle.arrays))
    metadata = copy.deepcopy(bundle.metadata)
    metadata['conventions']['polarization'] = 'lattice_projection'
    with pytest.raises(ValueError, match='polarization'):
        validate_bundle(ObservationBundle(metadata, bundle.arrays))
