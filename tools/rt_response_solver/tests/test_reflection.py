import copy

import numpy as np
import pytest

from rt_response_solver.observations import ObservationBundle, field_profile_values
from rt_response_solver.reflection import estimate_reflected_pair
from response_fixtures import ZSTAR, make_bundle


def native_half(h):
    times = [0, 0.1, 0.2, 1.7, 1.8, 1.9, 2.0] if h == 0.05 else [0, 0.1, 0.2, 1.6, 1.8, 2.0]
    fixture = make_bundle(h, force_time=times, error=False)
    metadata = copy.deepcopy(fixture.metadata)
    metadata['identity']['field_profile']['t0_fs'] = 1.83
    arrays = copy.deepcopy(fixture.arrays)
    arrays['field_V_A'] = field_profile_values(metadata['identity']['field_profile'], arrays['field_time_fs'])
    response = ZSTAR[:, :, 1] + h**2 * np.arange(6).reshape(2, 3)
    shape = np.where(np.array(times) <= 0.2, 0, 0.5 + (np.array(times) - 1.83) * 0.2)
    arrays['force_eV_A'] = arrays['initial_force_eV_A'] + 1e-5 * shape[:, None, None] * response
    return ObservationBundle(metadata, arrays)


def test_independent_center_brackets_then_plateau_h2_preserves_raw():
    fine, coarse = native_half(0.05), native_half(0.1)
    original = fine.arrays['force_eV_A'].copy()
    pair = estimate_reflected_pair(fine, coarse, ['bec'])
    force = pair['observables']['force']
    np.testing.assert_allclose(force['fit']['directional_response'], ZSTAR[:, :, 1], atol=2e-11)
    assert force['fine']['center_bracket_time_fs'] == [1.8, 1.9]
    assert force['coarse']['center_bracket_time_fs'] == [1.8, 2.0]
    assert force['fine']['reflected_samples_are_observed'] is False
    assert force['fine']['plateau_is_measured'] is False
    np.testing.assert_array_equal(fine.arrays['force_eV_A'], original)
    assert pair['extrapolation']['time_alignment'] == 'independent_t0_interpolation_then_plateau_extrapolation'


def test_reflection_refuses_unobserved_center_and_large_sampling_gap():
    fine, coarse = native_half(0.05), native_half(0.1)
    arrays = dict(fine.arrays)
    arrays['force_time_fs'] = np.array([0, 0.1, 0.2, 1.7, 1.8])
    arrays['force_eV_A'] = arrays['force_eV_A'][:5]
    with pytest.raises(ValueError, match='bracketing'):
        estimate_reflected_pair(ObservationBundle(fine.metadata, arrays), coarse, ['bec'])
    arrays['force_time_fs'] = np.array([0, 0.1, 0.2, 1.0, 2.0])
    with pytest.raises(ValueError, match='unsampled interval'):
        estimate_reflected_pair(ObservationBundle(fine.metadata, arrays), coarse, ['bec'])

