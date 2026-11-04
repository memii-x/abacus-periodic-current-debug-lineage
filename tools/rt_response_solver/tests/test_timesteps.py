import math

import numpy as np
import pytest

from rt_response_solver.timesteps import require_common_samples, validate_timesteps


def test_default_pair_has_expected_weights_and_native_intersection():
    result = validate_timesteps((.05, .10), 6.5)
    assert result['propagation_steps'] == [130, 65]
    assert result['common_native_samples'] == 66
    assert result['weights_fine_coarse'] == pytest.approx([4 / 3, -1 / 3])


@pytest.mark.parametrize('steps,duration,message', [
    ((.05, .10), .10, 'three common physical-time'),
    ((.05, .06), .30, 'three common physical-time'),
    ((.05, .051), 2.55, 'timesteps too close'),
    ((.05, .10), .13, 'both native time grids'),
    ((.10, .05), .20, 'increasing positive'),
    ((.05, .05), .20, 'increasing positive'),
])
def test_unanalyzable_planned_pairs_are_rejected(steps, duration, message):
    with pytest.raises(ValueError, match=message):
        validate_timesteps(steps, duration)


def test_non_nested_but_sufficient_common_clock_is_supported():
    result = validate_timesteps((.05, .06), .60)
    assert result['propagation_steps'] == [12, 10]
    assert result['common_native_samples'] == 3


def test_floating_point_encoding_does_not_require_exact_decimal_commensurability():
    result = validate_timesteps((.1, np.nextafter(.2, .3)), 2.0)
    assert result['common_native_samples'] == 11
    assert result['propagation_steps'] == [20, 10]


def test_large_native_schedule_uses_integer_arithmetic_not_trajectory_arrays():
    result = validate_timesteps((.0625, .125), 100_000_000)
    assert result['propagation_steps'] == [1_600_000_000, 800_000_000]
    assert result['common_native_samples'] == 800_000_001
    assert result['clock_count_method'] == 'exact_integer_modular_floor_sums'


def test_modular_counter_matches_direct_small_native_clock_enumeration():
    for fine_integer in range(2, 10):
        for coarse_integer in range(fine_integer + 1, 13):
            fine, coarse = fine_integer / 100, coarse_integer / 100
            if (fine / coarse)**2 > .9:
                continue
            duration = math.lcm(fine_integer, coarse_integer) * .02
            result = validate_timesteps((fine, coarse), duration)
            fine_times = np.arange(result['propagation_steps'][0] + 1) * fine
            coarse_times = np.arange(result['propagation_steps'][1] + 1) * coarse
            expected = sum(np.any(abs(fine_times - time) <= 1e-9) for time in coarse_times)
            assert result['common_native_samples'] == expected


@pytest.mark.parametrize('time', [[], [0], [0, .1]])
def test_actual_observations_use_the_same_minimum(time):
    with pytest.raises(ValueError, match='three common physical-time.*force'):
        require_common_samples(time, 'force')


@pytest.mark.parametrize('steps,duration,tolerance', [
    ((0, .1), 1, 1e-9), ((True, 2), 4, 1e-9),
    ((.05, float('inf')), 1, 1e-9), ((.05, .1), float('nan'), 1e-9),
    ((.05, .1), 1, 0), ((.05, .1), 1, .05),
    ((1e200, 2e200), None, 1e-9),
])
def test_invalid_step_duration_and_clock_tolerance(steps, duration, tolerance):
    with pytest.raises(ValueError):
        validate_timesteps(steps, duration, tolerance)
