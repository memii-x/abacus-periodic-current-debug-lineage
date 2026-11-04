"""Shared numerical eligibility for a two-timestep, native-clock response fit.

The clock check uses exact integer arithmetic on the supplied floating-point
steps/tolerance. Modular floor sums count coincident samples in logarithmic
time and constant space; even a long plan never constructs its trajectory arrays.
These are numerical interface gates, not physical convergence criteria.
"""
from fractions import Fraction
import math


DEFAULT_TIME_TOLERANCE_FS = 1e-9
MIN_COMMON_SAMPLES = 3
MAX_FINE_SQUARED_RATIO = 0.9


def _floor_sum(count, modulus, slope, intercept):
    """Sum floor((slope*i+intercept)/modulus), for 0<=i<count."""
    total = 0
    while True:
        if slope >= modulus:
            total += (count - 1) * count * (slope // modulus) // 2
            slope %= modulus
        if intercept >= modulus:
            total += count * (intercept // modulus)
            intercept %= modulus
        maximum = slope * count + intercept
        if maximum < modulus:
            return total
        count = maximum // modulus
        intercept = maximum % modulus
        modulus, slope = slope, modulus


def _residues_below(count, modulus, slope, threshold):
    if threshold <= 0:
        return 0
    if threshold >= modulus:
        return count
    above = (_floor_sum(count, modulus, slope, modulus - threshold)
             - _floor_sum(count, modulus, slope, 0))
    return count - above


def _common_sample_count(fine, coarse, tolerance, fine_steps, coarse_steps):
    denominator = math.lcm(fine.denominator, coarse.denominator, tolerance.denominator)
    fine_tick = fine.numerator * (denominator // fine.denominator)
    coarse_tick = coarse.numerator * (denominator // coarse.denominator)
    tolerance_tick = tolerance.numerator * (denominator // tolerance.denominator)
    # A positive coarse time can only match a fine sample through its last
    # endpoint plus tolerance. The nearest fine index is unique at this tolerance.
    last_coarse = min(coarse_steps, (fine_steps * fine_tick + tolerance_tick) // coarse_tick)
    count = last_coarse + 1
    low = _residues_below(count, fine_tick, coarse_tick, tolerance_tick + 1)
    high = count - _residues_below(count, fine_tick, coarse_tick, fine_tick - tolerance_tick)
    return low + high


def require_common_samples(time_fs, observable='trajectory'):
    """Apply the same minimum after real observable-clock/window intersection."""
    if len(time_fs) < MIN_COMMON_SAMPLES:
        raise ValueError('at least three common physical-time samples required for ' + observable)


def validate_timesteps(timesteps, duration_fs=None,
                       time_tolerance_fs=DEFAULT_TIME_TOLERANCE_FS):
    """Return a shared step contract, optionally checking the planned native clocks.

    Native clocks start at zero and sample each propagation endpoint. A supplied
    duration must end on both grids within the declared physical-time tolerance,
    and at least three native sample pairs must coincide within that tolerance.
    With no duration, the estimator checks its actual clocks after loading them.
    Returned ``propagation_steps`` can be used directly by input preparation.
    """
    try:
        raw_steps = list(timesteps)
        if len(raw_steps) != 2 or any(isinstance(value, bool) for value in raw_steps):
            raise ValueError('two increasing positive extrapolation timesteps required')
        fine, coarse = [float(value) for value in raw_steps]
        tolerance = float(time_tolerance_fs)
    except (TypeError, OverflowError, ValueError) as error:
        raise ValueError('two increasing positive extrapolation timesteps required') from error
    if not math.isfinite(fine) or not math.isfinite(coarse) or not 0 < fine < coarse:
        raise ValueError('two increasing positive extrapolation timesteps required')
    if not math.isfinite(tolerance) or not 0 < tolerance < fine * 1e-4:
        raise ValueError('timestamp tolerance must be positive and small relative to propagation steps')
    ratio_squared = (fine / coarse)**2
    if ratio_squared > MAX_FINE_SQUARED_RATIO:
        raise ValueError('timesteps too close for a stable two-point h^2 extrapolation')
    fine_squared, coarse_squared = fine * fine, coarse * coarse
    denominator = coarse_squared - fine_squared
    if not math.isfinite(denominator) or denominator <= 0:
        raise ValueError('timesteps exceed the supported finite h^2 arithmetic range')
    result = {'timesteps_fs': [fine, coarse], 'time_tolerance_fs': tolerance,
              'weights_fine_coarse': [coarse_squared / denominator, -fine_squared / denominator],
              'fine_squared_ratio': ratio_squared, 'maximum_fine_squared_ratio': MAX_FINE_SQUARED_RATIO,
              'minimum_common_samples': MIN_COMMON_SAMPLES,
              'scientific_acceptance': 'unassessed'}
    if duration_fs is not None:
        try:
            duration = float(duration_fs)
        except (TypeError, OverflowError, ValueError) as error:
            raise ValueError('positive finite duration_fs required') from error
        if isinstance(duration_fs, bool) or not math.isfinite(duration) or duration <= 0:
            raise ValueError('positive finite duration_fs required')
        physical_duration = Fraction.from_float(duration)
        fine_fraction = Fraction.from_float(fine)
        coarse_fraction = Fraction.from_float(coarse)
        tolerance_fraction = Fraction.from_float(tolerance)
        steps = [round(physical_duration / step) for step in (fine_fraction, coarse_fraction)]
        if any(count < 1 or abs(step * count - physical_duration) > tolerance_fraction
               for step, count in zip((fine_fraction, coarse_fraction), steps)):
            raise ValueError('duration must end on both native time grids within timestamp tolerance')
        common = _common_sample_count(fine_fraction, coarse_fraction, tolerance_fraction, *steps)
        if common < MIN_COMMON_SAMPLES:
            raise ValueError('at least three common physical-time samples required for planned trajectories')
        result.update(duration_fs=duration, propagation_steps=steps, common_native_samples=common,
                      clock_model='all_native_endpoints_from_zero; no interpolation',
                      clock_count_method='exact_integer_modular_floor_sums')
    return result
