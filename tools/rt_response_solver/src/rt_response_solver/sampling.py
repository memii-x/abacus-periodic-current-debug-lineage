"""Small, explicit force schedules on actual shared native endpoint clocks.

The stages select observations without changing propagation. Response preparation
can explicitly use the same schedule for native Berry evaluation. A late window is a sampling request, not a certified physical plateau.
Prefix counts and binary rank selection avoid constructing a trajectory-sized
time array, including for long non-nested native clocks.
"""
from fractions import Fraction
import math

from .timesteps import DEFAULT_TIME_TOLERANCE_FS, _common_sample_count, validate_timesteps


SAMPLING_SCHEMA = 'abacus.rt-response.sampling.v1'
SAMPLING_CAPABILITY = 'explicit_force_steps_v1'
MAX_SAMPLING_POINTS = 4096
MAX_NATIVE_STEP = 2**31 - 1


def validate_sampling_contract(schedule, timestep_fs, propagation_steps):
    """Validate a serialized schedule before it can reach a native worker."""
    if (not isinstance(schedule, dict) or schedule.get('schema') != SAMPLING_SCHEMA
            or schedule.get('mode') != 'segmented'):
        raise ValueError('invalid segmented sampling schema or mode')
    if schedule.get('berry_evaluation') not in (None, 'explicit_berry_steps_v1'):
        raise ValueError('unsupported Berry sampling policy')
    if type(propagation_steps) is not int or not 1 <= propagation_steps < MAX_NATIVE_STEP:
        raise ValueError('segmented steps and md_nstep=steps+1 must fit the native signed 32-bit range')
    if (isinstance(timestep_fs, bool) or not isinstance(timestep_fs, (int, float))
            or not math.isfinite(timestep_fs) or timestep_fs <= 0):
        raise ValueError('sampling requires a finite positive timestep')
    tolerance = schedule.get('time_tolerance_fs')
    if (isinstance(tolerance, bool) or not isinstance(tolerance, (int, float))
            or not math.isfinite(tolerance) or not 0 < tolerance < timestep_fs * 1e-4):
        raise ValueError('invalid sampling physical-time tolerance')

    def check_clock(steps, times):
        if (not isinstance(steps, list) or not 1 <= len(steps) <= MAX_SAMPLING_POINTS
                or any(type(step) is not int or not 0 <= step <= propagation_steps for step in steps)
                or any(first >= second for first, second in zip(steps, steps[1:]))
                or not isinstance(times, list) or len(times) != len(steps)):
            raise ValueError('invalid explicit force sampling clock')
        for step, time in zip(steps, times):
            if (isinstance(time, bool) or not isinstance(time, (int, float))
                    or not math.isfinite(time) or abs(time - step * timestep_fs) > tolerance):
                raise ValueError('sampling times must equal their actual native electronic steps')

    steps = schedule.get('electronic_steps')
    check_clock(steps, schedule.get('time_fs'))
    if len(steps) < 3 or steps[0] != 0 or steps[-1] != propagation_steps:
        raise ValueError('sampling must keep at least three endpoints including zero and the final native step')
    selected = set(steps)
    stages = schedule.get('stages')
    required_stages = {'initial', 'middle', 'late'}
    if (not isinstance(stages, dict) or not required_stages.issubset(stages)
            or not set(stages).issubset(required_stages | {'quarter'})):
        raise ValueError('sampling requires explicit initial, middle and late stages')
    for stage in stages.values():
        if not isinstance(stage, dict):
            raise ValueError('invalid sampling stage')
        check_clock(stage.get('electronic_steps'), stage.get('time_fs'))
        if (not set(stage['electronic_steps']).issubset(selected)
                or type(stage.get('requested_points')) is not int or stage['requested_points'] < 1
                or type(stage.get('actual_points')) is not int
                or stage['actual_points'] != len(stage['electronic_steps'])
                or stage['actual_points'] > stage['requested_points']):
            raise ValueError('sampling stage inventory does not match its explicit selected endpoints')


def sampling_options(value):
    """Normalize the explicit API option; None retains legacy every-step output."""
    if value is None:
        return {'mode': 'every_step'}
    if isinstance(value, str):
        value = {'mode': value}
    if not isinstance(value, dict):
        raise ValueError('sampling must be every_step, segmented or an options object')
    options = dict(value)
    mode = options.pop('mode', 'segmented')
    if mode == 'every_step':
        if options:
            raise ValueError('every_step sampling does not accept segmented stage options')
        return {'mode': mode}
    if mode != 'segmented':
        raise ValueError('sampling mode must be every_step or segmented')
    counts = {}
    for name, default in (('initial_points', 3), ('middle_points', 5), ('plateau_points', 3)):
        count = options.pop(name, default)
        if type(count) is not int or not 1 <= count <= MAX_SAMPLING_POINTS:
            raise ValueError(name + ' must be a positive integer no greater than 4096')
        counts[name] = count
    middle = counts['middle_points']
    if middle < 3 or middle % 2 != 1:
        raise ValueError('middle_points must be an odd integer of at least three')
    quarter_points = options.pop('quarter_points', 0)
    if type(quarter_points) is not int or quarter_points not in (0, 1, 2):
        raise ValueError('quarter_points must be 0, 1 or 2')
    # Reserve two entries for mandatory trajectory endpoints outside the stages.
    if sum(counts.values()) + quarter_points + 2 > MAX_SAMPLING_POINTS:
        raise ValueError('segmented sampling exceeds the 4096-entry schedule limit')
    window = options.pop('plateau_window_fs', None)
    if options:
        raise ValueError('unknown sampling option: ' + ', '.join(sorted(options)))
    if window is not None:
        try:
            raw = list(window)
            if len(raw) != 2 or any(isinstance(item, bool) for item in raw):
                raise ValueError
            window = [float(item) for item in raw]
            if not all(math.isfinite(item) for item in window) or not 0 <= window[0] < window[1]:
                raise ValueError
        except (TypeError, ValueError, OverflowError) as error:
            raise ValueError('plateau_window_fs must contain two increasing nonnegative finite times') from error
    return {'mode': mode, **counts, 'quarter_points': quarter_points, 'plateau_window_fs': window}


class _CommonClock:
    """Order statistics of coincident native samples, with bounded cached work."""

    def __init__(self, contract):
        self.steps = contract['propagation_steps']
        self.fine, self.coarse = [Fraction.from_float(step) for step in contract['timesteps_fs']]
        self.tolerance = Fraction.from_float(contract['time_tolerance_fs'])
        self.count = contract['common_native_samples']
        self._prefix_cache = {}
        self._pair_cache = {}
        if abs(self.fine * self.steps[0] - self.coarse * self.steps[1]) > self.tolerance:
            raise ValueError('segmented sampling requires the final endpoint on both common native clocks')

    def prefix(self, coarse_index):
        if coarse_index < 0:
            return 0
        coarse_index = min(coarse_index, self.steps[1])
        if coarse_index not in self._prefix_cache:
            self._prefix_cache[coarse_index] = _common_sample_count(
                self.fine, self.coarse, self.tolerance, self.steps[0], coarse_index)
        return self._prefix_cache[coarse_index]

    def pair(self, rank):
        if rank not in self._pair_cache:
            if not 0 <= rank < self.count:
                raise ValueError('common native sample rank is outside the trajectory')
            low = 0
            high = self.steps[1]
            while low < high:
                middle = (low + high) // 2
                if self.prefix(middle) > rank:
                    high = middle
                else:
                    low = middle + 1
            fine_index = round(self.coarse * low / self.fine)
            if (not 0 <= fine_index <= self.steps[0]
                    or abs(self.fine * fine_index - self.coarse * low) > self.tolerance):
                raise ValueError('selected time does not belong to both native clocks')
            self._pair_cache[rank] = (fine_index, low)
        return self._pair_cache[rank]

    def nearest_rank(self, time_fs):
        before = self.prefix(math.floor(time_fs / self.coarse))
        candidates = {max(0, before - 1), min(self.count - 1, before)}
        return min(candidates, key=lambda rank: (abs(self.coarse * self.pair(rank)[1] - time_fs), rank))

    def window_ranks(self, start, end):
        first = self.prefix(math.ceil(start / self.coarse) - 1)
        stop = self.prefix(math.floor(end / self.coarse))
        return first, stop


def plan_segmented_sampling(timesteps, duration_fs, t0_fs, *, initial_points=3,
                            middle_points=5, plateau_points=3, plateau_window_fs=None,
                            time_tolerance_fs=DEFAULT_TIME_TOLERANCE_FS):
    """Return fine/coarse force schedules using a few common samples near t0.

    Initial and default late stages clip to short trajectories. The middle stage
    keeps the nearest actual common endpoint and its immediate neighbours; it
    never interpolates a force at an off-grid field center. An explicit late
    window must contain the requested number of common endpoints and spreads
    its points uniformly by their common-clock rank.
    """
    options = sampling_options({'mode': 'segmented', 'initial_points': initial_points,
                                'middle_points': middle_points, 'plateau_points': plateau_points,
                                'plateau_window_fs': plateau_window_fs})
    contract = validate_timesteps(timesteps, duration_fs, time_tolerance_fs)
    time_tolerance_fs = contract['time_tolerance_fs']
    if any(count >= MAX_NATIVE_STEP for count in contract['propagation_steps']):
        raise ValueError('segmented steps and md_nstep=steps+1 must fit the native signed 32-bit range')
    try:
        center = float(t0_fs)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError('segmented sampling requires a finite field t0 inside the trajectory') from error
    if isinstance(t0_fs, bool) or not math.isfinite(center) or not 0 <= center <= contract['duration_fs']:
        raise ValueError('segmented sampling requires field t0 inside [0, duration_fs]')
    window = options['plateau_window_fs']
    if window is not None and window[1] > contract['duration_fs']:
        raise ValueError('plateau_window_fs must lie inside the requested trajectory')
    clock = _CommonClock(contract)
    nearest = clock.nearest_rank(Fraction.from_float(center))
    half_middle = middle_points // 2
    ranks = {
        'initial': list(range(min(initial_points, clock.count))),
        'middle': list(range(max(0, nearest - half_middle), min(clock.count, nearest + half_middle + 1))),
    }
    if window is None:
        ranks['late'] = list(range(max(0, clock.count - plateau_points), clock.count))
        late_selection = 'last_common_native_samples'
    else:
        first, stop = clock.window_ranks(Fraction.from_float(window[0]) - clock.tolerance,
                                         Fraction.from_float(window[1]) + clock.tolerance)
        available = stop - first
        if available < plateau_points:
            raise ValueError('plateau_window_fs has fewer common native samples than plateau_points')
        if plateau_points == 1:
            ranks['late'] = [stop - 1]
        else:
            ranks['late'] = [first + round(Fraction(index * (available - 1), plateau_points - 1))
                             for index in range(plateau_points)]
        late_selection = 'uniform_common_rank_within_requested_window'
    selected = sorted({0, clock.count - 1, *(rank for stage in ranks.values() for rank in stage)})
    if not 3 <= len(selected) <= MAX_SAMPLING_POINTS:
        raise ValueError('segmented sampling requires between three and 4096 unique common endpoints')
    pairs = {rank: clock.pair(rank) for rank in selected}
    results = []
    for branch_index, timestep in enumerate(contract['timesteps_fs']):
        electronic_steps = [pairs[rank][branch_index] for rank in selected]
        actual_times = [step * timestep for step in electronic_steps]
        nearest_time = pairs[nearest][branch_index] * timestep
        stages = {}
        for stage, stage_ranks in ranks.items():
            stage_steps = [pairs[rank][branch_index] for rank in stage_ranks]
            requested = options[{'initial': 'initial_points', 'middle': 'middle_points', 'late': 'plateau_points'}[stage]]
            stages[stage] = {'electronic_steps': stage_steps,
                             'time_fs': [step * timestep for step in stage_steps],
                             'requested_points': requested, 'actual_points': len(stage_steps)}
        middle_times = stages['middle']['time_fs']
        stages['middle'].update(
            purpose='validate_temporal_reflection_for_early_plateau_prediction',
            points_before_t0=sum(time < center - time_tolerance_fs for time in middle_times),
            points_at_t0=sum(abs(time - center) <= time_tolerance_fs for time in middle_times),
            points_after_t0=sum(time > center + time_tolerance_fs for time in middle_times))
        stages['late'].update(selection=late_selection, requested_window_fs=window, plateau_certified=False)
        schedule = {'schema': SAMPLING_SCHEMA, 'mode': 'segmented',
                    'electronic_steps': electronic_steps, 'time_fs': actual_times,
                    'stages': stages, 't0_fs': center,
                    'nearest_t0_sample_fs': nearest_time, 't0_offset_fs': nearest_time - center,
                    't0_on_common_grid': abs(nearest_time - center) <= time_tolerance_fs,
                    'time_tolerance_fs': time_tolerance_fs,
                    'common_native_samples': clock.count,
                    'clock_model': 'common_native_endpoints_from_zero; no interpolation',
                    'selection_method': 'exact_modular_prefix_count_binary_rank_selection',
                    'propagation_unchanged': True, 'plateau_certified': False,
                    'temporal_reflection_estimator': 'not_implemented'}
        validate_sampling_contract(schedule, timestep, contract['propagation_steps'][branch_index])
        results.append(schedule)
    return results


def plan_sampling(timesteps, duration_fs, t0_fs, options, time_tolerance_fs):
    """Plan stages and optional one/two diagnostic samples near t0/2.

    The quarter refers to the nominal complete path from zero to 2*t0, even
    when this run stops near t0. Extra points are native endpoints;
    they can help diagnose Berry branches but cannot certify hidden intervals.
    """
    options = sampling_options(options)
    if options['mode'] == 'every_step':
        return None
    schedules = plan_segmented_sampling(
        timesteps, duration_fs, t0_fs, initial_points=options['initial_points'],
        middle_points=options['middle_points'], plateau_points=options['plateau_points'],
        plateau_window_fs=options['plateau_window_fs'], time_tolerance_fs=time_tolerance_fs)
    count = options['quarter_points']
    if count == 0:
        return schedules
    contract = validate_timesteps(timesteps, duration_fs, time_tolerance_fs)
    clock = _CommonClock(contract)
    target = Fraction.from_float(float(t0_fs)) / 2
    nearest = clock.nearest_rank(target)
    candidates = range(max(0, nearest - 1), min(clock.count, nearest + 2))
    ranks = sorted(sorted(candidates, key=lambda rank: (
        abs(clock.coarse * clock.pair(rank)[1] - target), rank))[:count])
    for branch_index, schedule in enumerate(schedules):
        timestep = contract['timesteps_fs'][branch_index]
        extra_steps = [clock.pair(rank)[branch_index] for rank in ranks]
        schedule['stages']['quarter'] = {
            'electronic_steps': extra_steps, 'time_fs': [step * timestep for step in extra_steps],
            'requested_points': count, 'actual_points': len(extra_steps),
            'target_time_fs': float(target), 'fraction_of_t0': .5,
            'fraction_of_nominal_full_path': .25, 'nominal_full_path_end_fs': 2 * float(t0_fs),
            'purpose': 'sparse_polarization_branch_diagnostic',
            'does_not_certify_unobserved_intervals': True}
        schedule['electronic_steps'] = sorted(set(schedule['electronic_steps']) | set(extra_steps))
        schedule['time_fs'] = [step * timestep for step in schedule['electronic_steps']]
        validate_sampling_contract(schedule, timestep, contract['propagation_steps'][branch_index])
    return schedules
