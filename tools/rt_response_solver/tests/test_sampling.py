"""Native-clock stage selection only; these tests never launch ABACUS."""
import math

import pytest

from rt_response_solver import sampling
from rt_response_solver.sampling import plan_sampling, plan_segmented_sampling, sampling_options


def test_default_stages_select_only_a_few_actual_common_endpoints():
    fine, coarse = plan_segmented_sampling((.05, .1), 6.5, 3.0)
    assert coarse['stages']['initial']['electronic_steps'] == [0, 1, 2]
    assert coarse['stages']['middle']['electronic_steps'] == [28, 29, 30, 31, 32]
    assert coarse['stages']['late']['electronic_steps'] == [63, 64, 65]
    assert len(coarse['electronic_steps']) == 11
    assert fine['electronic_steps'] == [2 * step for step in coarse['electronic_steps']]
    assert fine['time_fs'] == pytest.approx(coarse['time_fs'], abs=1e-9)
    assert fine['t0_on_common_grid'] is True
    assert coarse['plateau_certified'] is False
    assert coarse['temporal_reflection_estimator'] == 'not_implemented'


def test_off_grid_center_is_reported_without_interpolated_observations():
    fine, coarse = plan_segmented_sampling((.05, .1), 6.5, 3.25, middle_points=3)
    assert coarse['t0_on_common_grid'] is False
    assert coarse['nearest_t0_sample_fs'] == pytest.approx(3.2)
    assert coarse['t0_offset_fs'] == pytest.approx(-.05)
    assert coarse['stages']['middle']['time_fs'] == pytest.approx([3.1, 3.2, 3.3])
    assert 3.25 not in coarse['time_fs']
    assert fine['time_fs'] == pytest.approx(coarse['time_fs'], abs=1e-9)


def test_non_nested_grids_use_their_actual_sparse_common_clock():
    fine, coarse = plan_segmented_sampling((.05, .06), .6, .31)
    assert fine['electronic_steps'] == [0, 6, 12]
    assert coarse['electronic_steps'] == [0, 5, 10]
    assert fine['stages']['middle']['actual_points'] == 3
    assert coarse['t0_on_common_grid'] is False


def test_float_encoding_noise_within_clock_tolerance_does_not_drop_common_points():
    fine, coarse = plan_segmented_sampling((.1, math.nextafter(.2, .3)), 2.0, 1.0)
    assert fine['electronic_steps'] == [2 * step for step in coarse['electronic_steps']]
    assert fine['time_fs'] == pytest.approx(coarse['time_fs'], abs=1e-9)


def test_overlapping_short_stages_deduplicate_and_keep_both_endpoints():
    fine, coarse = plan_segmented_sampling((.05, .1), .2, .1)
    assert fine['electronic_steps'] == [0, 2, 4]
    assert coarse['electronic_steps'] == [0, 1, 2]
    assert coarse['stages']['middle']['requested_points'] == 5
    assert coarse['stages']['middle']['actual_points'] == 3


def test_near_start_middle_stage_clips_and_reports_reflection_coverage():
    _, coarse = plan_segmented_sampling((.05, .1), 2.0, 0.0)
    middle = coarse['stages']['middle']
    assert middle['electronic_steps'] == [0, 1, 2]
    assert middle['points_before_t0'] == 0
    assert middle['points_at_t0'] == 1
    assert middle['points_after_t0'] == 2


def test_explicit_late_window_spreads_points_and_keeps_actual_trajectory_end():
    _, coarse = plan_segmented_sampling((.05, .1), 6.5, 3.0, plateau_window_fs=[4., 6.])
    assert coarse['stages']['late']['time_fs'] == pytest.approx([4., 5., 6.])
    assert coarse['time_fs'][-1] == 6.5
    assert coarse['stages']['late']['plateau_certified'] is False


def test_explicit_window_boundary_uses_timestamp_tolerance():
    _, coarse = plan_segmented_sampling((.05, .1), 1., .5,
                                        plateau_window_fs=[.1, .3], plateau_points=3)
    assert coarse['stages']['late']['time_fs'] == pytest.approx([.1, .2, .3])


def test_long_trajectory_uses_bounded_rank_queries(monkeypatch):
    calls = []
    original = sampling._common_sample_count

    def counted(*args):
        calls.append(None)
        return original(*args)

    monkeypatch.setattr(sampling, '_common_sample_count', counted)
    fine, coarse = plan_segmented_sampling((.0625, .125), 100_000_000., 50_000_000.)
    assert len(fine['electronic_steps']) == len(coarse['electronic_steps']) == 11
    assert fine['electronic_steps'][-1] == 1_600_000_000
    assert len(calls) < 1000


def test_numeric_tolerance_is_normalized_before_stage_coverage_comparisons():
    _, coarse = plan_segmented_sampling((.05, .1), 2., 1., time_tolerance_fs='1e-9')
    assert coarse['time_tolerance_fs'] == 1e-9
    assert coarse['stages']['middle']['points_at_t0'] == 1


def test_native_signed_step_limit_is_checked_before_selection():
    with pytest.raises(ValueError, match='signed 32-bit'):
        plan_segmented_sampling((.0625, .125), 1_000_000_000., 50_000_000.)


def test_final_input_frame_cannot_overflow_even_when_wire_step_fits():
    schedule = plan_segmented_sampling((.05, .1), 2., 1.)[0]
    with pytest.raises(ValueError, match='md_nstep=steps\\+1'):
        sampling.validate_sampling_contract(schedule, .05, sampling.MAX_NATIVE_STEP)


@pytest.mark.parametrize('kwargs,message', [
    ({'initial_points': 0}, 'initial_points'),
    ({'initial_points': True}, 'initial_points'),
    ({'middle_points': 2}, 'odd integer'),
    ({'middle_points': 4}, 'odd integer'),
    ({'middle_points': 3.0}, 'middle_points'),
    ({'plateau_points': -1}, 'plateau_points'),
    ({'initial_points': 4096}, '4096-entry'),
    ({'plateau_window_fs': [1., 1.]}, 'increasing'),
    ({'plateau_window_fs': [0., float('inf')]}, 'finite'),
    ({'plateau_window_fs': [0., 7.]}, 'inside'),
    ({'plateau_window_fs': [4.01, 4.09]}, 'fewer common'),
])
def test_invalid_stage_options_fail_before_any_run(kwargs, message):
    with pytest.raises(ValueError, match=message):
        plan_segmented_sampling((.05, .1), 6.5, 3.0, **kwargs)


@pytest.mark.parametrize('center', [-1., 7., float('nan'), True])
def test_unreachable_field_center_is_rejected(center):
    with pytest.raises(ValueError, match='field t0'):
        plan_segmented_sampling((.05, .1), 6.5, center)


def test_noncoincident_requested_trajectory_end_is_rejected():
    with pytest.raises(ValueError, match='both native time grids'):
        plan_segmented_sampling((.05, math.sqrt(2) * .05), 1., .5)


def test_legacy_mode_is_explicit_and_does_not_accept_silent_stage_options():
    assert sampling_options(None) == sampling_options('every_step') == {'mode': 'every_step'}
    assert sampling_options('segmented')['middle_points'] == 5
    with pytest.raises(ValueError, match='does not accept'):
        sampling_options({'mode': 'every_step', 'middle_points': 3})
    with pytest.raises(ValueError, match='unknown sampling option'):
        sampling_options({'mode': 'segmented', 'stride': 10})


@pytest.mark.parametrize('t0,end,expected', [
    (6.399923246539483, 6.6, [3.1, 3.2]),
    (5.934841976893384, 6.1, [2.9, 3.0]),
    (2.6604206105970483, 2.9, [1.3, 1.4]),
])
def test_quarter_probes_share_native_times_and_survive_half_run_selection(t0, end, expected):
    options = {'mode': 'segmented', 'quarter_points': 2, 'middle_points': 5, 'plateau_points': 1}
    fine, coarse = plan_sampling((.05, .1), end, t0, options, 1e-9)
    for schedule, dt in zip((fine, coarse), (.05, .1)):
        stage = schedule['stages']['quarter']
        assert stage['time_fs'] == pytest.approx(expected)
        assert stage['target_time_fs'] == pytest.approx(t0 / 2)
        assert stage['fraction_of_nominal_full_path'] == .25
        assert len(schedule['electronic_steps']) == 10
        assert schedule['electronic_steps'][-1] == round(end / dt)
        assert schedule['stages']['middle']['actual_points'] == 5
        assert all(time == step * dt for time, step in zip(schedule['time_fs'], schedule['electronic_steps']))
    assert fine['time_fs'] == pytest.approx(coarse['time_fs'], abs=1e-9)
    full = plan_sampling((.05, .1), 2 * end, t0, options, 1e-9)
    assert full[0]['stages']['quarter'] == fine['stages']['quarter']


def test_optional_quarter_deduplicates_on_short_non_nested_clocks():
    schedules = plan_sampling((.05, .06), .6, .31, {'quarter_points': 2}, 1e-9)
    assert schedules[0]['electronic_steps'] == [0, 6, 12]
    assert schedules[1]['electronic_steps'] == [0, 5, 10]
    assert schedules[0]['stages']['quarter']['time_fs'] == pytest.approx([0., .3])


def test_quarter_option_does_not_change_default_and_can_select_one_probe():
    assert plan_sampling((.05, .1), 6.5, 3., 'segmented', 1e-9) == plan_segmented_sampling(
        (.05, .1), 6.5, 3.)
    assert plan_sampling((.05, .1), 6.5, 3., 'every_step', 1e-9) is None
    one = plan_sampling((.05, .1), 6.5, 3.25, {'quarter_points': 1}, 1e-9)
    assert one[0]['stages']['quarter']['time_fs'] == pytest.approx([1.6])


@pytest.mark.parametrize('count', [-1, 3, True, 1.0, '2'])
def test_invalid_quarter_count_rejected_before_preparation(count):
    with pytest.raises(ValueError, match='quarter_points'):
        sampling_options({'quarter_points': count})
