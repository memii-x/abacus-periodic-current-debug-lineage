#include "source_base/constants.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_estate/module_pot/td_field_profiles.h"
#include "source_io/module_parameter/input_parameter.h"

#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace
{

TEST(TDFieldProfileTest, ShiftedErfPhysicalTimeAndNormalizedPlateau)
{
    elecstate::TDErfProfile ramp(0.5, 2.0, 3.0);
    EXPECT_DOUBLE_EQ(ramp.electric_field(elecstate::TDFieldSample(0, 0, 2, 0.0)), 0.0);
    const double c = 0.5 * std::erfc(1.0);
    EXPECT_NEAR(ramp.electric_field(elecstate::TDFieldSample(4, 1, 2, 2.0)),
                3.0 * (0.5 - c) / (1.0 - c), 1.0e-14);
    EXPECT_NEAR(ramp.electric_field(elecstate::TDFieldSample(20, 0, 2, 40.0)), 3.0, 1.0e-14);
    elecstate::TDErfProfile tail_underflow(1.0, 40.0, -2.0);
    EXPECT_DOUBLE_EQ(tail_underflow.electric_field(elecstate::TDFieldSample(0, 0, 2, 0.0)), 0.0);
    EXPECT_DOUBLE_EQ(tail_underflow.electric_field(elecstate::TDFieldSample(0, 0, 2, 40.0)), -1.0);
}

TEST(TDFieldProfileTest, ShiftedErfJetMatchesAnalyticAndFiniteDifference)
{
    const double rate = 0.75;
    const double center = 2.4;
    const double amplitude = -0.6;
    const double time = center + 0.37;
    const double h = 1.0e-3;
    elecstate::TDErfProfile ramp(rate, center, amplitude);
    elecstate::TDElectricFieldJet jet;
    ASSERT_TRUE(ramp.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, time), jet));
    EXPECT_DOUBLE_EQ(jet.value_ha, ramp.electric_field(elecstate::TDFieldSample(0, 0, 1, time)));

    const auto field = [&ramp](const double t) { return ramp.electric_field(elecstate::TDFieldSample(0, 0, 1, t)); };
    const double first_difference = (field(time + h) - field(time - h)) / (2.0 * h);
    const double second_difference = (field(time + h) - 2.0 * field(time) + field(time - h)) / (h * h);
    EXPECT_NEAR(jet.first_derivative_ha_per_au_time, first_difference, 1.0e-7);
    EXPECT_NEAR(jet.second_derivative_ha_per_au_time2, second_difference, 1.0e-6);

    const double left_tail = 0.5 * std::erfc(rate * center);
    const double normalization = std::sqrt(ModuleBase::PI) * (1.0 - left_tail);
    const double gaussian = std::exp(-rate * rate * (time - center) * (time - center));
    EXPECT_NEAR(jet.first_derivative_ha_per_au_time, amplitude * rate * gaussian / normalization, 1.0e-15);
    EXPECT_NEAR(jet.second_derivative_ha_per_au_time2,
                -2.0 * amplitude * rate * rate * rate * (time - center) * gaussian / normalization,
                1.0e-15);

    elecstate::TDElectricFieldJet remote_tail;
    ASSERT_TRUE(ramp.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 1000.0), remote_tail));
    EXPECT_DOUBLE_EQ(remote_tail.first_derivative_ha_per_au_time, 0.0);
    EXPECT_DOUBLE_EQ(remote_tail.second_derivative_ha_per_au_time2, 0.0);
}

TEST(TDFieldProfileTest, UnsupportedAndInvalidJetsLeaveOutputUnchanged)
{
    elecstate::TDGaussianProfile gaussian(0.4, 0.2, 1.5, 0.0, 1.0, 0.1);
    elecstate::TDElectricFieldJet jet;
    jet.value_ha = 7.0;
    jet.first_derivative_ha_per_au_time = 8.0;
    jet.second_derivative_ha_per_au_time2 = 9.0;
    EXPECT_FALSE(gaussian.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.2), jet));
    EXPECT_DOUBLE_EQ(jet.value_ha, 7.0);
    EXPECT_DOUBLE_EQ(jet.first_derivative_ha_per_au_time, 8.0);
    EXPECT_DOUBLE_EQ(jet.second_derivative_ha_per_au_time2, 9.0);

    elecstate::TDErfProfile invalid(std::numeric_limits<double>::infinity(), 0.0, 1.0);
    EXPECT_FALSE(invalid.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.2), jet));
    EXPECT_DOUBLE_EQ(jet.value_ha, 7.0);
    EXPECT_DOUBLE_EQ(jet.first_derivative_ha_per_au_time, 8.0);
    EXPECT_DOUBLE_EQ(jet.second_derivative_ha_per_au_time2, 9.0);
}

TEST(TDFieldProfileTest, ErfJetCenterSignsAndExtremeFiniteScale)
{
    elecstate::TDErfProfile ramp(2.0, 1.0, 0.7);
    elecstate::TDElectricFieldJet jet;
    ASSERT_TRUE(ramp.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 1.0), jet));
    EXPECT_DOUBLE_EQ(jet.second_derivative_ha_per_au_time2, 0.0);
    ASSERT_TRUE(ramp.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.9), jet));
    EXPECT_GT(jet.second_derivative_ha_per_au_time2, 0.0);
    ASSERT_TRUE(ramp.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 1.1), jet));
    EXPECT_LT(jet.second_derivative_ha_per_au_time2, 0.0);

    // Gaussian tails can still have representable derivatives when their
    // physical prefactors are large: an x-only underflow cutoff is invalid.
    const double rate = 1.0e308;
    const double amplitude = 1.0e308;
    const double time = 40.1 / rate;
    elecstate::TDErfProfile extreme(rate, 0.0, amplitude);
    ASSERT_TRUE(extreme.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, time), jet));
    EXPECT_GT(jet.first_derivative_ha_per_au_time, 0.0);
    EXPECT_LT(jet.second_derivative_ha_per_au_time2, 0.0);
    const double x = rate * time;
    const double first_log = std::log(amplitude) + std::log(rate) - x * x
        - std::log(0.5 * std::sqrt(ModuleBase::PI));
    const double expected_first = std::exp(first_log);
    const double second_log = std::log(2.0) + std::log(amplitude) + 2.0 * std::log(rate)
        + std::log(x) - x * x - std::log(0.5 * std::sqrt(ModuleBase::PI));
    const double expected_second = -std::exp(second_log);
    EXPECT_NEAR(jet.first_derivative_ha_per_au_time / expected_first, 1.0, 1.0e-12);
    EXPECT_NEAR(jet.second_derivative_ha_per_au_time2 / expected_second, 1.0, 1.0e-12);
}

TEST(TDFieldProfileTest, InvalidDomainOrOverflowDoesNotPublishJet)
{
    for (const double rate : {0.0, -0.5, std::numeric_limits<double>::quiet_NaN()})
    {
        elecstate::TDErfProfile invalid(rate, 0.0, 1.0);
        elecstate::TDElectricFieldJet output;
        output.value_ha = 11.0;
        output.first_derivative_ha_per_au_time = 12.0;
        output.second_derivative_ha_per_au_time2 = 13.0;
        EXPECT_FALSE(invalid.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.2), output));
        EXPECT_DOUBLE_EQ(output.value_ha, 11.0);
        EXPECT_DOUBLE_EQ(output.first_derivative_ha_per_au_time, 12.0);
        EXPECT_DOUBLE_EQ(output.second_derivative_ha_per_au_time2, 13.0);
    }
    elecstate::TDErfProfile negative_center(1.0, -1.0, 1.0);
    elecstate::TDErfProfile overflow(1.0e308, 0.0, 1.0e308);
    elecstate::TDElectricFieldJet output;
    output.value_ha = 17.0;
    EXPECT_FALSE(negative_center.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.0), output));
    EXPECT_FALSE(overflow.electric_field_jet(elecstate::TDFieldSample(0, 0, 1, 0.0), output));
    EXPECT_DOUBLE_EQ(output.value_ha, 17.0);
}

TEST(TDFieldManagerTest, ContinuousErfJetSumsPureProfilesWithoutChangingState)
{
    Input_para input;
    input.td_vext = true;
    input.td_stype = 2;
    input.td_tstart = 1;
    input.td_tend = 5;
    input.td_dt = 0.08;
    input.td_ttype = {5, 5, 5};
    input.td_vext_dire = {2, 2, 1};
    input.td_erf_rate = {0.5, 0.3, 0.8};
    input.td_erf_t0 = {0.1, 0.2, 0.15};
    input.td_erf_amp = {0.016, -0.004, 0.008};
    const auto manager = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    manager->prepare_arrival(1);
    manager->prepare_arrival(2);

    const double time_ha = 2.5 * manager->dt_ha();
    elecstate::TDElectricFieldVectorJet jet;
    ASSERT_TRUE(manager->electric_field_jet_at_time(time_ha, jet));

    const double conversion = ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
    double expected_value[3] = {0.0, 0.0, 0.0};
    double expected_first[3] = {0.0, 0.0, 0.0};
    double expected_second[3] = {0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < input.td_erf_rate.size(); ++i)
    {
        const double rate = input.td_erf_rate[i] * ModuleBase::AU_to_FS;
        const double center = input.td_erf_t0[i] / ModuleBase::AU_to_FS;
        const double amplitude = input.td_erf_amp[i] * conversion;
        const double x = rate * (time_ha - center);
        const double left_tail = 0.5 * std::erfc(rate * center);
        const double normalization = 1.0 - left_tail;
        const double gaussian = std::exp(-x * x);
        const int direction = input.td_vext_dire[i] - 1;
        expected_value[direction] += amplitude * (0.5 * std::erfc(-x) - left_tail) / normalization;
        expected_first[direction] += amplitude * rate * gaussian / (std::sqrt(ModuleBase::PI) * normalization);
        expected_second[direction]
            += -2.0 * amplitude * rate * rate * rate * (time_ha - center) * gaussian / (std::sqrt(ModuleBase::PI) * normalization);
    }
    for (int direction = 0; direction < 3; ++direction)
    {
        EXPECT_NEAR(jet.value_ha[direction], expected_value[direction], 1.0e-15);
        EXPECT_NEAR(jet.first_derivative_ha_per_au_time[direction], expected_first[direction], 1.0e-15);
        EXPECT_NEAR(jet.second_derivative_ha_per_au_time2[direction], expected_second[direction], 1.0e-15);
    }

    const int step_before = manager->current_step();
    const bool active_before = manager->active();
    const auto field_values_before = manager->field_vals_ha();
    const auto field_before = manager->efield_ha();
    const auto left_before = manager->A_left_ha();
    const auto right_before = manager->A_right_ha();
    const auto prop_before = manager->A_prop_ha();
    elecstate::TDElectricFieldVectorJet repeated;
    ASSERT_TRUE(manager->electric_field_jet_at_time(time_ha, repeated));
    EXPECT_EQ(manager->current_step(), step_before);
    EXPECT_EQ(manager->active(), active_before);
    EXPECT_EQ(manager->field_vals_ha(), field_values_before);
    EXPECT_EQ(manager->efield_ha(), field_before);
    EXPECT_EQ(manager->A_left_ha(), left_before);
    EXPECT_EQ(manager->A_right_ha(), right_before);
    EXPECT_EQ(manager->A_prop_ha(), prop_before);
    EXPECT_EQ(repeated.value_ha, jet.value_ha);
    EXPECT_EQ(repeated.first_derivative_ha_per_au_time, jet.first_derivative_ha_per_au_time);
    EXPECT_EQ(repeated.second_derivative_ha_per_au_time2, jet.second_derivative_ha_per_au_time2);

    const auto expect_unsupported_unchanged = [&manager](const double time) {
        elecstate::TDElectricFieldVectorJet output;
        output.value_ha.set(11.0, 12.0, 13.0);
        output.first_derivative_ha_per_au_time.set(21.0, 22.0, 23.0);
        output.second_derivative_ha_per_au_time2.set(31.0, 32.0, 33.0);
        EXPECT_FALSE(manager->electric_field_jet_at_time(time, output));
        EXPECT_DOUBLE_EQ(output.value_ha.x, 11.0);
        EXPECT_DOUBLE_EQ(output.value_ha.y, 12.0);
        EXPECT_DOUBLE_EQ(output.value_ha.z, 13.0);
        EXPECT_DOUBLE_EQ(output.first_derivative_ha_per_au_time.x, 21.0);
        EXPECT_DOUBLE_EQ(output.first_derivative_ha_per_au_time.y, 22.0);
        EXPECT_DOUBLE_EQ(output.first_derivative_ha_per_au_time.z, 23.0);
        EXPECT_DOUBLE_EQ(output.second_derivative_ha_per_au_time2.x, 31.0);
        EXPECT_DOUBLE_EQ(output.second_derivative_ha_per_au_time2.y, 32.0);
        EXPECT_DOUBLE_EQ(output.second_derivative_ha_per_au_time2.z, 33.0);
    };
    expect_unsupported_unchanged(input.td_tstart * manager->dt_ha());
    expect_unsupported_unchanged(input.td_tend * manager->dt_ha());
    expect_unsupported_unchanged(std::numeric_limits<double>::quiet_NaN());
}

TEST(TDFieldManagerTest, ContinuousJetRejectsMixedProfilesAndFileSamples)
{
    Input_para mixed;
    mixed.td_vext = true;
    mixed.td_stype = 2;
    mixed.td_tstart = 0;
    mixed.td_tend = 4;
    mixed.td_dt = 0.1;
    mixed.td_ttype = {5, 0};
    mixed.td_vext_dire = {1, 2};
    mixed.td_erf_rate = {0.5};
    mixed.td_erf_t0 = {0.1};
    mixed.td_erf_amp = {0.016};
    mixed.td_gauss_freq = {0.2};
    mixed.td_gauss_phase = {0.0};
    mixed.td_gauss_sigma = {0.1};
    mixed.td_gauss_t0 = {0.0};
    mixed.td_gauss_amp = {0.004};
    const auto mixed_manager = elecstate::create_td_field_manager(mixed);
    elecstate::TDElectricFieldVectorJet output;
    output.value_ha.set(1.0, 2.0, 3.0);
    EXPECT_FALSE(mixed_manager->electric_field_jet_at_time(2.0 * mixed_manager->dt_ha(), output));
    EXPECT_DOUBLE_EQ(output.value_ha.x, 1.0);
    EXPECT_DOUBLE_EQ(output.value_ha.y, 2.0);
    EXPECT_DOUBLE_EQ(output.value_ha.z, 3.0);

    Input_para disabled;
    disabled.td_vext = false;
    disabled.td_stype = 2;
    disabled.td_dt = 0.1;
    const auto disabled_manager = elecstate::create_td_field_manager(disabled);
    ASSERT_TRUE(disabled_manager->electric_field_jet_at_time(0.0, output));
    EXPECT_DOUBLE_EQ(output.value_ha.norm(), 0.0);
    EXPECT_DOUBLE_EQ(output.first_derivative_ha_per_au_time.norm(), 0.0);
    EXPECT_DOUBLE_EQ(output.second_derivative_ha_per_au_time2.norm(), 0.0);

    disabled_manager->set_A_samples({{0.1, 0.2, 0.3}});
    output.value_ha.set(4.0, 5.0, 6.0);
    EXPECT_FALSE(disabled_manager->electric_field_jet_at_time(0.0, output));
    EXPECT_DOUBLE_EQ(output.value_ha.x, 4.0);
    EXPECT_DOUBLE_EQ(output.value_ha.y, 5.0);
    EXPECT_DOUBLE_EQ(output.value_ha.z, 6.0);

    Input_para invalid_dt;
    invalid_dt.td_vext = false;
    invalid_dt.td_stype = 2;
    invalid_dt.td_dt = std::numeric_limits<double>::quiet_NaN();
    const auto invalid_manager = elecstate::create_td_field_manager(invalid_dt);
    EXPECT_FALSE(invalid_manager->electric_field_jet_at_time(0.0, output));
    EXPECT_DOUBLE_EQ(output.value_ha.x, 4.0);
    EXPECT_DOUBLE_EQ(output.value_ha.y, 5.0);
    EXPECT_DOUBLE_EQ(output.value_ha.z, 6.0);
}

namespace
{
Input_para midpoint_field_input(const double dt_fs)
{
    Input_para input;
    input.td_vext = true;
    input.td_stype = 2;
    input.td_tstart = 0;
    input.td_tend = 500;
    input.td_dt = dt_fs;
    input.td_ttype = {5, 5, 5};
    input.td_vext_dire = {2, 2, 1};
    input.td_erf_rate = {0.5, 0.3, 0.8};
    input.td_erf_t0 = {0.1, 0.2, 0.15};
    input.td_erf_amp = {0.016, -0.004, 0.008};
    return input;
}

double erf_field_primitive(const Input_para& input, const int direction, const double time_ha)
{
    double result = 0.0;
    for (std::size_t occurrence = 0; occurrence < input.td_erf_rate.size(); ++occurrence)
    {
        if (input.td_vext_dire[occurrence] - 1 != direction) { continue; }
        const double rate = input.td_erf_rate[occurrence] * ModuleBase::AU_to_FS;
        const double center = input.td_erf_t0[occurrence] / ModuleBase::AU_to_FS;
        const double amplitude = input.td_erf_amp[occurrence] * ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
        const double tail = 0.5 * std::erfc(rate * center);
        const double x = rate * (time_ha - center);
        const double value = 0.5 * ((time_ha - center) * std::erfc(-x)
            + std::exp(-x * x) / (rate * std::sqrt(ModuleBase::PI))) - tail * time_ha;
        result += amplitude * value / (1.0 - tail);
    }
    return result;
}
}

TEST(TDFieldManagerTest, PhysicalTimePotentialMatchesPrimitiveAndPreservesState)
{
    const auto input = midpoint_field_input(0.04);
    const auto queried = elecstate::create_td_field_manager(input);
    const auto control = elecstate::create_td_field_manager(input);
    for (int step = 0; step <= 10; ++step)
    {
        queried->prepare_arrival(step);
        control->prepare_arrival(step);
    }
    const int step_before = queried->current_step();
    const bool active_before = queried->active();
    const auto field_before = queried->efield_ha();
    const auto values_before = queried->field_vals_ha();
    const auto left_before = queried->A_left_ha();
    const auto right_before = queried->A_right_ha();
    const auto prop_before = queried->A_prop_ha();
    const auto state_before = queried->A_state_ha();
    const double left_time = 9.0 * queried->dt_ha();
    const double right_time = 10.0 * queried->dt_ha();
    ModuleBase::Vector3<double> potential;
    // Query out of order and repeatedly, without advancing the shared clock.
    for (const double fraction : {0.75, 0.0, 0.5, 0.25, 1.0, 0.5})
    {
        const double time = left_time + fraction * (right_time - left_time);
        ASSERT_TRUE(queried->vector_potential_at_time(time, potential));
        for (int direction = 0; direction < 3; ++direction)
        {
            const double exact = left_before[direction] - erf_field_primitive(input, direction, time)
                + erf_field_primitive(input, direction, left_time);
            EXPECT_NEAR(potential[direction], exact, 3.0e-13);
        }
    }
    ASSERT_TRUE(queried->vector_potential_at_time(left_time, potential));
    EXPECT_EQ(potential, left_before);
    ASSERT_TRUE(queried->vector_potential_at_time(right_time, potential));
    EXPECT_EQ(potential, right_before);
    EXPECT_EQ(queried->current_step(), step_before);
    EXPECT_EQ(queried->active(), active_before);
    EXPECT_EQ(queried->efield_ha(), field_before);
    EXPECT_EQ(queried->field_vals_ha(), values_before);
    EXPECT_EQ(queried->A_left_ha(), left_before);
    EXPECT_EQ(queried->A_right_ha(), right_before);
    EXPECT_EQ(queried->A_prop_ha(), prop_before);
    EXPECT_EQ(queried->A_state_ha(), state_before);
    queried->prepare_arrival(11);
    control->prepare_arrival(11);
    EXPECT_EQ(queried->efield_ha(), control->efield_ha());
    EXPECT_EQ(queried->field_vals_ha(), control->field_vals_ha());
    EXPECT_EQ(queried->A_left_ha(), control->A_left_ha());
    EXPECT_EQ(queried->A_right_ha(), control->A_right_ha());
    EXPECT_EQ(queried->A_prop_ha(), control->A_prop_ha());

    // The older prepare_interval API samples the left endpoint but still owns
    // the same complete physical interval and must remain queryable.
    const auto left_sampled = elecstate::create_td_field_manager(input);
    left_sampled->prepare_interval(0, 0);
    const double first_midpoint = 0.5 * left_sampled->dt_ha();
    ASSERT_TRUE(left_sampled->vector_potential_at_time(first_midpoint, potential));
    EXPECT_EQ(left_sampled->current_step(), 0);
}

TEST(TDFieldManagerTest, EndpointAverageAndPhysicalMidpointHaveExpectedQuadraticDifference)
{
    std::vector<double> differences;
    std::vector<double> relative_coefficient_errors;
    for (const double dt_fs : {0.08, 0.04, 0.02})
    {
        auto input = midpoint_field_input(dt_fs);
        input.td_ttype = {5};
        input.td_vext_dire = {2};
        input.td_erf_rate = {0.75};
        input.td_erf_t0 = {0.8};
        input.td_erf_amp = {0.016};
        const auto manager = elecstate::create_td_field_manager(input);
        const int right_step = static_cast<int>(std::lround(input.td_erf_t0[0] / dt_fs));
        for (int step = 0; step <= right_step; ++step) { manager->prepare_arrival(step); }
        const double time = (right_step - 0.5) * manager->dt_ha();
        ModuleBase::Vector3<double> midpoint;
        ASSERT_TRUE(manager->vector_potential_at_time(time, midpoint));
        elecstate::TDElectricFieldVectorJet jet;
        ASSERT_TRUE(manager->electric_field_jet_at_time(time, jet));
        const double difference = manager->A_prop_ha().y - midpoint.y;
        const double h = manager->dt_ha();
        const double expected_coefficient = -jet.first_derivative_ha_per_au_time.y / 8.0;
        const double measured_coefficient = difference / (h * h);
        EXPECT_LT(difference, 0.0);
        EXPECT_NEAR(measured_coefficient / expected_coefficient, 1.0, 2.0e-4);
        differences.push_back(std::abs(difference));
        relative_coefficient_errors.push_back(std::abs(measured_coefficient / expected_coefficient - 1.0));
    }
    for (std::size_t level = 0; level < 2; ++level)
    {
        EXPECT_NEAR(differences[level] / differences[level + 1], 4.0, 0.02);
        // The coefficient approaches -E'/8 with second-order remainder.
        EXPECT_NEAR(relative_coefficient_errors[level] / relative_coefficient_errors[level + 1], 4.0, 0.2);
    }
}

TEST(TDFieldManagerTest, ErfPotentialHasFourthGlobalOrderWithFifthLocalHalfAndSecondChord)
{
    // Freeze one asymmetric physical problem while halving h. Its endpoint
    // E''' values differ, so Simpson's leading global term need not cancel.
    // No restart or file-A source participates, and the activation window is
    // strictly beyond the entire measured [0,T] interval at every level.
    const double total_fs = 1.1;
    const double rate_per_fs = 2.0;
    const double center_fs = 0.4;
    const double amplitude_va = 0.016;
    const int counts[] = {8, 16, 32, 64};
    const char* names[] = {"endpoint", "physical_midpoint", "stored_anchor", "local_half", "endpoint_chord"};
    struct Level
    {
        int steps = 0;
        std::array<double, 5> error{{0, 0, 0, 0, 0}};
        std::array<double, 5> floor{{0, 0, 0, 0, 0}};
    };
    std::vector<Level> levels;
    const double epsilon = std::numeric_limits<double>::epsilon();
    for (const int count : counts)
    {
        Input_para input;
        input.td_vext = true;
        input.td_stype = 2;
        input.td_tstart = 0;
        input.td_tend = count + 2;
        input.td_dt = total_fs / count;
        input.td_ttype = {5};
        input.td_vext_dire = {2};
        input.td_erf_rate = {rate_per_fs};
        input.td_erf_t0 = {center_fs};
        input.td_erf_amp = {amplitude_va};
        const auto manager = elecstate::create_td_field_manager(input);
        const double h = manager->dt_ha();
        const double measured_end_fs = count * h * ModuleBase::AU_to_FS;
        EXPECT_NEAR(measured_end_fs, total_fs, 16 * epsilon * total_fs);
        const double primitive_zero = erf_field_primitive(input, 1, 0.0);
        manager->prepare_arrival(0);
        EXPECT_DOUBLE_EQ(manager->A_state_ha().y, 0.0);
        Level level;
        level.steps = count;
        for (int q = 1; q <= count; ++q)
        {
            manager->prepare_arrival(q);
            const double left_time = (q - 1) * h;
            const double midpoint_time = (q - 0.5) * h;
            const double right_time = q * h;
            const double primitive_left = erf_field_primitive(input, 1, left_time);
            const double primitive_midpoint = erf_field_primitive(input, 1, midpoint_time);
            const double primitive_right = erf_field_primitive(input, 1, right_time);
            const double exact_left = primitive_zero - primitive_left;
            const double exact_midpoint = primitive_zero - primitive_midpoint;
            const double exact_right = primitive_zero - primitive_right;
            const double exact_half_increment = primitive_left - primitive_midpoint;
            const auto stored_left = manager->A_left_ha();
            const auto stored_right = manager->A_right_ha();
            const auto stored_chord = manager->A_prop_ha();
            const int clock_before = manager->current_step();
            ModuleBase::Vector3<double> midpoint;
            ModuleBase::Vector3<double> queried_right;
            ASSERT_TRUE(manager->vector_potential_at_time(midpoint_time, midpoint));
            ASSERT_TRUE(manager->vector_potential_at_time(right_time, queried_right));
            EXPECT_EQ(queried_right, stored_right);
            EXPECT_EQ(manager->A_left_ha(), stored_left);
            EXPECT_EQ(manager->A_right_ha(), stored_right);
            EXPECT_EQ(manager->A_prop_ha(), stored_chord);
            EXPECT_EQ(manager->current_step(), clock_before);
            const double endpoint_mean = (stored_left.y + stored_right.y) / 2.0;
            EXPECT_DOUBLE_EQ(stored_chord.y, endpoint_mean);
            // Only this LOCAL increment cancels the stored anchor. All three
            // global comparisons use A(0)-integral(E), never stored-left truth.
            const double observed_half_increment = midpoint.y - stored_left.y;
            const double errors[] = {std::abs(stored_right.y - exact_right),
                std::abs(midpoint.y - exact_midpoint), std::abs(stored_left.y - exact_left),
                std::abs(observed_half_increment - exact_half_increment),
                std::abs(stored_chord.y - exact_midpoint)};
            const double scales[] = {
                std::abs(stored_right.y)+std::abs(primitive_zero)+std::abs(primitive_right),
                std::abs(midpoint.y)+std::abs(primitive_zero)+std::abs(primitive_midpoint),
                std::abs(stored_left.y)+std::abs(primitive_zero)+std::abs(primitive_left),
                std::abs(midpoint.y)+std::abs(stored_left.y)+std::abs(primitive_midpoint)+std::abs(primitive_left),
                std::abs(stored_chord.y)+std::abs(primitive_zero)+std::abs(primitive_midpoint)
                    +0.5*(std::abs(stored_left.y)+std::abs(stored_right.y))};
            for (int metric = 0; metric < 5; ++metric)
            {
                ASSERT_TRUE(std::isfinite(errors[metric]));
                ASSERT_TRUE(std::isfinite(scales[metric]));
                level.error[metric] = std::max(level.error[metric], errors[metric]);
                const double floor = 32.0 * epsilon * scales[metric];
                level.floor[metric] = std::max(level.floor[metric], floor);
            }
            std::cout << std::setprecision(17) << "TD_ERF_GLOBAL_NODE N=" << count << " q=" << q
                      << " t_right_fs=" << right_time * ModuleBase::AU_to_FS
                      << " left=" << stored_left.y << " left_exact=" << exact_left
                      << " right=" << stored_right.y << " right_exact=" << exact_right
                      << " midpoint=" << midpoint.y << " midpoint_exact=" << exact_midpoint
                      << " chord=" << stored_chord.y << " half_increment=" << observed_half_increment
                      << " half_exact=" << exact_half_increment << std::endl;
        }
        levels.push_back(level);
        for (int metric = 0; metric < 5; ++metric)
        {
            std::cout << "TD_ERF_GLOBAL_MAX N=" << count << " metric=" << names[metric]
                      << " error=" << level.error[metric] << " roundoff_floor=" << level.floor[metric]
                      << " signal_over_floor=" << level.error[metric] / level.floor[metric] << std::endl;
        }
    }
    // Predetermined asymptotic gates. Errors/floors are printed unchanged;
    // sub-floor data are a failed order gate, not an accepted zero error.
    const double lower[] = {3.5, 3.5, 3.5, 4.5, 1.7};
    const double upper[] = {4.5, 4.5, 4.5, 5.5, 2.3};
    const double log_two = std::log(2.0);
    for (std::size_t fine = 1; fine < levels.size(); ++fine)
    {
        for (int metric = 0; metric < 5; ++metric)
        {
            const double coarse_error = levels[fine - 1].error[metric];
            const double fine_error = levels[fine].error[metric];
            const double fine_floor = levels[fine].floor[metric];
            ASSERT_GT(coarse_error, 0.0);
            ASSERT_GT(fine_error, 0.0);
            const double order = std::log(coarse_error / fine_error) / log_two;
            std::cout << "TD_ERF_GLOBAL_ORDER N=" << levels[fine].steps << " metric=" << names[metric]
                      << " order=" << order << " signal_over_floor=" << fine_error / fine_floor << std::endl;
            EXPECT_GT(fine_error, 4.0 * fine_floor) << names[metric] << " N=" << levels[fine].steps;
            EXPECT_GT(order, lower[metric]) << names[metric];
            EXPECT_LT(order, upper[metric]) << names[metric];
        }
    }
}

TEST(TDFieldManagerTest, PhysicalTimePotentialRejectsUnsupportedWithoutPublishing)
{
    const auto expect_rejected = [](const std::shared_ptr<elecstate::TDFieldManager>& manager, const double time) {
        ModuleBase::Vector3<double> output(7.0, 8.0, 9.0);
        EXPECT_FALSE(manager->vector_potential_at_time(time, output));
        EXPECT_EQ(output, ModuleBase::Vector3<double>(7.0, 8.0, 9.0));
    };
    auto input = midpoint_field_input(0.04);
    input.td_tstart = 1;
    input.td_tend = 5;
    const auto manager = elecstate::create_td_field_manager(input);
    expect_rejected(manager, 1.5 * manager->dt_ha());
    for (int step = 0; step <= 2; ++step) { manager->prepare_arrival(step); }
    expect_rejected(manager, manager->dt_ha());
    expect_rejected(manager, 2.5 * manager->dt_ha());
    expect_rejected(manager, std::numeric_limits<double>::quiet_NaN());
    expect_rejected(manager, std::numeric_limits<double>::infinity());
    for (int step = 3; step <= 5; ++step) { manager->prepare_arrival(step); }
    expect_rejected(manager, 5.0 * manager->dt_ha());

    const auto file_manager = elecstate::create_td_field_manager(input);
    file_manager->set_A_samples({{0.0, 0.0, 0.0}, {0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}});
    for (int step = 0; step <= 2; ++step) { file_manager->prepare_arrival(step); }
    expect_rejected(file_manager, 1.5 * file_manager->dt_ha());

    auto mixed = midpoint_field_input(0.04);
    mixed.td_ttype.push_back(3);
    mixed.td_vext_dire.push_back(1);
    mixed.td_heavi_t0 = {100.0};
    mixed.td_heavi_amp = {0.005};
    const auto mixed_manager = elecstate::create_td_field_manager(mixed);
    for (int step = 0; step <= 2; ++step) { mixed_manager->prepare_arrival(step); }
    expect_rejected(mixed_manager, 1.5 * mixed_manager->dt_ha());

    input.td_stype = 0;
    const auto length_manager = elecstate::create_td_field_manager(input);
    length_manager->prepare_sample(0);
    expect_rejected(length_manager, 1.5 * length_manager->dt_ha());
    input.td_stype = 2;
    input.td_dt = std::numeric_limits<double>::quiet_NaN();
    const auto invalid = elecstate::create_td_field_manager(input);
    expect_rejected(invalid, 0.0);
}

TEST(TDFieldManagerTest, DisabledPhysicalTimePotentialKeepsConstantAnchor)
{
    Input_para input;
    input.td_vext = false;
    input.td_stype = 2;
    input.td_dt = 0.04;
    const auto manager = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    manager->prepare_arrival(1);
    ModuleBase::Vector3<double> potential(1.0, 2.0, 3.0);
    const double time = 0.5 * manager->dt_ha();
    ASSERT_TRUE(manager->vector_potential_at_time(time, potential));
    EXPECT_EQ(potential, manager->A_left_ha());
    EXPECT_DOUBLE_EQ(potential.norm(), 0.0);
}

TEST(TDFieldManagerTest, ErfArrivalUsesPhysicalUnitsAndSimpsonNodes)
{
    Input_para input;
    input.td_vext = true;
    input.td_stype = 2;
    input.td_tstart = 1;
    input.td_tend = 100;
    input.td_dt = 0.04;
    input.td_ttype = {5, 5};
    input.td_vext_dire = {2, 2};
    input.td_erf_rate = {0.5, 0.3};
    input.td_erf_t0 = {0.1, 0.2};
    input.td_erf_amp = {0.016, -0.004};
    const auto manager = elecstate::create_td_field_manager(input);
    const double conversion = ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
    const auto field = [&input, conversion](double time_fs) {
        double sum = 0.0;
        for (std::size_t i = 0; i < 2; ++i)
        {
            const double c = 0.5 * std::erfc(input.td_erf_rate[i] * input.td_erf_t0[i]);
            sum += input.td_erf_amp[i] * conversion
                * (0.5 * std::erfc(input.td_erf_rate[i] * (input.td_erf_t0[i] - time_fs)) - c) / (1.0 - c);
        }
        return sum;
    };
    manager->prepare_arrival(0);
    EXPECT_DOUBLE_EQ(manager->efield_ha().y, 0.0);
    EXPECT_DOUBLE_EQ(manager->A_state_ha().y, 0.0);
    double accumulated = 0.0;
    for (int q = 1; q <= 10; ++q)
    {
        const double left = accumulated;
        accumulated -= input.td_dt / ModuleBase::AU_to_FS / 6.0
            * (field((q - 1) * input.td_dt) + 4.0 * field((q - 0.5) * input.td_dt) + field(q * input.td_dt));
        manager->prepare_arrival(q);
        EXPECT_NEAR(manager->efield_ha().y, field(q * input.td_dt), 1.0e-15);
        EXPECT_NEAR(manager->A_state_ha().y, accumulated, 1.0e-15);
        EXPECT_NEAR(manager->A_prop_ha().y, (left + accumulated) / 2.0, 1.0e-15);
    }
    // Independent continuous antiderivative, rather than a second quadrature.
    double exact_A = 0.0;
    for (std::size_t i = 0; i < 2; ++i)
    {
        const double rate = input.td_erf_rate[i];
        const double center = input.td_erf_t0[i];
        const double c = 0.5 * std::erfc(rate * center);
        const auto primitive = [rate, center, c](double time) {
            const double x = rate * (time - center);
            return 0.5 * ((time - center) * std::erfc(-x)
                          + std::exp(-x * x) / (rate * std::sqrt(ModuleBase::PI))) - c * time;
        };
        exact_A -= input.td_erf_amp[i] * conversion / ModuleBase::AU_to_FS
            * (primitive(10.0 * input.td_dt) - primitive(0.0)) / (1.0 - c);
    }
    EXPECT_NEAR(manager->A_state_ha().y, exact_A, 1.0e-11);
}

TEST(TDFieldProfileTest, RepresentativeSamples)
{
    elecstate::TDGaussianProfile gaussian(0.5, 0.25, 2.0, 0.0, 2.0, 1.0);
    elecstate::TDTrapezoidProfile trapezoid(0.4, 0.4, 1.0, 2.0, 4.0, 3.0);
    elecstate::TDTrigonometricProfile trigonometric(0.7, 0.3, 0.2, 0.4, 4.0);
    elecstate::TDHeavisideProfile heaviside(3.0, 5.0);
    elecstate::TDSupersineProfile supersine(-0.4, 0.3, 0.75, 0, 8, 6.0, 1.0);

    struct ProfileCase
    {
        const char* name;
        double value;
        double expected;
    };
    const std::vector<ProfileCase> cases
        = {{"Gaussian", gaussian.electric_field(elecstate::TDFieldSample(0, 3, 4, 0.75)), 1.5118014898049421},
           {"Trapezoid", trapezoid.electric_field(elecstate::TDFieldSample(2, 1, 2, 4.0)), -0.93633038223107046},
           {"Trigonometric", trigonometric.electric_field(elecstate::TDFieldSample(1, 1, 2, 1.25)), 0.93167894632639381},
           {"HeavisideBefore", heaviside.electric_field(elecstate::TDFieldSample(2, 1, 2, 2.5)), 5.0},
           {"HeavisideSwitch", heaviside.electric_field(elecstate::TDFieldSample(3, 0, 2, 3.0)), 0.0},
           {"Supersine", supersine.electric_field(elecstate::TDFieldSample(2, 0, 2, 2.0)), -3.6184740935466699}};

    for (const ProfileCase& profile_case: cases)
    {
        EXPECT_NEAR(profile_case.value, profile_case.expected, 1.0e-12) << profile_case.name;
    }
}

TEST(TDFieldManagerTest, MixedFieldsSumAndAccumulate)
{
    Input_para input;
    input.td_vext = true;
    input.td_stype = 2;
    input.td_tstart = 0;
    input.td_tend = 2;
    input.td_dt = ModuleBase::AU_to_FS;
    input.td_ttype = {2, 3};
    input.td_vext_dire = {1, 1};
    input.td_trigo_freq1 = {0.0};
    input.td_trigo_freq2 = {0.0};
    input.td_trigo_phase1 = {0.0};
    input.td_trigo_phase2 = {ModuleBase::PI / 2.0};
    input.td_trigo_amp = {2.0};
    input.td_heavi_t0 = {10.0};
    input.td_heavi_amp = {3.0};

    const double amplitude_conversion = ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
    const double total_field = 5.0 * amplitude_conversion;
    std::shared_ptr<elecstate::TDFieldManager> manager = elecstate::create_td_field_manager(input);

    ASSERT_EQ(manager->fields().size(), 2U);
    EXPECT_EQ(manager->fields()[0].direction(), 0);
    EXPECT_EQ(manager->fields()[1].direction(), 0);
    EXPECT_EQ(manager->fields()[0].subdivisions(), 2);
    EXPECT_EQ(manager->fields()[1].subdivisions(), 2);

    manager->prepare_interval(0, 0);
    ASSERT_EQ(manager->field_vals_ha().size(), 2U);
    EXPECT_NEAR(manager->field_vals_ha()[0], 2.0 * amplitude_conversion, 1.0e-14);
    EXPECT_NEAR(manager->field_vals_ha()[1], 3.0 * amplitude_conversion, 1.0e-14);
    EXPECT_NEAR(manager->efield_ha()[0], total_field, 1.0e-14);
    EXPECT_NEAR(manager->efield_ha()[0], total_field, 1.0e-14);
    EXPECT_NEAR(manager->A_right_ha()[0], -total_field, 1.0e-14);
    EXPECT_NEAR(manager->A_prop_ha()[0], -0.5 * total_field, 1.0e-14);

    manager->prepare_interval(1, 1);
    EXPECT_NEAR(manager->A_prop_ha()[0], -1.5 * total_field, 1.0e-14);

    Input_para oscillatory_input;
    oscillatory_input.td_vext = true;
    oscillatory_input.td_stype = 1;
    oscillatory_input.td_dt = 0.05;
    oscillatory_input.td_ttype = {0, 0};
    oscillatory_input.td_vext_dire = {1, 2};
    oscillatory_input.td_gauss_freq = {1.0, -1.0};
    oscillatory_input.td_gauss_phase = {0.0, 0.0};
    oscillatory_input.td_gauss_sigma = {1.0, 1.0};
    oscillatory_input.td_gauss_t0 = {0.0, 0.0};
    oscillatory_input.td_gauss_amp = {1.0, 1.0};

    std::shared_ptr<elecstate::TDFieldManager> oscillatory_manager = elecstate::create_td_field_manager(oscillatory_input);
    ASSERT_EQ(oscillatory_manager->fields().size(), 2U);
    EXPECT_EQ(oscillatory_manager->fields()[0].subdivisions(), 12);
    EXPECT_EQ(oscillatory_manager->fields()[1].subdivisions(), 12);
}

TEST(TDFieldManagerTest, RestartRequiresCompleteState)
{
    Input_para input;
    input.td_stype = 1;
    input.td_dt = ModuleBase::AU_to_FS;
    std::shared_ptr<elecstate::TDFieldManager> manager = elecstate::create_td_field_manager(input);
    const std::string restart_prefix = "td_field_manager_test_";
    const std::string restart_path = restart_prefix + "Restart_td.txt";

    {
        std::ofstream output(restart_path.c_str());
        output << "# Hartree units\n\n7 7 1 1 0\n1 2 3 # A_left\n4 5 6 # A_right\n";
    }
    manager->read_restart(restart_prefix);
    EXPECT_EQ(manager->current_step(), 7);
    EXPECT_DOUBLE_EQ(manager->A_left_ha()[0], 1.0);
    EXPECT_DOUBLE_EQ(manager->A_left_ha()[1], 2.0);
    EXPECT_DOUBLE_EQ(manager->A_left_ha()[2], 3.0);
    EXPECT_DOUBLE_EQ(manager->A_right_ha()[0], 4.0);
    EXPECT_DOUBLE_EQ(manager->A_right_ha()[1], 5.0);
    EXPECT_DOUBLE_EQ(manager->A_right_ha()[2], 6.0);

    {
        std::ofstream output(restart_path.c_str(), std::ofstream::out);
        output << "7\n1 2 3\n4 5\n";
    }
    EXPECT_EXIT(manager->read_restart(restart_prefix), testing::ExitedWithCode(1), "");
    std::remove(restart_path.c_str());
}

TEST(TDFieldManagerTest, ArrivalGroundStateAndEndpointTimeline)
{
    Input_para input;
    input.td_vext = true;
    input.td_stype = 2;
    input.td_tstart = 1;
    input.td_tend = 2;
    input.td_dt = ModuleBase::AU_to_FS;
    input.td_ttype = {3};
    input.td_vext_dire = {1};
    input.td_heavi_t0 = {10.0};
    input.td_heavi_amp = {3.0};
    const double field = 3.0 * ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
    auto manager = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    EXPECT_DOUBLE_EQ(manager->A_prop_ha().norm(), 0.0);
    EXPECT_DOUBLE_EQ(manager->A_state_ha().norm(), 0.0);
    manager->write_restart("td_field_arrival_ground_");
    auto restored = elecstate::create_td_field_manager(input);
    restored->read_restart("td_field_arrival_ground_");
    restored->prepare_arrival(1);
    manager->prepare_arrival(1);
    EXPECT_NEAR(manager->A_prop_ha()[0], -0.5 * field, 1e-14);
    EXPECT_NEAR(manager->A_state_ha()[0], -field, 1e-14);
    EXPECT_EQ(restored->A_state_ha(), manager->A_state_ha());
    manager->prepare_arrival(1);
    EXPECT_NEAR(manager->A_state_ha()[0], -field, 1e-14);
    manager->prepare_arrival(2);
    EXPECT_NEAR(manager->A_prop_ha()[0], -1.5 * field, 1e-14);
    EXPECT_NEAR(manager->A_state_ha()[0], -2.0 * field, 1e-14);
    manager->write_restart("td_field_arrival_running_");
    auto resumed = elecstate::create_td_field_manager(input);
    resumed->read_restart("td_field_arrival_running_");
    EXPECT_EQ(resumed->current_step(), 2);
    EXPECT_EQ(resumed->A_prop_ha(), manager->A_prop_ha());
    EXPECT_EQ(resumed->A_state_ha(), manager->A_state_ha());
    resumed->prepare_arrival(3);
    manager->prepare_arrival(3);
    EXPECT_NEAR(manager->A_prop_ha()[0], -2.0 * field, 1e-14);
    EXPECT_NEAR(manager->A_state_ha()[0], -2.0 * field, 1e-14);
    EXPECT_EQ(resumed->A_state_ha(), manager->A_state_ha());
    std::remove("td_field_arrival_ground_Restart_td.txt");
    std::remove("td_field_arrival_running_Restart_td.txt");
}

TEST(TDFieldManagerTest, ArrivalFileSampleIsExplicitLegacyAlias)
{
    Input_para input;
    input.td_stype = 2;
    auto manager = elecstate::create_td_field_manager(input);
    manager->set_A_samples({{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}});
    manager->prepare_arrival(0);
    EXPECT_EQ(manager->A_state_ha(), manager->A_prop_ha());
    manager->prepare_arrival(1);
    EXPECT_DOUBLE_EQ(manager->A_state_ha()[0], 4.0);
    EXPECT_EQ(manager->A_state_ha(), manager->A_prop_ha());
}

} // namespace


TEST(TDFieldManagerTest, PreparedArrivalFirstMidpointUsesActualTstartOneIntegral)
{
    auto input = midpoint_field_input(0.04);
    input.td_tstart = 1;
    input.td_tend = 4;
    input.td_ttype = {5};
    input.td_vext_dire = {2};
    input.td_erf_rate = {0.5};
    input.td_erf_t0 = {5.259483552420546};
    input.td_erf_amp = {0.016};
    const auto manager = elecstate::create_td_field_manager(input);
    const auto control = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    control->prepare_arrival(0);
    for (int q = 1; q <= 4; ++q)
    {
        manager->prepare_arrival(q);
        control->prepare_arrival(q);
        const double h = manager->dt_ha();
        const double left_time = (q - 1) * h;
        const double right_time = q * h;
        const double midpoint = (q - 0.5) * h;
        const auto before_left = manager->A_left_ha();
        const auto before_right = manager->A_right_ha();
        const auto before_prop = manager->A_prop_ha();
        const auto before_state = manager->A_state_ha();
        const auto before_field = manager->efield_ha();
        const auto before_values = manager->field_vals_ha();
        const bool before_active = manager->active();
        if (q == 1)
        {
            elecstate::TDElectricFieldVectorJet old_jet;
            ModuleBase::Vector3<double> old_a;
            EXPECT_FALSE(manager->electric_field_jet_at_time(midpoint, old_jet));
            EXPECT_FALSE(manager->vector_potential_at_time(midpoint, old_a));
        }
        for (const double time : {right_time, midpoint, left_time, midpoint})
        {
            elecstate::TDElectricFieldVectorJet jet;
            ModuleBase::Vector3<double> potential;
            ASSERT_TRUE(manager->arrival_field_jet_at_time(time, jet));
            ASSERT_TRUE(manager->arrival_vector_potential_at_time(time, potential));
            const double rate = input.td_erf_rate[0]*ModuleBase::AU_to_FS;
            const double center = input.td_erf_t0[0]/ModuleBase::AU_to_FS;
            const double amp = input.td_erf_amp[0]*ModuleBase::BOHR_TO_A/ModuleBase::Hartree_to_eV;
            const double x = rate*(time-center);
            const double tail = 0.5*std::erfc(rate*center);
            const double gaussian = std::exp(-x*x);
            const double exact_e = amp*(0.5*std::erfc(-x)-tail)/(1-tail);
            const double exact_e1 = amp*rate*gaussian/(std::sqrt(ModuleBase::PI)*(1-tail));
            const double exact_e2 = -2*amp*rate*rate*x*gaussian/(std::sqrt(ModuleBase::PI)*(1-tail));
            const double eps = 64*std::numeric_limits<double>::epsilon();
            EXPECT_NEAR(jet.value_ha.y,exact_e,eps*std::max(1e-20,std::abs(exact_e)));
            EXPECT_NEAR(jet.first_derivative_ha_per_au_time.y,exact_e1,eps*std::abs(exact_e1));
            EXPECT_NEAR(jet.second_derivative_ha_per_au_time2.y,exact_e2,eps*std::abs(exact_e2));
            const double exact = erf_field_primitive(input,1,left_time) - erf_field_primitive(input,1,time);
            // Composite Simpson is unchanged, not an exact antiderivative.
            // Bound the fourth derivative of E on this physical subinterval.
            const double x_left = rate*(left_time-center);
            const double max_x = std::max(std::abs(x_left),std::abs(x));
            const double min_x = x_left*x <= 0 ? 0 : std::min(std::abs(x_left),std::abs(x));
            const double fourth_bound = std::abs(amp)*std::pow(rate,4)
                *(12*max_x+8*std::pow(max_x,3))*std::exp(-min_x*min_x)
                /(std::sqrt(ModuleBase::PI)*(1-tail));
            const double duration = time-left_time;
            const double panel = duration/manager->fields()[0].subdivisions();
            const double simpson_bound = duration*std::pow(panel,4)*fourth_bound/180;
            const double roundoff_bound = eps*std::abs(amp)
                *(std::abs(time-center)+std::abs(left_time-center)+2/rate)/(1-tail);
            const double error = std::abs(potential.y-before_left.y-exact);
            std::cout << "ARRIVAL_PRIMITIVE q=" << q << " fraction=" << duration/h
                      << " error=" << error << " simpson_bound=" << simpson_bound
                      << " roundoff_bound=" << roundoff_bound << std::endl;
            EXPECT_LE(error,simpson_bound+roundoff_bound);
            if (time == right_time) { EXPECT_EQ(potential,before_right); }
            if (time == left_time) { EXPECT_EQ(potential,before_left); }
        }
        EXPECT_EQ(manager->current_step(),q);
        EXPECT_EQ(manager->active(),before_active);
        EXPECT_EQ(manager->field_vals_ha(),before_values);
        EXPECT_EQ(manager->efield_ha(),before_field);
        EXPECT_EQ(manager->A_left_ha(),before_left);
        EXPECT_EQ(manager->A_right_ha(),before_right);
        EXPECT_EQ(manager->A_prop_ha(),before_prop);
        EXPECT_EQ(manager->A_state_ha(),before_state);
        manager->prepare_arrival(q); // Idempotent arrival retains its actual route.
        EXPECT_EQ(manager->A_right_ha(),control->A_right_ha());
    }
    manager->prepare_arrival(5);
    control->prepare_arrival(5);
    EXPECT_EQ(manager->A_right_ha(),control->A_right_ha());
}

TEST(TDFieldManagerTest, PreparedArrivalInactiveIntervalsAreZeroWithConstantPotential)
{
    auto input = midpoint_field_input(0.04);
    input.td_tstart = 2;
    input.td_tend = 3;
    const auto manager = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    for (int q = 1; q <= 4; ++q)
    {
        const auto preceding_right = manager->A_right_ha();
        manager->prepare_arrival(q);
        EXPECT_EQ(manager->A_left_ha(),preceding_right);
        const double h = manager->dt_ha();
        for (const double time : {(q-1)*h,(q-0.5)*h,q*h})
        {
            elecstate::TDElectricFieldVectorJet jet;
            ModuleBase::Vector3<double> potential;
            ASSERT_TRUE(manager->arrival_field_jet_at_time(time,jet));
            ASSERT_TRUE(manager->arrival_vector_potential_at_time(time,potential));
            if (q == 1 || q == 4)
            {
                EXPECT_EQ(jet.value_ha,ModuleBase::Vector3<double>(0,0,0));
                EXPECT_EQ(jet.first_derivative_ha_per_au_time,ModuleBase::Vector3<double>(0,0,0));
                EXPECT_EQ(jet.second_derivative_ha_per_au_time2,ModuleBase::Vector3<double>(0,0,0));
                EXPECT_EQ(potential,manager->A_left_ha());
                EXPECT_EQ(potential,manager->A_right_ha());
            }
            else
            {
                ModuleBase::Vector3<double> expected(0,0,0);
                for (const auto& field : manager->fields())
                {
                    elecstate::TDElectricFieldJet occurrence;
                    ASSERT_TRUE(field.electric_field_jet(
                        elecstate::TDFieldSample(0,0,field.subdivisions(),time),occurrence));
                    expected[field.direction()] += occurrence.value_ha;
                }
                EXPECT_EQ(jet.value_ha,expected);
                // Both active sides are nonzero, unlike the inactive adjacent side.
                EXPECT_GT(jet.value_ha.norm(),0.0);
            }
            if (time == (q-1)*h) { EXPECT_EQ(potential,manager->A_left_ha()); }
            if (time == q*h) { EXPECT_EQ(potential,manager->A_right_ha()); }
        }
    }
    input.td_vext = false;
    const auto disabled = elecstate::create_td_field_manager(input);
    disabled->prepare_arrival(0);
    disabled->prepare_arrival(1);
    elecstate::TDElectricFieldVectorJet zero;
    ModuleBase::Vector3<double> potential;
    ASSERT_TRUE(disabled->arrival_field_jet_at_time(0.5*disabled->dt_ha(),zero));
    ASSERT_TRUE(disabled->arrival_vector_potential_at_time(0.5*disabled->dt_ha(),potential));
    EXPECT_EQ(zero.value_ha,ModuleBase::Vector3<double>(0,0,0));
    EXPECT_EQ(potential,disabled->A_left_ha());
}

TEST(TDFieldManagerTest, PreparedArrivalRejectsOtherRoutesAndInvalidQueriesWithoutPublishing)
{
    const auto rejected = [](const std::shared_ptr<elecstate::TDFieldManager>& manager, const double time) {
        elecstate::TDElectricFieldVectorJet jet;
        jet.value_ha.set(1,2,3);
        jet.first_derivative_ha_per_au_time.set(4,5,6);
        jet.second_derivative_ha_per_au_time2.set(7,8,9);
        ModuleBase::Vector3<double> potential(10,11,12);
        const int step = manager->current_step();
        const auto left = manager->A_left_ha();
        const auto right = manager->A_right_ha();
        const auto prop = manager->A_prop_ha();
        const auto state = manager->A_state_ha();
        const auto field = manager->efield_ha();
        const auto values = manager->field_vals_ha();
        const bool active = manager->active();
        EXPECT_FALSE(manager->arrival_field_jet_at_time(time,jet));
        EXPECT_FALSE(manager->arrival_vector_potential_at_time(time,potential));
        EXPECT_EQ(jet.value_ha,ModuleBase::Vector3<double>(1,2,3));
        EXPECT_EQ(jet.first_derivative_ha_per_au_time,ModuleBase::Vector3<double>(4,5,6));
        EXPECT_EQ(jet.second_derivative_ha_per_au_time2,ModuleBase::Vector3<double>(7,8,9));
        EXPECT_EQ(potential,ModuleBase::Vector3<double>(10,11,12));
        EXPECT_EQ(manager->current_step(),step);
        EXPECT_EQ(manager->active(),active);
        EXPECT_EQ(manager->A_left_ha(),left);
        EXPECT_EQ(manager->A_right_ha(),right);
        EXPECT_EQ(manager->A_prop_ha(),prop);
        EXPECT_EQ(manager->A_state_ha(),state);
        EXPECT_EQ(manager->efield_ha(),field);
        EXPECT_EQ(manager->field_vals_ha(),values);
    };
    auto input = midpoint_field_input(0.04);
    input.td_tstart = 1;
    input.td_tend = 4;
    const auto manager = elecstate::create_td_field_manager(input);
    rejected(manager,0.5*manager->dt_ha());
    manager->prepare_arrival(0);
    rejected(manager,0.5*manager->dt_ha());
    manager->prepare_arrival(1);
    rejected(manager,-0.01*manager->dt_ha());
    rejected(manager,1.01*manager->dt_ha());
    rejected(manager,std::numeric_limits<double>::quiet_NaN());
    rejected(manager,std::numeric_limits<double>::infinity());
    const auto legacy = elecstate::create_td_field_manager(input);
    legacy->prepare_interval(0,1); // activation=0: no integral despite sample at1.
    EXPECT_EQ(legacy->A_left_ha(),legacy->A_right_ha());
    rejected(legacy,0.5*legacy->dt_ha());
    legacy->prepare_arrival(1); // Existing idempotence cannot relabel/reintegrate it.
    rejected(legacy,0.5*legacy->dt_ha());
    const auto file = elecstate::create_td_field_manager(input);
    file->set_A_samples({ModuleBase::Vector3<double>(0,0,0),ModuleBase::Vector3<double>(1,2,3)});
    file->prepare_arrival(0);
    file->prepare_arrival(1);
    // File-A deliberately has no independently defined left/right endpoints.
    const auto file_prop = file->A_prop_ha();
    const auto file_state = file->A_state_ha();
    const auto file_field = file->efield_ha();
    const auto file_values = file->field_vals_ha();
    const bool file_active = file->active();
    const int file_step = file->current_step();
    elecstate::TDElectricFieldVectorJet file_jet;
    file_jet.value_ha.set(1,2,3);
    file_jet.first_derivative_ha_per_au_time.set(4,5,6);
    file_jet.second_derivative_ha_per_au_time2.set(7,8,9);
    ModuleBase::Vector3<double> file_a(10,11,12);
    EXPECT_FALSE(file->arrival_field_jet_at_time(0.5*file->dt_ha(),file_jet));
    EXPECT_FALSE(file->arrival_vector_potential_at_time(0.5*file->dt_ha(),file_a));
    EXPECT_EQ(file_jet.value_ha,ModuleBase::Vector3<double>(1,2,3));
    EXPECT_EQ(file_jet.first_derivative_ha_per_au_time,ModuleBase::Vector3<double>(4,5,6));
    EXPECT_EQ(file_jet.second_derivative_ha_per_au_time2,ModuleBase::Vector3<double>(7,8,9));
    EXPECT_EQ(file_a,ModuleBase::Vector3<double>(10,11,12));
    EXPECT_EQ(file->A_prop_ha(),file_prop);
    EXPECT_EQ(file->A_state_ha(),file_state);
    EXPECT_EQ(file->efield_ha(),file_field);
    EXPECT_EQ(file->field_vals_ha(),file_values);
    EXPECT_EQ(file->active(),file_active);
    EXPECT_EQ(file->current_step(),file_step);
    // Restart format does not carry route provenance, including on this same owner.
    manager->write_restart("td_prepared_arrival_query_");
    manager->read_restart("td_prepared_arrival_query_");
    rejected(manager,0.5*manager->dt_ha());
    manager->prepare_arrival(1); // Restored same interval remains a no-op.
    rejected(manager,0.5*manager->dt_ha());
    manager->prepare_arrival(2);
    elecstate::TDElectricFieldVectorJet resumed_jet;
    ASSERT_TRUE(manager->arrival_field_jet_at_time(1.5*manager->dt_ha(),resumed_jet));
    std::remove("td_prepared_arrival_query_Restart_td.txt");
    input.td_ttype = {5,0};
    input.td_vext_dire = {2,1};
    input.td_erf_rate = {0.5};
    input.td_erf_t0 = {0.1};
    input.td_erf_amp = {0.016};
    input.td_gauss_freq = {1.0};
    input.td_gauss_phase = {0.0};
    input.td_gauss_sigma = {0.1};
    input.td_gauss_t0 = {0.2};
    input.td_gauss_amp = {0.01};
    const auto mixed = elecstate::create_td_field_manager(input);
    mixed->prepare_arrival(0);
    mixed->prepare_arrival(1);
    rejected(mixed,0.5*mixed->dt_ha());
    input.td_tstart = 2;
    const auto inactive_mixed = elecstate::create_td_field_manager(input);
    inactive_mixed->prepare_arrival(0);
    inactive_mixed->prepare_arrival(1);
    elecstate::TDElectricFieldVectorJet inactive_jet;
    ModuleBase::Vector3<double> inactive_a;
    ASSERT_TRUE(inactive_mixed->arrival_field_jet_at_time(0.5*inactive_mixed->dt_ha(),inactive_jet));
    ASSERT_TRUE(inactive_mixed->arrival_vector_potential_at_time(0.5*inactive_mixed->dt_ha(),inactive_a));
    EXPECT_EQ(inactive_jet.value_ha,ModuleBase::Vector3<double>(0,0,0));
    EXPECT_EQ(inactive_a,inactive_mixed->A_left_ha());
}
