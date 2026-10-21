#include "source_base/constants.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_estate/module_pot/td_field_profiles.h"
#include "source_io/module_parameter/input_parameter.h"

#include "gtest/gtest.h"
#include <cstdio>
#include <cmath>
#include <fstream>
#include <string>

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

TEST(TDFieldManagerTest, RestartPreservesBinary64VectorValues)
{
    Input_para input;
    input.td_stype = 2;
    input.td_vext = true;
    input.td_tstart = 1;
    input.td_tend = 100;
    input.td_dt = 0.012345678901234567;
    input.td_ttype = {5, 5, 5};
    input.td_vext_dire = {1, 2, 3};
    input.td_erf_rate = {0.6752502402065146, 0.6752502402065146, 0.6752502402065146};
    input.td_erf_t0 = {0.12345678901234566, 0.12345678901234566, 0.12345678901234566};
    input.td_erf_amp = {0.12345678901234566, -9.8765432109876543, 1.2345678901234567e-5};
    auto manager = elecstate::create_td_field_manager(input);
    manager->prepare_arrival(0);
    manager->prepare_arrival(1);
    manager->write_restart("td_field_roundtrip_");
    auto restored = elecstate::create_td_field_manager(input);
    restored->read_restart("td_field_roundtrip_");
    for (int axis = 0; axis < 3; ++axis)
    {
        EXPECT_EQ(restored->A_left_ha()[axis], manager->A_left_ha()[axis]);
        EXPECT_EQ(restored->A_right_ha()[axis], manager->A_right_ha()[axis]);
    }
    std::remove("td_field_roundtrip_Restart_td.txt");
}

} // namespace
