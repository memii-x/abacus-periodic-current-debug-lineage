#include "../common_phase_stage_jet.h"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

module_rt::CommonPhaseStageInput frozen_input()
{
    // Frozen independent NumPy endpoint-refold oracle, column-major.
    // Receipt common-phase-stage-coefficient-20261009.json outside source Git.
    module_rt::CommonPhaseStageInput input;
    input.overlap = {2.2639843401331197, Complex(.03504275643099409,.02395514078991785),
        Complex(.03504275643099409,-.02395514078991785),1.7632411869220117};
    input.inverse_overlap = {.4418986277024963,Complex(-.00878231865987715,-.006003571105302795),
        Complex(-.00878231865987715,.006003571105302795),.5673934912961045};
    input.hamiltonian_ha = {Complex(.5577638012681103,.10984004149114122),
        Complex(.23222480570237253,.054387171309554595),Complex(.030914791457247032,-.11951399789701991),
        Complex(1.146876606182852,-.05361132082204853)};
    input.overlap_phase_shift = {-.016874469101944085,Complex(-.005865933912280617,-.04176381717046105),
        Complex(-.005865933912280617,.04176381717046105),.0002006513669990681};
    input.hamiltonian_phase_shift = {Complex(.008987414382029938,.008039154673352993),
        Complex(-.007063396401516852,.005636796268421229),Complex(-.015158535914889361,-.007259837198435715),
        Complex(-.017384518659602166,-.010883933799383823)};
    input.fixed_phase_hamiltonian_second_derivative = {Complex(.1014328644239238,-.0333109548079746),
        Complex(.02672897851634923,-.05131137673657014),Complex(-.09039847897480825,.018953253014681263),
        Complex(.034059222818485085,.06424381923189841)};
    return input;
}
}

TEST(CommonPhaseStageJet, FrozenIndependentEndpointRefoldCoefficient)
{
    const auto input = frozen_input();
    const auto before = input;
    const Matrix expected_l0 = {Complex(.04945469626572005,-.24410906886792633),
        Complex(.0265457021241811,-.1275238163326492),Complex(-.045456884704468896,-.003910827478214451),
        Complex(-.029554703629089327,-.6497413073335808)};
    const Matrix expected_l2 = {Complex(-.0019447045736608675,-.004789127095834219),
        Complex(-.004806523550162869,-.002320738445121093),Complex(.0029534703586182624,.0044130072459544825),
        Complex(.005334130629382197,-.0036478189678647503)};
    const auto result = module_rt::common_phase_stage_jet(2, input, 1e-11);
    for (int j = 0; j < 4; ++j)
    {
        EXPECT_NEAR(std::abs(result.coefficient_generator[j] - expected_l0[j]), 0.0, 2e-15);
        EXPECT_NEAR(std::abs(result.stage_quadratic_coefficient[j] - expected_l2[j]), 0.0, 2e-16);
    }
    EXPECT_LT(result.inverse_residual, 2e-15);
    EXPECT_EQ(input.overlap, before.overlap);
    EXPECT_EQ(input.inverse_overlap, before.inverse_overlap);
    EXPECT_EQ(input.hamiltonian_ha, before.hamiltonian_ha);
    EXPECT_EQ(input.overlap_phase_shift, before.overlap_phase_shift);
    EXPECT_EQ(input.hamiltonian_phase_shift, before.hamiltonian_phase_shift);
    EXPECT_EQ(input.fixed_phase_hamiltonian_second_derivative, before.fixed_phase_hamiltonian_second_derivative);
    auto omitted = input;
    omitted.overlap_phase_shift = Matrix(4);
    const auto wrong = module_rt::common_phase_stage_jet(2, omitted, 1e-11);
    double error = 0.0;
    for (int j = 0; j < 4; ++j)
    {
        error = std::hypot(error, std::abs(wrong.stage_quadratic_coefficient[j] - expected_l2[j]));
    }
    EXPECT_GT(error, 0.001);
}

TEST(CommonPhaseStageJet, FixedMetricStillRetainsBlockCurvature)
{
    auto input = frozen_input();
    input.overlap = {2.0, 0.0, 0.0, 4.0};
    input.inverse_overlap = {.5, 0.0, 0.0, .25};
    input.overlap_phase_shift = Matrix(4);
    input.hamiltonian_phase_shift = Matrix(4);
    const auto result = module_rt::common_phase_stage_jet(2, input, 1e-11);
    const Complex minus_i(0.0, -1.0);
    for (int column = 0; column < 2; ++column)
    {
        for (int row = 0; row < 2; ++row)
        {
            const int index = row + 2 * column;
            const double inverse = row == 0 ? .5 : .25;
            const Complex expected = minus_i * inverse * input.fixed_phase_hamiltonian_second_derivative[index] / 8.0;
            EXPECT_NEAR(std::abs(result.stage_quadratic_coefficient[index] - expected), 0.0, 1e-16);
        }
    }
}

TEST(CommonPhaseStageJet, RejectsInvalidContractsWithoutMutation)
{
    auto input = frozen_input();
    const auto before = input;
    EXPECT_THROW(module_rt::common_phase_stage_jet(0, input, 1e-11), std::runtime_error);
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 0.0), std::runtime_error);
    input.inverse_overlap[0] += .01;
    const Matrix bad_inverse = input.inverse_overlap;
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 1e-11), std::runtime_error);
    EXPECT_EQ(input.inverse_overlap, bad_inverse);
    input = before;
    input.overlap_phase_shift[0] += Complex(0.0, .1);
    const Matrix bad_shift = input.overlap_phase_shift;
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 1e-11), std::runtime_error);
    EXPECT_EQ(input.overlap_phase_shift, bad_shift);
    input = before;
    input.overlap = {-1.0, 0.0, 0.0, 1.0};
    input.inverse_overlap = input.overlap;
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 1e-11), std::runtime_error);
    input = before;
    input.hamiltonian_ha.resize(3);
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 1e-11), std::runtime_error);
    input = before;
    input.fixed_phase_hamiltonian_second_derivative[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::common_phase_stage_jet(2, input, 1e-11), std::runtime_error);
    EXPECT_EQ(input.hamiltonian_ha, before.hamiltonian_ha);
}
