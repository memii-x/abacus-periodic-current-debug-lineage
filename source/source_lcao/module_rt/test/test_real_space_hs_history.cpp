#include "source_lcao/module_rt/real_space_hs_history.h"

#include <gtest/gtest.h>

namespace
{
using Complex = std::complex<double>;

hamilt::HContainer<Complex> make_matrix(const Complex value)
{
    const int begins[] = {0, 2};
    hamilt::HContainer<Complex> matrix(1);
    hamilt::AtomPair<Complex> pair(0, 0, 1, 0, 0, begins, begins, 1);
    matrix.insert_pair(pair);
    matrix.allocate(nullptr, true);
    auto* values = matrix.get_atom_pair(0).get_HR_values(1, 0, 0).get_pointer();
    for (int i = 0; i < 4; ++i)
    {
        values[i] = value * static_cast<double>(i + 1);
    }
    return matrix;
}
}

TEST(RealSpaceHSHistory, OwnsBothSpinBuffersAndRefoldsWithRequestedPhase)
{
    auto up = make_matrix(Complex(2.0, 0.5));
    auto down = make_matrix(Complex(3.0, -0.2));
    auto overlap = make_matrix(Complex(1.0, 0.0));
    module_rt::RealSpaceHSHistory<Complex> history;
    history.capture({&up, &down}, overlap, 4);
    EXPECT_EQ(history.spin_count(), 2u);
    up.set_zero();
    down.set_zero();
    overlap.set_zero();
    const ModuleBase::Vector3<int> r(1, 0, 0);
    const Complex requested = std::exp(Complex(0.0, 0.3));
    const std::map<ModuleBase::Vector3<int>, Complex> phase = {{r, requested}};
    const ModuleBase::Vector3<double> k(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> a(0.3, 0.0, 0.0);
    std::vector<Complex> h(4);
    std::vector<Complex> s(4);
    history.fold(0, k, a, phase, 2, 0, h, s);
    EXPECT_NEAR(std::abs(h[1] - Complex(4.0, 1.0) * requested), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(s[1] - Complex(2.0, 0.0) * requested), 0.0, 1e-14);
    history.fold(1, k, a, phase, 2, 1, h, s);
    EXPECT_NEAR(std::abs(h[1] - Complex(9.0, -0.6) * requested), 0.0, 1e-14);
    EXPECT_EQ(history.electronic_step(), 4);
}

TEST(RealSpaceHSHistory, InvalidCaptureAndMissingPhaseLeaveAcceptedStateUntouched)
{
    auto h_source = make_matrix(Complex(2.0, 0.0));
    auto s_source = make_matrix(Complex(1.0, 0.0));
    module_rt::RealSpaceHSHistory<Complex> history;
    history.capture({&h_source}, s_source, 2);
    EXPECT_THROW(history.capture({&h_source}, s_source, 1), std::invalid_argument);
    EXPECT_THROW(history.capture({&h_source, nullptr}, s_source, 3), std::invalid_argument);
    EXPECT_EQ(history.electronic_step(), 2);
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    const std::map<ModuleBase::Vector3<int>, Complex> missing;
    std::vector<Complex> h(4, Complex(7.0, 0.0));
    std::vector<Complex> s(4, Complex(8.0, 0.0));
    EXPECT_THROW(history.fold(0, zero, zero, missing, 2, 0, h, s), std::invalid_argument);
    EXPECT_EQ(h[0], Complex(7.0, 0.0));
    EXPECT_EQ(s[0], Complex(8.0, 0.0));
    const ModuleBase::Vector3<int> r(1, 0, 0);
    const std::map<ModuleBase::Vector3<int>, Complex> phase = {{r, Complex(1.0, 0.0)}};
    h.resize(3);
    s.resize(3);
    EXPECT_THROW(history.fold(0, zero, zero, phase, 2, 0, h, s), std::invalid_argument);
    EXPECT_EQ(h[0], Complex(7.0, 0.0));
}
