#include "source_lcao/module_rt/real_space_hs_history.h"

#include <gtest/gtest.h>
#include <limits>

namespace
{
using Complex = std::complex<double>;

hamilt::HContainer<Complex> make_matrix_at(const Complex value, const ModuleBase::Vector3<int>& r)
{
    const int begins[] = {0, 2};
    hamilt::HContainer<Complex> matrix(1);
    hamilt::AtomPair<Complex> pair(0, 0, r.x, r.y, r.z, begins, begins, 1);
    matrix.insert_pair(pair);
    matrix.allocate(nullptr, true);
    auto* values = matrix.get_atom_pair(0).get_HR_values(r.x, r.y, r.z).get_pointer();
    for (int i = 0; i < 4; ++i)
    {
        values[i] = value * static_cast<double>(i + 1);
    }
    return matrix;
}

hamilt::HContainer<Complex> make_matrix(const Complex value)
{
    return make_matrix_at(value, ModuleBase::Vector3<int>(1, 0, 0));
}
}

TEST(RealSpaceHSHistory, PhaseCoverageUsesOwnedSpinAndOverlapTopology)
{
    const ModuleBase::Vector3<int> r_up(2, -1, 3);
    const ModuleBase::Vector3<int> r_down(-1, 2, 0);
    const ModuleBase::Vector3<int> r_overlap(0, -2, 1);
    auto up = make_matrix_at(Complex(2.0, 0.3), r_up);
    auto down = make_matrix_at(Complex(3.0, -0.7), r_down);
    auto overlap = make_matrix_at(Complex(1.0, 0.0), r_overlap);
    module_rt::RealSpaceHSHistory<Complex> history;
    const ModuleBase::Vector3<double> lattice_phase(0.13, -0.21, 0.07);
    EXPECT_THROW(history.phase_map(lattice_phase), std::invalid_argument);
    history.capture({&up, &down}, overlap, 6);
    // Current operators can discard all those neighbours. The accepted
    // snapshot must still supply its own complete phase coverage.
    up = make_matrix(Complex(9.0, 0.0));
    down = make_matrix(Complex(8.0, 0.0));
    overlap = make_matrix(Complex(7.0, 0.0));
    const auto phase = history.phase_map(lattice_phase);
    EXPECT_EQ(phase.size(), 3u);
    EXPECT_EQ(phase.count(ModuleBase::Vector3<int>(1, 0, 0)), 0u);
    for (const auto& r : {r_up, r_down, r_overlap})
    {
        const double argument = lattice_phase.x * r.x + lattice_phase.y * r.y + lattice_phase.z * r.z;
        EXPECT_NEAR(std::abs(phase.at(r) - std::exp(Complex(0.0, argument))), 0.0, 1e-14);
    }
    std::vector<Complex> h(4);
    std::vector<Complex> s(4);
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    history.fold(1, zero, zero, phase, 2, 0, h, s);
    EXPECT_NEAR(std::abs(h[1] - Complex(6.0, -1.4) * phase.at(r_down)), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(s[1] - Complex(2.0, 0.0) * phase.at(r_overlap)), 0.0, 1e-14);
    const double infinity = std::numeric_limits<double>::infinity();
    EXPECT_THROW(history.phase_map(ModuleBase::Vector3<double>(infinity, 0.0, 0.0)), std::invalid_argument);
    EXPECT_EQ(history.electronic_step(), 6);
    EXPECT_EQ(history.phase_map(lattice_phase).size(), 3u);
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
