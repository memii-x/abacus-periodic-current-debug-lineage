#include "source_lcao/module_rt/real_space_hs_history.h"

#include <gtest/gtest.h>
#include <limits>
#include "source_base/constants.h"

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
    history.capture({&up, &down}, overlap, 6, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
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
    history.capture({&up, &down}, overlap, 4, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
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
    const ModuleBase::Vector3<double> no_field(0.0, 0.0, 0.0);
    history.capture({&h_source}, s_source, 2, no_field);
    EXPECT_THROW(history.capture({&h_source}, s_source, 1, no_field), std::invalid_argument);
    EXPECT_THROW(history.capture({&h_source, nullptr}, s_source, 3, no_field), std::invalid_argument);
    EXPECT_THROW(history.capture({&h_source}, s_source, 3,
        ModuleBase::Vector3<double>(std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0)), std::invalid_argument);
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

TEST(RealSpaceHSHistory, ImageRelabelRequiresHybridPhaseAndKetConnection)
{
    // A source-matched algebraic oracle, not an enabled production sewing path.
    // boundary_shift b means tau_new=tau_old+b. For pair (i,j), preservation
    // of the physical separation requires R_new=R_old+b_i-b_j.
    const ModuleBase::Vector3<int> r(1, -2, 0);
    const ModuleBase::Vector3<int> bi(-1, 0, 1);
    const ModuleBase::Vector3<int> bj(0, 1, -1);
    const auto r_new = r + bi - bj;
    const ModuleBase::Vector3<double> k(0.17, -0.08, 0.11);
    // These are projections on lattice vectors, already including lat0.
    // Non-collinear entries exercise a general (not just orthogonal) lattice.
    const ModuleBase::Vector3<double> a(0.13, -0.21, 0.07);
    const ModuleBase::Vector3<double> e_ha(0.04, -0.015, 0.025);
    const Complex overlap(0.27, -0.08);
    const Complex physical_h(0.61, 0.14);
    const Complex position_x(0.12, -0.03);
    const Complex position_y(-0.17, 0.02);
    const Complex position_z(0.09, 0.04);
    const auto projection = [](const ModuleBase::Vector3<double>& v,
                               const ModuleBase::Vector3<int>& image)
    {
        return v.x * image.x + v.y * image.y + v.z * image.z;
    };
    const Complex e_position = e_ha.x * position_x + e_ha.y * position_y + e_ha.z * position_z;
    const Complex h_old = physical_h + 2.0 * (e_position - projection(e_ha, r) * overlap);
    // Translating both orbital centres by b_i translates <r> by b_i*S.
    const Complex h_new = physical_h + 2.0 * (e_position + projection(e_ha, bi) * overlap
                                             - projection(e_ha, r_new) * overlap);
    EXPECT_NEAR(std::abs(h_new - h_old - 2.0 * projection(e_ha, bj) * overlap), 0.0, 1e-14);

    const auto make_pair_matrix = [](const Complex value, const ModuleBase::Vector3<int>& image)
    {
        const int begins[] = {0, 1, 2};
        hamilt::HContainer<Complex> matrix(2);
        hamilt::AtomPair<Complex> pair(0, 1, image.x, image.y, image.z, begins, begins, 2);
        matrix.insert_pair(pair);
        matrix.allocate(nullptr, true);
        matrix.get_atom_pair(0).get_HR_values(0).get_pointer()[0] = value;
        return matrix;
    };
    auto h_before = make_pair_matrix(h_old, r);
    auto h_down = make_pair_matrix(h_old * 1.4, r);
    auto s_before = make_pair_matrix(overlap, r);
    auto h_after = make_pair_matrix(h_new, r_new);
    auto s_after = make_pair_matrix(overlap, r_new);
    const ModuleBase::Vector3<double> q = k * ModuleBase::TWO_PI + a;
    const Complex ui = std::exp(Complex(0.0, projection(q, bi)));
    const Complex uj = std::exp(Complex(0.0, projection(q, bj)));
    const Complex transform = ui * std::conj(uj);
    const std::map<ModuleBase::Vector3<int>, Complex> old_phase = {
        {r, std::exp(Complex(0.0, projection(a, r)))}};
    const std::map<ModuleBase::Vector3<int>, Complex> new_phase = {
        {r_new, std::exp(Complex(0.0, projection(a, r_new)))}};
    module_rt::RealSpaceHSHistory<Complex> transported;
    transported.capture({&h_before, &h_down}, s_before, 9, e_ha * 2.0);
    transported.transport_images({bi, bj});
    EXPECT_EQ(transported.electronic_step(), 9);
    EXPECT_EQ(transported.spin_count(), 2u);
    EXPECT_EQ(transported.phase_map(a).count(r_new), 1u);
    EXPECT_EQ(transported.phase_map(a).count(r), 0u);
    EXPECT_THROW(transported.transport_images({bi}), std::invalid_argument);
    EXPECT_THROW(transported.transport_images({ModuleBase::Vector3<int>(std::numeric_limits<int>::max(), 0, 0),
                                               ModuleBase::Vector3<int>(-1, 0, 0)}), std::invalid_argument);
    EXPECT_EQ(transported.phase_map(a).count(r_new), 1u);
    for (int layout : {0, 1})
    {
        std::vector<Complex> ho(4, 0.0);
        std::vector<Complex> so(4, 0.0);
        std::vector<Complex> hn(4, 0.0);
        std::vector<Complex> sn(4, 0.0);
        module_rt::folding_HR_td(h_before, ho.data(), k, a, old_phase, 2, layout);
        module_rt::folding_HR_td(s_before, so.data(), k, a, old_phase, 2, layout);
        module_rt::folding_HR_td(h_after, hn.data(), k, a, new_phase, 2, layout);
        module_rt::folding_HR_td(s_after, sn.data(), k, a, new_phase, 2, layout);
        const int index = layout == 0 ? 1 : 2;
        EXPECT_NEAR(std::abs(sn[index] - transform * so[index]), 0.0, 1e-14);
        const Complex expected = transform * ho[index] + 2.0 * projection(e_ha, bj) * sn[index];
        EXPECT_NEAR(std::abs(hn[index] - expected), 0.0, 1e-14);
        for (std::size_t spin : {0u, 1u})
        {
            std::vector<Complex> transported_h(4);
            std::vector<Complex> transported_s(4);
            transported.fold(spin, k, a, transported.phase_map(a), 2, layout, transported_h, transported_s);
            for (int v = 0; v < 4; ++v)
            {
                const Complex spin_h = spin == 0 ? hn[v] : hn[v] + 0.4 * transform * ho[v];
                EXPECT_NEAR(std::abs(transported_h[v] - spin_h), 0.0, 1e-14);
                EXPECT_NEAR(std::abs(transported_s[v] - sn[v]), 0.0, 1e-14);
            }
        }
        // A k-only phase and dropping the connection are independently wrong.
        const Complex k_only = std::exp(Complex(0.0, projection(k * ModuleBase::TWO_PI, bi - bj)));
        EXPECT_GT(std::abs(sn[index] - k_only * so[index]), 1e-3);
        EXPECT_GT(std::abs(hn[index] - transform * ho[index]), 1e-3);
    }
    transported.transport_images({ModuleBase::Vector3<int>(-bi.x, -bi.y, -bi.z),
                                  ModuleBase::Vector3<int>(-bj.x, -bj.y, -bj.z)});
    std::vector<Complex> roundtrip_h(4);
    std::vector<Complex> roundtrip_s(4);
    transported.fold(0, k, a, transported.phase_map(a), 2, 0, roundtrip_h, roundtrip_s);
    const Complex old_fold = std::exp(Complex(0.0, projection(q, r)));
    EXPECT_NEAR(std::abs(roundtrip_h[1] - h_old * old_fold), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(roundtrip_s[1] - overlap * old_fold), 0.0, 1e-14);
    EXPECT_EQ(h_before.get_atom_pair(0).get_HR_values(0).get_pointer()[0], h_old);
    EXPECT_EQ(s_before.get_atom_pair(0).get_HR_values(0).get_pointer()[0], overlap);

    // Check the moving-frame derivative sign independently of folding.
    // q_dot=-E_ha, C_new=U*C_old, H_Ry_new=U*H_Ry_old*U^dagger+2*S_new*E.b.
    const double epsilon = 1e-6;
    const auto coefficient_phase = [&](const double t)
    {
        return std::exp(Complex(0.0, projection(q - e_ha * t, bj)));
    };
    const Complex derivative = (coefficient_phase(epsilon) - coefficient_phase(-epsilon)) / (2.0 * epsilon);
    EXPECT_NEAR(std::abs(Complex(0.0, 1.0) * derivative / uj - projection(e_ha, bj)), 0.0, 1e-10);
}

TEST(RealSpaceHSHistory, ImageTransportPreservesEmptyLocalBlocks)
{
    for (const auto& shape : {std::make_pair(0, 1), std::make_pair(1, 0), std::make_pair(0, 0)})
    {
        const int row_begin[] = {0, shape.first};
        const int col_begin[] = {0, shape.second};
        hamilt::HContainer<Complex> h(1);
        hamilt::AtomPair<Complex> pair(0, 0, 1, 0, 0, row_begin, col_begin, 1);
        h.insert_pair(pair);
        h.allocate(nullptr, true);
        module_rt::RealSpaceHSHistory<Complex> history;
        history.capture({&h}, h, 1, ModuleBase::Vector3<double>(0.12, 0.0, 0.0));
        history.transport_images({ModuleBase::Vector3<int>(1, 0, 0)});
        const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
        std::vector<Complex> folded_h;
        std::vector<Complex> folded_s;
        EXPECT_NO_THROW(history.fold(0, zero, zero, history.phase_map(zero), 1, 0, folded_h, folded_s));
        EXPECT_TRUE(folded_h.empty());
        EXPECT_TRUE(folded_s.empty());
        EXPECT_EQ(history.electronic_step(), 1);
    }
}
