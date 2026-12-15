#include "source_lcao/module_rt/propagation_endpoint.h"
#include "source_lcao/module_rt/paired_fold.h"
#include "source_lcao/module_rt/paired_sweep.h"
#include "source_base/parallel_global.h"
#include "source_lcao/module_rt/td_folding.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/hamilt_base.h"
#include <gtest/gtest.h>
#include <limits>

namespace
{
using Complex = std::complex<double>;
using Image = ModuleBase::Vector3<int>;

template <typename TR>
TR value(const double real, const double imaginary) { return TR(real); }
template <>
Complex value<Complex>(const double real, const double imaginary) { return Complex(real, imaginary); }

template <typename TR>
hamilt::HContainer<TR> matrix_at(const Image& r)
{
    const int begins[] = {0, 2};
    hamilt::HContainer<TR> result(1);
    hamilt::AtomPair<TR> pair(0, 0, r.x, r.y, r.z, begins, begins, 1);
    result.insert_pair(pair);
    result.allocate(nullptr, true);
    return result;
}

template <typename TR>
void append_legacy_phase(const hamilt::HContainer<TR>& matrix, const UnitCell& cell,
    const ModuleBase::Vector3<double>& a, std::map<Image, Complex>& phase)
{
    for (int i = 0; i < matrix.size_atom_pairs(); ++i)
    {
        const auto& pair = matrix.get_atom_pair(i);
        for (int j = 0; j < pair.get_R_size(); ++j)
        {
            const auto r = pair.get_R_index(j);
            const auto cart = double(r.x) * cell.a1 + double(r.y) * cell.a2 + double(r.z) * cell.a3;
            const double argument = a * cart * cell.lat0;
            phase[r] = std::polar(1.0, argument);
        }
    }
}

template <typename TR>
void check_folding(const bool column_major)
{
    UnitCell cell;
    cell.a1 = {1.0, 0.3, -0.1};
    cell.a2 = {-0.2, 1.3, 0.4};
    cell.a3 = {0.5, -0.1, 1.7};
    cell.lat0 = 4.1;
    Parallel_Orbitals layout;
    layout.nrow = 2;
    layout.ncol = 2;
    layout.nloc = 4;
    auto hr = matrix_at<TR>({1, -2, 0});
    auto sr = matrix_at<TR>({-2, 0, 1});
    const std::vector<ModuleBase::Vector3<double>> points = {{0.0, 0.0, 0.0},
        {0.17, -0.21, 0.43}, {-0.4, 0.11, 0.31}};
    const ModuleBase::Vector3<double> a(0.13, -0.08, 0.21);
    module_rt::RealSpaceEndpointMatrices<TR> provider(hr, sr, cell, layout, points, a,
                                                    column_major, nullptr);
    Complex* first_h = nullptr;
    for (int k = 0; k < 3; ++k)
    {
        // Same-sized topology replacement must not be hidden by a size-only
        // cache guard. This also models HR's mutable spin-buffer contents.
        if (k == 2)
        {
            hr = matrix_at<TR>({3, 1, -1});
            sr = matrix_at<TR>({0, -1, 2});
        }
        for (int i = 0; i < 4; ++i)
        {
            hr.get_atom_pair(0).get_pointer(0)[i] = value<TR>((k + 1) * (i + 1) * 0.13, 0.02 * i);
            sr.get_atom_pair(0).get_pointer(0)[i] = value<TR>((k + 2) * (i + 1) * 0.07, -0.03 * i);
        }
        std::map<Image, Complex> phase;
        append_legacy_phase(hr, cell, a, phase);
        append_legacy_phase(sr, cell, a, phase);
        std::vector<Complex> expected_h(4);
        std::vector<Complex> expected_s(4);
        const int order = column_major ? 1 : 0;
        module_rt::folding_HR_td(hr, expected_h.data(), points[k], a, phase, 2, order);
        module_rt::folding_HR_td(sr, expected_s.data(), points[k], a, phase, 2, order);
        const auto result = provider.prepare(k);
        if (k == 0)
        {
            first_h = result.h.p;
        }
        EXPECT_EQ(first_h, result.h.p);
        EXPECT_EQ(result.h.desc, layout.desc);
        EXPECT_EQ(result.h.row, 2u);
        EXPECT_EQ(result.h.col, 2u);
        for (int i = 0; i < 4; ++i)
        {
            EXPECT_EQ(result.h.p[i], expected_h[i]);
            EXPECT_EQ(result.s.p[i], expected_s[i]);
        }
        const std::size_t expected_phases = k == 2 ? 4 : 2;
        EXPECT_EQ(provider.phase_count(), expected_phases);
        const auto repeated = provider.prepare(k);
        EXPECT_EQ(repeated.h.p[0], expected_h[0]); // fresh zero, not accumulated
    }
    EXPECT_THROW(provider.prepare(-1), std::out_of_range);
    EXPECT_THROW(provider.prepare(3), std::out_of_range);
    const ModuleBase::Vector3<double> next_a(0.31, 0.09, -0.12);
    module_rt::RealSpaceEndpointMatrices<TR> next(hr, sr, cell, layout, points, next_a,
                                                column_major, nullptr);
    EXPECT_EQ(next.phase_count(), 0u);
    const auto old_result = provider.prepare(0);
    const auto new_result = next.prepare(0);
    EXPECT_GT(std::abs(old_result.h.p[0] - new_result.h.p[0]), 1e-5);
}

class TraceHamiltonian : public hamilt::HamiltBase
{
public:
    std::vector<int> updated;
    void updateHk(const int k) override { updated.push_back(k); }
};

class TraceProvider : public module_rt::EndpointMatrixProvider
{
public:
    explicit TraceProvider(const TraceHamiltonian& source) : source_(source) {}
    std::vector<int> prepared;
    module_rt::EndpointMatrices prepare(const int k) override
    {
        EXPECT_EQ(source_.updated.size(), prepared.size() + 1);
        EXPECT_EQ(source_.updated.back(), k);
        prepared.push_back(k);
        return module_rt::EndpointMatrices{};
    }
private:
    const TraceHamiltonian& source_;
};
}

TEST(PropagationEndpoint, RealAndComplexBothStorageOrdersMatchLegacyExactly)
{
    check_folding<double>(true);
    check_folding<double>(false);
    check_folding<Complex>(true);
    check_folding<Complex>(false);
}

TEST(PropagationEndpoint, OneUpdatePerKBeforeProviderAndOrdinaryNullPath)
{
    TraceHamiltonian source;
    TraceProvider provider(source);
    for (int k = 0; k < 4; ++k)
    {
        module_rt::prepare_propagation_endpoint(source, k, &provider, nullptr);
    }
    EXPECT_EQ(source.updated, provider.prepared);
    EXPECT_EQ(source.updated.size(), 4u);
    const auto ordinary = module_rt::prepare_propagation_endpoint(source, 4, nullptr, nullptr);
    EXPECT_EQ(source.updated.size(), 5u);
    EXPECT_EQ(ordinary.h.p, nullptr);
    EXPECT_EQ(ordinary.s.p, nullptr);
}

TEST(PropagationEndpoint, RejectsNonfiniteFieldBeforeFolding)
{
    UnitCell cell;
    Parallel_Orbitals layout;
    layout.nloc = 4;
    auto hr = matrix_at<double>({0, 0, 0});
    auto sr = matrix_at<double>({0, 0, 0});
    const std::vector<ModuleBase::Vector3<double>> points = {{0, 0, 0}};
    const ModuleBase::Vector3<double> invalid(std::numeric_limits<double>::infinity(), 0, 0);
    EXPECT_THROW(module_rt::RealSpaceEndpointMatrices<double> provider(
        hr, sr, cell, layout, points, invalid, true, nullptr), std::invalid_argument);
}

TEST(PropagationEndpoint, ReadsCurrentSpinAllocationAndStoredFallbackOwnsCopies)
{
    UnitCell cell;
    cell.a1 = {1, 0, 0};
    cell.a2 = {0, 1, 0};
    cell.a3 = {0, 0, 1};
    cell.lat0 = 1;
    Parallel_Orbitals layout;
    layout.nrow = layout.ncol = 2;
    layout.nloc = 4;
    auto hr = matrix_at<Complex>({0, 0, 0});
    auto sr = matrix_at<Complex>({0, 0, 0});
    std::vector<Complex> spin_up(4, Complex(2, 0.1));
    std::vector<Complex> spin_down(4, Complex(3, -0.2));
    const std::vector<ModuleBase::Vector3<double>> points = {{0, 0, 0}, {0.1, 0.2, 0.3}};
    const ModuleBase::Vector3<double> a(0.1, 0.2, 0.3);
    module_rt::RealSpaceEndpointMatrices<Complex> provider(hr, sr, cell, layout, points, a, true, nullptr);
    hr.allocate(spin_up.data(), false);
    EXPECT_EQ(provider.prepare(0).h.p[0], spin_up[0]);
    hr.allocate(spin_down.data(), false);
    EXPECT_EQ(provider.prepare(1).h.p[0], spin_down[0]);
    hr.allocate(spin_up.data(), false);
    EXPECT_EQ(provider.prepare(0).h.p[0], spin_up[0]);
    TraceHamiltonian source;
    module_rt::StoredEndpointMatrices stored(source, provider, 2, nullptr);
    EXPECT_EQ(source.updated.size(), 2u);
    spin_up[0] = Complex(91, 5);
    EXPECT_EQ(provider.prepare(0).h.p[0], spin_up[0]);
    EXPECT_EQ(stored.prepare(0).h.p[0], Complex(2, 0.1));
    EXPECT_EQ(stored.prepare(1).h.p[0], Complex(2, 0.1));
    EXPECT_THROW(stored.prepare(-1), std::out_of_range);
    EXPECT_THROW(stored.prepare(2), std::out_of_range);
}

TEST(PairedFold, TwoPhasesDisjointImagesAndShortTail)
{
    UnitCell cell;
    cell.a1 = {0.9, 0.14, 0.05};
    cell.a2 = {0.11, 1.4, -0.13};
    cell.a3 = {0.03, 0.0, 0.7};
    cell.lat0 = 3.5;
    Parallel_Orbitals layout;
    layout.nrow = 3;
    layout.ncol = 4;
    layout.nloc = 12;
    int row[] = {0, 1, 3};
    int col[] = {0, 3, 4};
    hamilt::HContainer<Complex> h(2);
    hamilt::HContainer<Complex> s(2);
    for (int i = 0; i < 3; ++i)
    {
        h.insert_pair(hamilt::AtomPair<Complex>(1, 0, -1, i, 2, row, col, 2));
    }
    s.insert_pair(hamilt::AtomPair<Complex>(0, 1, 1, 2, -3, row, col, 2));
    h.allocate(nullptr, true);
    s.allocate(nullptr, true);
    auto& pair = h.get_atom_pair(0);
    ASSERT_EQ(pair.get_R_size(), 3u);
    ASSERT_EQ(pair.get_row_size(), 2);
    ASSERT_EQ(pair.get_col_size(), 3);
    for (int r = 0; r < 3; ++r)
    {
        for (int i = 0; i < 6; ++i)
        {
            pair.get_pointer(r)[i] = Complex(0.025 * (i + 1), 0.14 * r - 0.01 * i);
        }
    }
    s.get_atom_pair(0).get_pointer(0)[0] = Complex(0.32, 0.41);
    const ModuleBase::Vector3<double> stage(-0.03, 0.16, -0.04);
    const ModuleBase::Vector3<double> arrival(0.11, -0.1, 0.2);
    std::vector<ModuleBase::Vector3<double>> points;
    for (int k = 0; k < 35; ++k)
    {
        points.emplace_back(0.013 * k, 0.01 * k, -0.07);
    }
    module_rt::PairedFold::Phases phase;
    append_legacy_phase(h, cell, stage, phase);
    append_legacy_phase(s, cell, stage, phase);
    module_rt::PairedFold batch(h, s, cell, layout, points, arrival, phase, nullptr, nullptr);
    module_rt::EndpointMatrices first;
    module_rt::EndpointMatrices second;
    for (int k = 0; k < 35; ++k)
    {
        std::vector<Complex> hs(layout.nloc);
        std::vector<Complex> ss(layout.nloc);
        module_rt::folding_HR_td(h, hs.data(), points[k], stage, phase, layout.nrow, 1);
        module_rt::folding_HR_td(s, ss.data(), points[k], stage, phase, layout.nrow, 1);
        const auto ref = batch.prepare(k);
        batch.matrices(k, first, second);
        EXPECT_EQ(first.h.desc, layout.desc);
        EXPECT_EQ(second.s.desc, layout.desc);
        for (int i = 0; i < 12; ++i)
        {
            EXPECT_LT(std::abs(first.h.p[i] - hs[i]), 1e-13);
            EXPECT_LT(std::abs(first.s.p[i] - ss[i]), 1e-13);
            EXPECT_LT(std::abs(second.h.p[i] - ref.h.p[i]), 1e-13);
            EXPECT_LT(std::abs(second.s.p[i] - ref.s.p[i]), 1e-13);
        }
    }
    EXPECT_THROW(batch.matrices(35, first, second), std::invalid_argument);
    phase.clear();
    module_rt::PairedFold missing(h, s, cell, layout, points, arrival, phase, nullptr, nullptr);
    EXPECT_THROW(missing.matrices(0, first, second), std::out_of_range);
    EXPECT_THROW(missing.matrices(0, first, second), std::out_of_range);
}

TEST(PairedSweep, FullSweepFirstAndLastAndInvalidModes)
{
    UnitCell cell;
    cell.lat0 = 1.0;
    Parallel_Orbitals layout;
    layout.nrow = 2;
    layout.ncol = 2;
    layout.nloc = 4;
    auto h = matrix_at<Complex>({0, 0, 0});
    auto s = matrix_at<Complex>({0, 0, 0});
    h.get_atom_pair(0).get_pointer(0)[0] = Complex(1.3, 0.9);
    s.get_atom_pair(0).get_pointer(0)[3] = Complex(1.0);
    const module_rt::PairedFold::Vector zero(0.0, 0.0, 0.0);
    module_rt::PairedFold::Phases phase;
    phase[Image(0, 0, 0)] = Complex(1.0);
    for (const int n : {1, 2, 33, 35})
    {
        const std::vector<module_rt::PairedFold::Vector> points(n, zero);
        module_rt::PairedFold provider(h, s, cell, layout, points, zero, phase, nullptr, nullptr);
        module_rt::PairedSweep sweep(&provider, true, false, "batch");
        EXPECT_TRUE(sweep.valid());
        EXPECT_TRUE(sweep.enabled());
        EXPECT_FALSE(module_rt::PairedSweep(nullptr, true, false, "batch").valid());
        EXPECT_FALSE(module_rt::PairedSweep(&provider, false, true, "batch").valid());
        EXPECT_FALSE(module_rt::PairedSweep(&provider, true, false, "check").valid());
        EXPECT_FALSE(module_rt::PairedSweep(&provider, true, false, "unknown").valid());
        EXPECT_TRUE(module_rt::PairedSweep(&provider, false, true, "check").valid());
        EXPECT_FALSE(module_rt::PairedSweep(nullptr, false, false, nullptr).enabled());
        TraceHamiltonian source;
        for (int k = 0; k < n; ++k)
        {
            module_rt::EndpointMatrices stage{};
            module_rt::EndpointMatrices arrival{};
            sweep.prepare(k, n, source);
            sweep.select(stage, arrival);
            EXPECT_EQ(stage.h.p[0], Complex(1.3, 0.9));
            EXPECT_EQ(arrival.s.p[3], Complex(1.0));
        }
        const std::vector<int> expected = n == 1 ? std::vector<int>{0} : std::vector<int>{0, n - 1};
        EXPECT_EQ(source.updated, expected);
    }
}

#ifdef __MPI
int main(int argc, char** argv)
{
    int process_count = 0;
    int threads_per_process = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc,argv,process_count,threads_per_process,rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc,argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
#endif
