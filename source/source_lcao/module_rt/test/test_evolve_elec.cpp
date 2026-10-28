#include "source_lcao/module_rt/evolve_elec.h"
#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/actual_map_defect_parallel.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace module_rt
{
// This target verifies fixed-gauge CPU propagation. The unrelated moving-gauge
// branch is linked only by this exact-signature rejection stub; calling it is
// a test failure, never a numerical reference or moving-gauge validation.
template <>
void TD_MovingGauge::get_P_k<std::complex<double>>(
    const UnitCell*, const ModuleBase::Vector3<double>&, std::complex<double>*, int, int) const
{
    throw std::logic_error("The fixed-gauge Evolve_elec fixture entered moving-gauge code");
}

class EvolveElecTestAccess
{
  public:
    static void run(const bool compensated, const int bands, const int basis, const int nks,
                    hamilt::Hamilt<std::complex<double>>* hamiltonian, Parallel_Orbitals& layout,
                    psi::Psi<std::complex<double>>* current, psi::Psi<std::complex<double>>* left,
                    ct::Tensor& previous_h, ct::Tensor& previous_s, ModuleBase::matrix& energies,
                    std::ofstream& log, const std::vector<std::vector<int>>& selected,
                    const std::vector<std::vector<double>>& weights,
                    const std::vector<EndpointMatrices>& endpoints,
                    const std::vector<MidpointMatrices>& midpoints, const double timestep_fs,
                    const std::vector<ActualMapDefectCallerContext>& contexts)
    {
        const int step = 1;
        const int iteration = 2;
        const int propagator = 3;
        const bool disabled = false;
        const bool enabled = true;
        TD_MovingGauge* moving = nullptr;
        const UnitCell* cell = nullptr;
        const std::vector<ModuleBase::Vector3<double>> kpoints;
        std::ostream* diagnostics = nullptr;
        if (compensated)
        {
            Evolve_elec<>::solve_psi(step, bands, basis, nks, hamiltonian, layout, current, left,
                previous_h, previous_s, energies, log, propagator, disabled, disabled, moving, cell,
                kpoints, disabled, enabled, selected, weights, enabled, disabled, iteration,
                diagnostics, &endpoints, &midpoints, timestep_fs, contexts);
        }
        else
        {
            const std::vector<MidpointMatrices>* no_midpoints = nullptr;
            Evolve_elec<>::solve_psi(step, bands, basis, nks, hamiltonian, layout, current, left,
                previous_h, previous_s, energies, log, propagator, disabled, disabled, moving, cell,
                kpoints, disabled, enabled, selected, weights, enabled, disabled, iteration,
                diagnostics, &endpoints, no_midpoints);
        }
    }
};
}

namespace
{
using Complex = std::complex<double>;

bool supported_world()
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    return size == 1 || size == 2;
}

void finish_started_timer(const std::string& owner, const std::string& name)
{
    // Expected exceptions leave the production wrapper before its timer end.
    // Close only actually started keys so shuffled cases remain independent.
    const auto group = ModuleBase::timer::timer_pool.find(owner);
    if (group == ModuleBase::timer::timer_pool.end()) { return; }
    const auto entry = group->second.find(name);
    if (entry != group->second.end() && !entry->second.start_flag)
    {
        ModuleBase::timer::end(owner, name);
    }
}

class CachedHamiltonian : public hamilt::Hamilt<Complex>
{
  public:
    CachedHamiltonian(const Parallel_Orbitals& layout,
                      const std::vector<std::vector<Complex>>& per_k_h,
                      std::vector<Complex>& overlap)
        : layout_(layout), per_k_h_(per_k_h), overlap_(overlap)
    {
        cache_ = per_k_h.back();
    }

    void updateHk(const int ik) override
    {
        ++updates;
        cache_ = per_k_h_.at(ik);
    }

    void matrix(hamilt::MatrixBlock<Complex>& h, hamilt::MatrixBlock<Complex>& s) override
    {
        h = {cache_.data(), static_cast<std::size_t>(layout_.nrow),
             static_cast<std::size_t>(layout_.ncol), layout_.desc};
        s = {overlap_.data(), static_cast<std::size_t>(layout_.nrow),
             static_cast<std::size_t>(layout_.ncol), layout_.desc};
    }

    const std::vector<Complex>& cache() const { return cache_; }
    int updates = 0;

  private:
    const Parallel_Orbitals& layout_;
    const std::vector<std::vector<Complex>>& per_k_h_;
    std::vector<Complex>& overlap_;
    std::vector<Complex> cache_;
};

class EvolveElecCase
{
  public:
    EvolveElecCase()
    {
        Cblacs_pinfo(&rank, &size);
        Cblacs_get(-1, 0, &context);
        std::vector<int> map(size);
        for (int i = 0; i < size; ++i) { map[i] = size - 1 - i; }
        const int grid_rows = 1;
        Cblacs_gridmap(&context, map.data(), grid_rows, grid_rows, size);
        layout.set(basis, basis, 1, context);
        wfc.set(basis, bands, 1, context);
        layout.nbands = bands;
        layout.ncol_bands = wfc.ncol;
        layout.nrow_bands = wfc.nrow;
        layout.nloc_wfc = wfc.nloc;
        layout.nloc_Eij = layout.nloc;
        const int leading = layout.nrow;
        layout.set_desc_wfc_Eij(basis, bands, leading);
        const ct::TensorShape history_shape({nks, layout.nloc});
        history_h = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::CpuDevice, history_shape);
        history_s = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::CpuDevice, history_shape);
        const std::vector<int> no_ngk;
        current.reset(new psi::Psi<Complex>(nks, layout.ncol_bands, layout.nrow, no_ngk, true));
        left.reset(new psi::Psi<Complex>(nks, layout.ncol_bands, layout.nrow, no_ngk, true));
        energies.create(nks, bands, false);
        stage_h.resize(nks);
        endpoint_h.resize(nks);
        endpoints.resize(nks);
        midpoints.resize(nks);
        inputs.resize(nks);
        reports.resize(nks);
        contexts.resize(nks);
        selected.assign(nks, {2, 0});
        weights.assign(nks, {0.7, 0.7});
        std::vector<Complex> identity(basis * basis, 0.0);
        for (int i = 0; i < basis; ++i) { identity[i * basis + i] = 1.0; }
        overlap = local_square(identity);
        const auto overlap_block = block(overlap);
        const bool owner = layout.get_coord_row() == 0 && layout.get_coord_col() == 0;
        for (int ik = 0; ik < nks; ++ik)
        {
            std::vector<Complex> dense_h(basis * basis, 0.0);
            const double scale = 0.4 + 0.6 * ik;
            dense_h[1] = scale * Complex(0.3, -0.1);
            dense_h[basis] = std::conj(dense_h[1]);
            dense_h[2 * basis + 3] = scale * Complex(-0.2, 0.15);
            dense_h[3 * basis + 2] = std::conj(dense_h[2 * basis + 3]);
            stage_h[ik] = local_square(dense_h);
            auto dense_endpoint_h = identity;
            for (auto& value : dense_endpoint_h) { value *= 2.0 * (ik + 1); }
            endpoint_h[ik] = local_square(dense_endpoint_h);
            endpoints[ik] = {block(endpoint_h[ik]), overlap_block};
            midpoints[ik] = {block(stage_h[ik]), overlap_block};
            auto& input = inputs[ik];
            input.coefficient_generator = dense_h;
            for (auto& value : input.coefficient_generator) { value *= Complex(0.0, -0.5); }
            input.physical_defect.assign(basis * basis, 0.0);
            input.frames.left_root = identity;
            input.frames.left_inverse_root = identity;
            input.frames.right_root = identity;
            input.frames.right_inverse_root = identity;
            input.frames.stage_root = identity;
            input.frames.stage_inverse_root = identity;
            input.timestep_ha = timestep_fs / ModuleBase::AU_to_FS;
            contexts[ik].root_input = owner ? &input : nullptr;
            contexts[ik].left_overlap = overlap_block;
            contexts[ik].report = &reports[ik];
            reports[ik].iterations = -3;
            const std::size_t hs_offset = static_cast<std::size_t>(ik) * layout.nloc;
            std::fill(history_h.data<Complex>() + hs_offset,
                      history_h.data<Complex>() + hs_offset + layout.nloc, Complex(0.0));
            std::copy(overlap.begin(), overlap.end(), history_s.data<Complex>() + hs_offset);
            current->fix_k(ik);
            left->fix_k(ik);
            for (int column = 0; column < wfc.ncol; ++column)
            {
                const int global_column = wfc.local2global_col(column);
                for (int row = 0; row < wfc.nrow; ++row)
                {
                    const int global_row = wfc.local2global_row(row);
                    const int index = column * wfc.nrow + row;
                    Complex value(7.0 + global_column, 0.2 * global_row);
                    const bool occupied = global_column == 0 || global_column == 2;
                    if (occupied)
                    {
                        value = 0.0;
                        if (global_column == global_row) { value = std::polar(1.0, 0.15 * ik); }
                    }
                    left->get_pointer()[index] = value;
                    current->get_pointer()[index] = value;
                    if (occupied) { current->get_pointer()[index] += Complex(0.3, -0.4); }
                }
            }
            for (int band = 0; band < bands; ++band) { energies(ik, band) = 7.0 + band; }
        }
        hamiltonian.reset(new CachedHamiltonian(layout, stage_h, overlap));
    }

    ~EvolveElecCase() { Cblacs_gridexit(context); }

    std::vector<Complex> local_square(const std::vector<Complex>& dense) const
    {
        std::vector<Complex> result(layout.nloc);
        for (int column = 0; column < layout.ncol; ++column)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                result[column * layout.nrow + row] = dense[layout.local2global_col(column) * basis
                                                         + layout.local2global_row(row)];
            }
        }
        return result;
    }

    hamilt::MatrixBlock<Complex> block(std::vector<Complex>& values) const
    {
        return {values.data(), static_cast<std::size_t>(layout.nrow),
                static_cast<std::size_t>(layout.ncol), layout.desc};
    }

    static std::vector<Complex> snapshot(psi::Psi<Complex>& coefficients)
    {
        coefficients.fix_k(0);
        const auto* begin = coefficients.get_pointer();
        return std::vector<Complex>(begin, begin + coefficients.size());
    }

    std::vector<double> energy_snapshot() const
    {
        return std::vector<double>(energies.c, energies.c + energies.nr * energies.nc);
    }

    void run(const bool compensated)
    {
        module_rt::EvolveElecTestAccess::run(compensated, bands, basis_argument, nks, hamiltonian.get(),
            layout, current.get(), left.get(), history_h, history_s, energies, log, selected, weights,
            endpoints, midpoints, timestep_fs, contexts);
    }

    void expect_rejected()
    {
        const auto before = snapshot(*current);
        const auto accepted_left = snapshot(*left);
        const auto before_energies = energy_snapshot();
        int caught = 0;
        try { run(true); }
        catch (const std::exception&) { caught = 1; }
        finish_started_timer("TD_Efficiency", "evolve_k");
        finish_started_timer("Evolve_elec", "solve_psi");
        Parallel_Reduce::reduce_all(caught);
        EXPECT_EQ(caught, size);
        EXPECT_EQ(snapshot(*current), before);
        EXPECT_EQ(snapshot(*left), accepted_left);
        EXPECT_EQ(energy_snapshot(), before_energies);
        EXPECT_EQ(hamiltonian->updates, 0);
        for (const auto& report : reports) { EXPECT_EQ(report.iterations, -3); }
    }

    void expect_direct_reference(const bool compensated)
    {
        auto reference = snapshot(*current);
        auto accepted_left = snapshot(*left);
        auto reference_energies = energy_snapshot();
        const auto cached_before = hamiltonian->cache();
        CachedHamiltonian reference_hamiltonian(layout, stage_h, overlap);
        std::ofstream reference_log;
        for (int ik = 0; ik < nks; ++ik)
        {
            const std::size_t offset = static_cast<std::size_t>(ik) * layout.nloc_wfc;
            const std::size_t hs_offset = static_cast<std::size_t>(ik) * layout.nloc;
            module_rt::OccupiedOrthSettings settings;
            settings.weights = weights[ik];
            auto* coefficients = reference.data() + offset;
            auto* previous = accepted_left.data() + offset;
            auto* old_h = history_h.data<Complex>() + hs_offset;
            auto* old_s = history_s.data<Complex>() + hs_offset;
            auto* values = reference_energies.data() + ik * bands;
            if (compensated)
            {
                auto caller = contexts[ik];
                module_rt::ActualMapDefectParallelReport report;
                caller.report = &report;
                module_rt::evolve_psi(bands, basis, &layout, &reference_hamiltonian, coefficients,
                    previous, old_h, old_s, nullptr, false, values, 3, reference_log, 0,
                    true, selected[ik], &endpoints[ik], settings, &midpoints[ik], timestep_fs, &caller);
            }
            else
            {
                reference_hamiltonian.updateHk(ik);
                const module_rt::MidpointMatrices* no_midpoint = nullptr;
                module_rt::evolve_psi(bands, basis, &layout, &reference_hamiltonian, coefficients,
                    previous, old_h, old_s, nullptr, false, values, 3, reference_log, 0,
                    true, selected[ik], &endpoints[ik], settings, no_midpoint);
            }
        }
        run(compensated);
        const auto actual = snapshot(*current);
        ASSERT_EQ(actual.size(), reference.size());
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_NEAR(std::abs(actual[i] - reference[i]), 0.0, 2e-12);
        }
        const auto actual_energies = energy_snapshot();
        ASSERT_EQ(actual_energies.size(), reference_energies.size());
        for (std::size_t i = 0; i < actual_energies.size(); ++i)
        {
            EXPECT_NEAR(actual_energies[i], reference_energies[i], 2e-12);
        }
        EXPECT_EQ(snapshot(*left), accepted_left);
        if (compensated)
        {
            EXPECT_EQ(hamiltonian->updates, 0);
            EXPECT_EQ(hamiltonian->cache(), cached_before);
            for (const auto& report : reports) { EXPECT_EQ(report.iterations, 0); }
        }
        else { EXPECT_EQ(hamiltonian->updates, nks); }
        for (int ik = 0; ik < nks; ++ik)
        {
            EXPECT_NEAR(energies(ik, 0), 2.0 * (ik + 1), 2e-12);
            EXPECT_NEAR(energies(ik, 2), 2.0 * (ik + 1), 2e-12);
            EXPECT_DOUBLE_EQ(energies(ik, 1), 8.0);
            EXPECT_DOUBLE_EQ(energies(ik, 3), 10.0);
        }
    }

    int rank = 0;
    int size = 0;
    int context = 0;
    int basis = 4;
    int basis_argument = 4;
    int bands = 4;
    int nks = 2;
    double timestep_fs = 0.02;
    Parallel_Orbitals layout;
    Parallel_2D wfc;
    ct::Tensor history_h;
    ct::Tensor history_s;
    std::unique_ptr<psi::Psi<Complex>> current;
    std::unique_ptr<psi::Psi<Complex>> left;
    ModuleBase::matrix energies;
    std::vector<std::vector<Complex>> stage_h;
    std::vector<std::vector<Complex>> endpoint_h;
    std::vector<Complex> overlap;
    std::vector<module_rt::EndpointMatrices> endpoints;
    std::vector<module_rt::MidpointMatrices> midpoints;
    std::vector<module_rt::ActualMapDefectParallelInput> inputs;
    std::vector<module_rt::ActualMapDefectParallelReport> reports;
    std::vector<module_rt::ActualMapDefectCallerContext> contexts;
    std::vector<std::vector<int>> selected;
    std::vector<std::vector<double>> weights;
    std::unique_ptr<CachedHamiltonian> hamiltonian;
    std::ofstream log;
};
}

TEST(EvolveElec, PreparedTwoKStagesMatchDirectCallerWithStaleCache)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    EvolveElecCase fixture;
    fixture.expect_direct_reference(true);
}

TEST(EvolveElec, LegacyOverloadKeepsUpdatesAndOriginalCaller)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    EvolveElecCase fixture;
    // H=0 makes this dispatch/update regression independent of global dt.
    // Nonzero-H legacy numerics remain covered by test_evolve_selected.cpp.
    for (auto& h : fixture.stage_h) { std::fill(h.begin(), h.end(), Complex(0.0)); }
    fixture.expect_direct_reference(false);
}

TEST(EvolveElec, RankLocalInvalidNlocIsRejectedBeforeAllocationOrPublication)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    EvolveElecCase fixture;
    const long saved_nloc = fixture.layout.nloc;
    if (fixture.rank == fixture.size - 1) { fixture.layout.nloc = -1; }
    fixture.expect_rejected();
    fixture.layout.nloc = saved_nloc;
}

TEST(EvolveElec, RankLocalThrowingLogIsRejectedBeforePublication)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    EvolveElecCase fixture;
    if (fixture.rank == fixture.size - 1)
    {
        fixture.log.exceptions(std::ios::failbit | std::ios::badbit);
    }
    fixture.expect_rejected();
    fixture.log.exceptions(std::ios::goodbit);
}

TEST(EvolveElec, RankLocalTypeShapePsiEnergyAndPreparedBlockErrorsAreCollective)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    for (int fault = 0; fault < 7; ++fault)
    {
        SCOPED_TRACE(fault);
        EvolveElecCase fixture;
        const int saved_dimension = fixture.layout.desc[2];
        if (fixture.rank == fixture.size - 1)
        {
            if (fault == 0) { fixture.layout.desc[2] = fixture.basis - 1; }
            if (fault == 1) { fixture.basis_argument = fixture.basis - 1; }
            if (fault == 2)
            {
                const ct::TensorShape shape({fixture.nks, fixture.layout.nloc});
                fixture.history_h = ct::Tensor(ct::DataType::DT_FLOAT, ct::DeviceType::CpuDevice, shape);
            }
            if (fault == 3)
            {
                const ct::TensorShape shape({1, fixture.layout.nloc});
                fixture.history_h = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::CpuDevice, shape);
            }
            if (fault == 4)
            {
                const std::vector<int> no_ngk;
                fixture.current.reset(new psi::Psi<Complex>(1, fixture.layout.ncol_bands,
                                                            fixture.layout.nrow, no_ngk, true));
                fixture.current->zero_out();
            }
            if (fault == 5) { fixture.energies.create(1, fixture.bands, true); }
            if (fault == 6) { fixture.midpoints[0].h.p = nullptr; }
        }
        fixture.expect_rejected();
        fixture.layout.desc[2] = saved_dimension;
    }
}

namespace
{
std::vector<Complex> evolve_dense_product(const std::vector<Complex>& a,
                                         const std::vector<Complex>& b, const int n)
{
    const std::size_t matrix_size = static_cast<std::size_t>(n) * n;
    std::vector<Complex> result(matrix_size);
    for (int column = 0; column < n; ++column)
    {
        for (int row = 0; row < n; ++row)
        {
            for (int inner = 0; inner < n; ++inner)
            {
                result[row + n * column] += a[row + n * inner] * b[inner + n * column];
            }
        }
    }
    return result;
}

template <typename Report>
std::array<int, 14> evolve_complete_report_counts(const Report& report)
{
    return {{report.iterations, report.full_cn_factorizations, report.small_factorizations,
        report.root_cholesky_checks, report.map_evaluations, report.svd_factorizations,
        report.last_svd_rank, report.anderson_attempts, report.anderson_accepted,
        report.anderson_rejected, report.history_resets, report.damping_backtracks,
        report.fallback_steps, report.fresh_closure_failures}};
}

template <typename Report>
std::array<double, 3> evolve_complete_report_metrics(const Report& report)
{
    return {{report.closure_residual, report.endpoint_gram_error, report.max_cn_backward_error}};
}
}

TEST(EvolveElec, AndersonTwoKReportsAndLocalSummaryMatchDistinctDirectReferences)
{
    if (!supported_world()) { GTEST_SKIP() << "Run this fixture with one or two MPI ranks"; }
    EvolveElecCase fixture;
    ASSERT_EQ(fixture.nks, 2);
    const auto before = EvolveElecCase::snapshot(*fixture.current);
    const auto accepted_left = EvolveElecCase::snapshot(*fixture.left);
    const auto cached_before = fixture.hamiltonian->cache();
    auto expected = before;
    std::vector<module_rt::ActualMapDefectStep> direct(fixture.nks);
    for (int ik = 0; ik < fixture.nks; ++ik)
    {
        auto& input = fixture.inputs[ik];
        input.settings.solver = module_rt::ActualMapDefectSolver::DenseReference;
        input.settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        if (ik == 1)
        {
            const auto square = evolve_dense_product(input.coefficient_generator,
                input.coefficient_generator, fixture.basis);
            input.physical_defect = evolve_dense_product(square, input.coefficient_generator, fixture.basis);
            for (auto& value : input.physical_defect) { value /= 12.0; }
        }
        // Both inputs explicitly enable AA. k0 intentionally has K=0 and a
        // completed raw-map report; k1 genuinely evaluates the AA map. Their
        // distinct successful reports expose overwritten/default per-k slots.
        const int occupied = static_cast<int>(fixture.selected[ik].size());
        const std::size_t packed_size = static_cast<std::size_t>(fixture.basis) * occupied;
        std::vector<Complex> packed_left(packed_size);
        const double phase_angle = 0.15 * ik;
        const Complex phase = std::polar(1.0, phase_angle);
        for (int column = 0; column < occupied; ++column)
        {
            const int band = fixture.selected[ik][column];
            packed_left[band + fixture.basis * column] = phase;
        }
        direct[ik] = module_rt::actual_map_defect_step(fixture.basis, occupied, packed_left,
            input.coefficient_generator, input.physical_defect, input.frames,
            input.timestep_ha, input.settings);
        const std::size_t offset = static_cast<std::size_t>(ik) * fixture.layout.nloc_wfc;
        for (int column = 0; column < fixture.wfc.ncol; ++column)
        {
            const int band = fixture.wfc.local2global_col(column);
            const auto selected = std::find(fixture.selected[ik].begin(), fixture.selected[ik].end(), band);
            if (selected == fixture.selected[ik].end()) { continue; }
            const int packed_column = static_cast<int>(selected - fixture.selected[ik].begin());
            for (int row = 0; row < fixture.wfc.nrow; ++row)
            {
                const int global_row = fixture.wfc.local2global_row(row);
                expected[offset + column * fixture.wfc.nrow + row]
                    = direct[ik].endpoint[global_row + fixture.basis * packed_column];
            }
        }
    }
    fixture.run(true);
    const auto actual = EvolveElecCase::snapshot(*fixture.current);
    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        const double endpoint_error = std::abs(actual[i] - expected[i]);
        EXPECT_NEAR(endpoint_error, 0.0, 2e-12);
    }
    const auto final_left = EvolveElecCase::snapshot(*fixture.left);
    EXPECT_EQ(final_left, accepted_left);
    EXPECT_EQ(fixture.hamiltonian->updates, 0);
    EXPECT_EQ(fixture.hamiltonian->cache(), cached_before);
    module_rt::ActualMapDefectWorkSummary summary;
    for (int ik = 0; ik < fixture.nks; ++ik)
    {
        const auto& report = fixture.reports[ik];
        const auto actual_counts = evolve_complete_report_counts(report);
        const auto expected_counts = evolve_complete_report_counts(direct[ik]);
        const auto actual_metrics = evolve_complete_report_metrics(report);
        const auto expected_metrics = evolve_complete_report_metrics(direct[ik]);
        EXPECT_EQ(actual_counts, expected_counts);
        EXPECT_EQ(actual_metrics, expected_metrics);
        EXPECT_GE(report.full_cn_factorizations, 1);
        EXPECT_EQ(report.root_cholesky_checks, 3);
        module_rt::accumulate_actual_map_defect_report(summary, report);
        const double endpoint_energy = 2.0 * (ik + 1);
        EXPECT_NEAR(fixture.energies(ik, 0), endpoint_energy, 2e-12);
        EXPECT_NEAR(fixture.energies(ik, 2), endpoint_energy, 2e-12);
        EXPECT_DOUBLE_EQ(fixture.energies(ik, 1), 8.0);
        EXPECT_DOUBLE_EQ(fixture.energies(ik, 3), 10.0);
    }
    EXPECT_EQ(fixture.reports[0].map_evaluations, 0);
    EXPECT_GT(fixture.reports[1].map_evaluations, 0);
    EXPECT_GT(fixture.reports[1].svd_factorizations, 0);
    EXPECT_NE(fixture.reports[0].iterations, fixture.reports[1].iterations);
    const auto& first = direct[0];
    const auto& second = direct[1];
    EXPECT_EQ(summary.report_count, 2u);
    const int max_iterations = std::max(first.iterations, second.iterations);
    const double max_closure = std::max(first.closure_residual, second.closure_residual);
    const double max_gram = std::max(first.endpoint_gram_error, second.endpoint_gram_error);
    const double max_backward = std::max(first.max_cn_backward_error, second.max_cn_backward_error);
    EXPECT_EQ(summary.max_iterations, max_iterations);
    EXPECT_DOUBLE_EQ(summary.max_closure_residual, max_closure);
    EXPECT_DOUBLE_EQ(summary.max_endpoint_gram_error, max_gram);
    EXPECT_DOUBLE_EQ(summary.max_cn_backward_error, max_backward);
    using Count = unsigned long long;
    const std::array<Count, 12> expected_costs{{
        static_cast<Count>(first.full_cn_factorizations) + second.full_cn_factorizations,
        static_cast<Count>(first.small_factorizations) + second.small_factorizations,
        static_cast<Count>(first.root_cholesky_checks) + second.root_cholesky_checks,
        static_cast<Count>(first.map_evaluations) + second.map_evaluations,
        static_cast<Count>(first.svd_factorizations) + second.svd_factorizations,
        static_cast<Count>(first.anderson_attempts) + second.anderson_attempts,
        static_cast<Count>(first.anderson_accepted) + second.anderson_accepted,
        static_cast<Count>(first.anderson_rejected) + second.anderson_rejected,
        static_cast<Count>(first.history_resets) + second.history_resets,
        static_cast<Count>(first.damping_backtracks) + second.damping_backtracks,
        static_cast<Count>(first.fallback_steps) + second.fallback_steps,
        static_cast<Count>(first.fresh_closure_failures) + second.fresh_closure_failures}};
    const std::array<Count, 12> actual_costs{{summary.full_cn_factorizations, summary.small_factorizations,
        summary.root_cholesky_checks, summary.map_evaluations, summary.svd_factorizations,
        summary.anderson_attempts, summary.anderson_accepted, summary.anderson_rejected,
        summary.history_resets, summary.damping_backtracks, summary.fallback_steps, summary.fresh_closure_failures}};
    EXPECT_EQ(actual_costs, expected_costs);
    EXPECT_EQ(summary.root_cholesky_checks, 6u);
    // Each grid rank has exactly these two reports already; there is no
    // additional reduction or multiplication by the number of MPI ranks.
}
