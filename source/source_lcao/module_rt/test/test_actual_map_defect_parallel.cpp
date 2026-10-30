#include "../actual_map_defect_parallel.h"
#include "../occupied_lowdin.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Input = module_rt::ActualMapDefectParallelInput;
using Result = module_rt::ActualMapDefectParallelResult;

// This fixture deliberately reverses world-rank ownership of BLACS (0,0).
class Grid
{
  public:
    explicit Grid(const bool distribute_rows)
    {
        Cblacs_pinfo(&rank, &size);
        Cblacs_get(-1, 0, &context);
        std::vector<int> map(size);
        for (int i = 0; i < size; ++i)
        {
            map[i] = size - 1 - i;
        }
        const int rows = distribute_rows ? size : 1;
        const int cols = distribute_rows ? 1 : size;
        Cblacs_gridmap(&context, map.data(), rows, rows, cols);
        owner = rank == size - 1;
    }
    ~Grid()
    {
        Cblacs_gridexit(context);
    }
    int context = 0;
    int rank = 0;
    int size = 0;
    bool owner = false;
};

class PackedCase
{
  public:
    explicit PackedCase(const bool distribute_rows) : grid(distribute_rows)
    {
        layout.set(4, 4, 1, grid.context);
        rhs.set(4, 2, 1, grid.context);
        layout.nbands = 2;
        layout.ncol_bands = rhs.ncol;
        layout.nrow_bands = rhs.nrow;
        layout.nloc_wfc = rhs.nloc;
        const int leading = std::max(1, rhs.nrow);
        layout.set_desc_wfc_Eij(4, 2, leading);
    }

    Matrix local(const Matrix& dense) const
    {
        // A genuinely empty vector on empty shards tests the bridge sentinel.
        if (rhs.nrow == 0 || rhs.ncol == 0)
        {
            return {};
        }
        const std::size_t count = static_cast<std::size_t>(layout.desc_wfc[8]) * rhs.ncol;
        Matrix result(count);
        for (int col = 0; col < rhs.ncol; ++col)
        {
            const int global_col = rhs.local2global_col(col);
            for (int row = 0; row < rhs.nrow; ++row)
            {
                const int global_row = rhs.local2global_row(row);
                result[row + col * layout.desc_wfc[8]] = dense[global_row + 4 * global_col];
            }
        }
        return result;
    }

    void expect_local(const Matrix& actual, const Matrix& expected, const double tolerance) const
    {
        const Matrix reference = local(expected);
        if (reference.empty())
        {
            EXPECT_FALSE(actual.empty());
            for (const Complex& value : actual)
            {
                EXPECT_EQ(value, Complex(0.0, 0.0));
            }
            return;
        }
        ASSERT_EQ(actual.size(), reference.size());
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_NEAR(std::abs(actual[i] - reference[i]), 0.0, tolerance);
        }
    }

    Grid grid;
    Parallel_Orbitals layout;
    Parallel_2D rhs;
};

Matrix product(const Matrix& a, const Matrix& b)
{
    Matrix result(b.size());
    const int columns = static_cast<int>(b.size() / 4);
    for (int col = 0; col < columns; ++col)
    {
        for (int row = 0; row < 4; ++row)
        {
            for (int inner = 0; inner < 4; ++inner)
            {
                result[row + 4 * col] += a[row + 4 * inner] * b[inner + 4 * col];
            }
        }
    }
    return result;
}

Matrix add_scaled(const Matrix& a, const Matrix& b, const double weight)
{
    Matrix result(a);
    for (std::size_t i = 0; i < result.size(); ++i)
    {
        result[i] += weight * b[i];
    }
    return result;
}

Matrix commutator(const Matrix& a, const Matrix& b)
{
    const Matrix ab = product(a, b);
    const Matrix ba = product(b, a);
    return add_scaled(ab, ba, -1.0);
}

Matrix spectral(const std::vector<double>& values)
{
    Matrix result(16);
    for (int col = 0; col < 4; ++col)
    {
        for (int row = 0; row < 4; ++row)
        {
            for (int inner = 0; inner < 4; ++inner)
            {
                const double angle = std::acos(-1.0) * (row - col) * inner / 2.0;
                result[row + 4 * col] += 0.25 * values[inner] * std::polar(1.0, angle);
            }
        }
    }
    return result;
}

Matrix metric_root(const double a)
{
    std::vector<double> values{-0.3, -0.1, 0.2, 0.4};
    for (double& value : values)
    {
        value = std::exp(a * value);
    }
    return spectral(values);
}

// Same analytic moving-metric model as the dense test, not a material provider.
Input analytic_input()
{
    Input input;
    input.timestep_ha = 0.25;
    input.frames.left_root = metric_root(-0.1);
    input.frames.left_inverse_root = metric_root(0.1);
    input.frames.right_root = metric_root(-0.25);
    input.frames.right_inverse_root = metric_root(0.25);
    input.frames.stage_root = metric_root(-0.175);
    input.frames.stage_inverse_root = metric_root(0.175);
    Matrix f(16);
    const std::vector<double> energies{0.0, 0.4, 1.1, 2.0};
    for (int i = 0; i < 4; ++i)
    {
        f[5 * i] = Complex(0.0, -energies[i]);
    }
    const std::vector<double> eigenvalues{-0.3, -0.1, 0.2, 0.4};
    const Matrix b = spectral(eigenvalues);
    Matrix j(b);
    for (Complex& value : j)
    {
        value *= 0.6;
    }
    const Matrix first = product(input.frames.stage_inverse_root, f);
    const Matrix second = product(first, input.frames.stage_root);
    input.coefficient_generator = add_scaled(second, j, 1.0);
    const Matrix total = add_scaled(f, j, 1.0);
    const Matrix square = product(total, total);
    input.physical_defect = product(square, total);
    for (Complex& value : input.physical_defect)
    {
        value /= 12.0;
    }
    const Matrix jf = commutator(j, f);
    const Matrix fjf = commutator(f, jf);
    const Matrix jjf = commutator(j, jf);
    input.physical_defect = add_scaled(input.physical_defect, fjf, 1.0 / 12.0);
    input.physical_defect = add_scaled(input.physical_defect, jjf, 1.0 / 24.0);
    return input;
}

Matrix initial_pair()
{
    Matrix result(8);
    result[0] = std::cos(0.3);
    result[2] = Complex(0.0, std::sin(0.3));
    result[5] = std::cos(0.5);
    result[7] = std::sin(0.5);
    return result;
}

void expect_unchanged(const Input& actual, const Input& before)
{
    EXPECT_EQ(actual.coefficient_generator, before.coefficient_generator);
    EXPECT_EQ(actual.physical_defect, before.physical_defect);
    EXPECT_EQ(actual.frames.left_root, before.frames.left_root);
    EXPECT_EQ(actual.frames.left_inverse_root, before.frames.left_inverse_root);
    EXPECT_EQ(actual.frames.right_root, before.frames.right_root);
    EXPECT_EQ(actual.frames.right_inverse_root, before.frames.right_inverse_root);
    EXPECT_EQ(actual.frames.stage_root, before.frames.stage_root);
    EXPECT_EQ(actual.frames.stage_inverse_root, before.frames.stage_inverse_root);
    EXPECT_EQ(actual.timestep_ha, before.timestep_ha);
    EXPECT_EQ(actual.settings.solver, before.settings.solver);
    EXPECT_EQ(actual.settings.max_iterations, before.settings.max_iterations);
    EXPECT_EQ(actual.settings.relative_tolerance, before.settings.relative_tolerance);
    EXPECT_EQ(actual.settings.relaxation, before.settings.relaxation);
    EXPECT_EQ(actual.settings.gram_floor, before.settings.gram_floor);
    EXPECT_EQ(actual.settings.gram_tolerance, before.settings.gram_tolerance);
    EXPECT_EQ(actual.settings.frame_tolerance, before.settings.frame_tolerance);
    EXPECT_EQ(actual.settings.linear_tolerance, before.settings.linear_tolerance);
}

void expect_report(const module_rt::ActualMapDefectParallelReport& report,
                   const module_rt::ActualMapDefectStep& expected)
{
    EXPECT_EQ(report.iterations, expected.iterations);
    EXPECT_EQ(report.full_cn_factorizations, expected.full_cn_factorizations);
    EXPECT_EQ(report.small_factorizations, expected.small_factorizations);
    EXPECT_EQ(report.root_cholesky_checks, expected.root_cholesky_checks);
    EXPECT_NEAR(report.closure_residual, expected.closure_residual, 2e-13);
    EXPECT_NEAR(report.endpoint_gram_error, expected.endpoint_gram_error, 2e-13);
    EXPECT_NEAR(report.max_cn_backward_error, expected.max_cn_backward_error, 2e-13);
}
}

TEST(ActualMapDefectParallel, ZeroDefectMatchesDirectCNAndEndpointLowdin)
{
    // This independent diagonal CN oracle uses h in Hartree atomic time and
    // H in Ry. Two overlapping occupied columns require full endpoint Lowdin.
    for (const bool row_grid : {false, true})
    {
        PackedCase test(row_grid);
        Input input;
        input.timestep_ha = 0.25;
        input.coefficient_generator.resize(16);
        input.physical_defect.resize(16);
        input.frames.left_root.resize(16);
        input.frames.left_inverse_root.resize(16);
        input.frames.right_root.resize(16);
        input.frames.right_inverse_root.resize(16);
        input.frames.stage_root.resize(16);
        input.frames.stage_inverse_root.resize(16);
        const std::vector<double> left_r{1.1, 0.9, 1.3, 0.8};
        const std::vector<double> right_r{1.2, 0.95, 1.1, 0.85};
        const std::vector<double> stage_r{1.15, 0.93, 1.2, 0.83};
        Matrix s_right(16);
        Matrix left_c(8);
        Matrix expected(8);
        for (int row = 0; row < 4; ++row)
        {
            const int diagonal = 5 * row;
            const double h_ry = 0.4 * (row + 1);
            const double s_stage = stage_r[row] * stage_r[row];
            input.coefficient_generator[diagonal] = Complex(0.0, -0.5 * h_ry / s_stage);
            input.frames.left_root[diagonal] = left_r[row];
            input.frames.left_inverse_root[diagonal] = 1.0 / left_r[row];
            input.frames.right_root[diagonal] = right_r[row];
            input.frames.right_inverse_root[diagonal] = 1.0 / right_r[row];
            input.frames.stage_root[diagonal] = stage_r[row];
            input.frames.stage_inverse_root[diagonal] = 1.0 / stage_r[row];
            s_right[diagonal] = right_r[row] * right_r[row];
            const double angle = std::acos(-1.0) * row / 2.0;
            left_c[row] = 0.5 / left_r[row];
            left_c[row + 4] = std::polar(0.5, angle) / left_r[row];
            const Complex phase(0.0, input.timestep_ha * h_ry / (4.0 * s_stage));
            const Complex cayley = (1.0 - phase) / (1.0 + phase);
            expected[row] = cayley * left_c[row];
            expected[row + 4] = cayley * left_c[row + 4];
        }
        const std::vector<int> selected{0, 1};
        module_rt::occupied_lowdin(4, 2, s_right, selected, 1e-12, expected);
        const Matrix local = test.local(left_c);
        const Matrix before(local);
        for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                                   module_rt::ActualMapDefectSolver::LowRank})
        {
            input.settings.solver = solver;
            const Input saved(input);
            const Input* payload = test.grid.owner ? &input : nullptr;
            const Result result = module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload);
            test.expect_local(result.coefficients, expected, 2e-13);
            EXPECT_LT(result.report.endpoint_gram_error, 2e-13);
            EXPECT_EQ(result.report.root_cholesky_checks, 3);
            EXPECT_EQ(local, before);
            expect_unchanged(input, saved);
        }
    }
}

TEST(ActualMapDefectParallel, CoupledMatchesFrozenOracleAndDenseReport)
{
    // Independently frozen NumPy/LAPACK oracle, shared with the dense test.
    const Matrix reference_q{
        Complex(0.95533661823472493, 0.00013325805530192447),
        Complex(2.2010389618039472e-05, -7.5623449754223533e-06),
        Complex(0.080204806987061839, 0.28442769966340326),
        Complex(9.5867162970041574e-06, -8.3025030447470553e-06),
        Complex(-2.2701068047571089e-05, -5.2389289024329388e-06),
        Complex(0.87339832936495676, -0.085619901960530223),
        Complex(-4.5602766184118146e-07, -1.4364019144584294e-05),
        Complex(0.4212802210678126, -0.22883960592193864)};
    const Matrix q = initial_pair();
    for (const bool row_grid : {false, true})
    {
        PackedCase test(row_grid);
        Input input = analytic_input();
        const Matrix left_c = product(input.frames.left_inverse_root, q);
        const Matrix expected = product(input.frames.right_inverse_root, reference_q);
        const Matrix local = test.local(left_c);
        const Matrix before(local);
        for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                                   module_rt::ActualMapDefectSolver::LowRank})
        {
            input.settings.solver = solver;
            const Input saved(input);
            const Input* payload = test.grid.owner ? &input : nullptr;
            const Result result = module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload);
            test.expect_local(result.coefficients, expected, 4e-13);
            // Each rank independently checks the broadcast report, including
            // ranks with an empty packed RHS shard on the four-column grid.
            const Matrix transformed_q = product(input.frames.left_root, left_c);
            const auto dense = module_rt::actual_map_defect_step(4, 2, transformed_q,
                input.coefficient_generator, input.physical_defect, input.frames,
                input.timestep_ha, input.settings);
            expect_report(result.report, dense);
            const Result repeated = module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload);
            EXPECT_EQ(result.coefficients, repeated.coefficients);
            EXPECT_EQ(local, before);
            expect_unchanged(input, saved);
        }
    }
}

TEST(ActualMapDefectParallel, RootFailureIsCollectiveAndPreservesPublishedCandidate)
{
    for (const bool row_grid : {false, true})
    {
        PackedCase test(row_grid);
        const Input valid = analytic_input();
        const Matrix q = initial_pair();
        const Matrix left_c = product(valid.frames.left_inverse_root, q);
        const Matrix local = test.local(left_c);
        const Matrix before(local);
        for (const int failure : {0, 1, 2})
        {
            Input input(valid);
            if (test.grid.owner)
            {
                if (failure == 0)
                {
                    input.frames.left_root.pop_back();
                }
                else if (failure == 1)
                {
                    input.frames.right_root[1] += 0.1;
                }
                else
                {
                    input.settings.max_iterations = 1;
                }
            }
            const Input saved(input);
            const Input* payload = test.grid.owner ? &input : nullptr;
            Result published;
            published.coefficients.assign(3, Complex(17.0, -4.0));
            published.report.iterations = 71;
            const Matrix candidate_before(published.coefficients);
            EXPECT_THROW(published = module_rt::actual_map_defect_packed_parallel(
                test.layout, 4, 2, local, payload), std::runtime_error);
            EXPECT_EQ(published.coefficients, candidate_before);
            EXPECT_EQ(published.report.iterations, 71);
            EXPECT_EQ(local, before);
            expect_unchanged(input, saved);
        }
    }
}

TEST(ActualMapDefectParallel, OneRankInvalidLayoutOrStorageIsCollective)
{
    PackedCase test(false);
    Input input = analytic_input();
    const Matrix q = initial_pair();
    const Matrix left_c = product(input.frames.left_inverse_root, q);
    Matrix local = test.local(left_c);
    const Matrix before(local);
    const Input* payload = test.grid.owner ? &input : nullptr;
    const int saved_context = test.layout.desc_wfc[1];
    if (test.grid.rank == 0)
    {
        test.layout.desc_wfc[1] = -1;
    }
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload),
                 std::invalid_argument);
    test.layout.desc_wfc[1] = saved_context;
    int count = 2;
    if (test.grid.rank == 0)
    {
        count = 1;
    }
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(test.layout, 4, count, local, payload),
                 std::invalid_argument);
    if (test.grid.owner)
    {
        local.clear();
    }
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload),
                 std::invalid_argument);
    local = before;
    const Input* wrong_owner = test.grid.owner ? nullptr : &input;
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, wrong_owner),
                 std::invalid_argument);
    EXPECT_EQ(local, before);
}

TEST(ActualMapDefectParallel, RejectsOversizedExtentBeforeAllocationOrRedistribution)
{
    PackedCase test(false);
    Input input = analytic_input();
    const Input* payload = test.grid.owner ? &input : nullptr;
    const Matrix unused;
    const int enormous = std::numeric_limits<int>::max();
    // Descriptor metadata only: no huge allocation or distribution is made.
    test.layout.desc_wfc[2] = enormous;
    test.layout.desc_wfc[3] = enormous;
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(
        test.layout, enormous, enormous, unused, payload), std::invalid_argument);
    test.layout.desc_wfc[3] = 2;
    EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(
        test.layout, enormous, 2, unused, payload), std::invalid_argument);
    if (test.grid.size > 1)
    {
        test.layout.desc_wfc[2] = 4;
        test.layout.desc_wfc[4] = enormous;
        test.layout.desc_wfc[5] = enormous;
        EXPECT_THROW(module_rt::actual_map_defect_packed_parallel(
            test.layout, 4, 2, unused, payload), std::invalid_argument);
    }
}

namespace
{
template <typename Report>
std::array<int, 14> complete_report_counts(const Report& report)
{
    return {{report.iterations, report.full_cn_factorizations, report.small_factorizations,
        report.root_cholesky_checks, report.map_evaluations, report.svd_factorizations,
        report.last_svd_rank, report.anderson_attempts, report.anderson_accepted,
        report.anderson_rejected, report.history_resets, report.damping_backtracks,
        report.fallback_steps, report.fresh_closure_failures}};
}

template <typename Report>
std::array<double, 3> complete_report_metrics(const Report& report)
{
    return {{report.closure_residual, report.endpoint_gram_error, report.max_cn_backward_error}};
}

void expect_complete_report(const module_rt::ActualMapDefectParallelReport& actual,
                             const module_rt::ActualMapDefectStep& expected)
{
    EXPECT_EQ(complete_report_counts(actual), complete_report_counts(expected));
    EXPECT_EQ(complete_report_metrics(actual), complete_report_metrics(expected));
}

Input constant_report_input(const bool high_gap)
{
    Input input;
    const double hartree_ev = 2.0 * ModuleBase::Ry_to_eV;
    std::array<double, 4> energies{{0.0, 0.4, 1.1, 2.0}};
    input.timestep_ha = 0.25;
    if (high_gap)
    {
        energies[0] = -64.02772058 / hartree_ev;
        energies[1] = 0.51428760 / hartree_ev;
        input.timestep_ha = 0.04 / ModuleBase::AU_to_FS;
    }
    Matrix identity(16);
    input.coefficient_generator = Matrix(16);
    input.physical_defect = Matrix(16);
    for (int i = 0; i < 4; ++i)
    {
        identity[5 * i] = 1.0;
        input.coefficient_generator[5 * i] = Complex(0.0, -energies[i]);
        const double kappa = energies[i] * energies[i] * energies[i] / 12.0;
        input.physical_defect[5 * i] = Complex(0.0, kappa);
    }
    input.frames.left_root = identity;
    input.frames.left_inverse_root = identity;
    input.frames.stage_root = identity;
    input.frames.stage_inverse_root = identity;
    input.frames.right_root = identity;
    input.frames.right_inverse_root = identity;
    input.settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
    return input;
}

class OneOccupiedReportCase
{
  public:
    OneOccupiedReportCase() : grid(false)
    {
        layout.set(4, 4, 1, grid.context);
        rhs.set(4, 1, 1, grid.context);
        layout.nbands = 1;
        layout.ncol_bands = rhs.ncol;
        layout.nrow_bands = rhs.nrow;
        layout.nloc_wfc = rhs.nloc;
        const int leading = std::max(1, rhs.nrow);
        layout.set_desc_wfc_Eij(4, 1, leading);
    }

    Matrix local(const Matrix& global) const
    {
        if (rhs.nrow == 0 || rhs.ncol == 0) { return {}; }
        Matrix result(static_cast<std::size_t>(layout.desc_wfc[8]) * rhs.ncol);
        for (int column = 0; column < rhs.ncol; ++column)
        {
            for (int row = 0; row < rhs.nrow; ++row)
            {
                const int global_row = rhs.local2global_row(row);
                result[row + layout.desc_wfc[8] * column] = global[global_row];
            }
        }
        return result;
    }

    void expect_local(const Matrix& actual, const Matrix& global) const
    {
        const Matrix expected = local(global);
        if (expected.empty())
        {
            EXPECT_FALSE(actual.empty());
            for (const auto& value : actual) { EXPECT_EQ(value, Complex(0.0, 0.0)); }
        }
        else
        {
            ASSERT_EQ(actual.size(), expected.size());
            for (std::size_t i = 0; i < expected.size(); ++i)
            {
                EXPECT_NEAR(std::abs(actual[i] - expected[i]), 0.0, 4e-13);
            }
        }
    }

    Grid grid;
    Parallel_Orbitals layout;
    Parallel_2D rhs;
};
}

TEST(ActualMapDefectParallel, AndersonTransmitsEveryReportFieldForBothBackendsAndGridShapes)
{
    const Matrix q = initial_pair();
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const bool row_grid : {false, true})
    {
        PackedCase test(row_grid);
        for (const auto solver : solvers)
        {
            for (const bool zero_defect : {false, true})
            {
                Input input = constant_report_input(false);
                input.settings.solver = solver;
                if (zero_defect) { input.physical_defect = Matrix(16); }
                // Identity frames give the direct kernel exactly the same Q
                // bits as the grid gather. This checks report transport, not
                // a second implementation of the physical-map oracle.
                const auto direct = module_rt::actual_map_defect_step(4, 2, q,
                    input.coefficient_generator, input.physical_defect, input.frames,
                    input.timestep_ha, input.settings);
                const Matrix local = test.local(q);
                const Matrix before(local);
                const Input* payload = test.grid.owner ? &input : nullptr;
                const auto parallel = module_rt::actual_map_defect_packed_parallel(test.layout, 4, 2, local, payload);
                test.expect_local(parallel.coefficients, direct.endpoint, 4e-13);
                expect_complete_report(parallel.report, direct);
                EXPECT_EQ(local, before);
                if (test.grid.size == 2) { EXPECT_EQ(test.grid.owner, test.grid.rank == 1); }
                if (zero_defect)
                {
                    EXPECT_EQ(parallel.report.map_evaluations, 0);
                    EXPECT_EQ(parallel.report.svd_factorizations, 0);
                }
                else { EXPECT_GT(parallel.report.svd_factorizations, 0); }
            }
        }
    }
}

TEST(ActualMapDefectParallel, AndersonCompleteReportReachesEmptySelectedShardsAtReversedRoot)
{
    OneOccupiedReportCase test;
    const double seed = 1e-4;
    const Matrix q{std::sqrt(1.0 - seed * seed), seed, 0.0, 0.0};
    const Matrix local = test.local(q);
    const Matrix before(local);
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        for (const bool zero_defect : {false, true})
        {
            Input input = constant_report_input(true);
            input.settings.solver = solver;
            if (zero_defect) { input.physical_defect = Matrix(16); }
            const auto direct = module_rt::actual_map_defect_step(4, 1, q,
                input.coefficient_generator, input.physical_defect, input.frames,
                input.timestep_ha, input.settings);
            const Input* payload = test.grid.owner ? &input : nullptr;
            const auto parallel = module_rt::actual_map_defect_packed_parallel(test.layout, 4, 1, local, payload);
            test.expect_local(parallel.coefficients, direct.endpoint);
            expect_complete_report(parallel.report, direct);
            EXPECT_EQ(local, before);
            if (test.grid.size == 2)
            {
                EXPECT_EQ(test.grid.owner, test.grid.rank == 1);
                EXPECT_EQ(local.empty(), !test.grid.owner);
            }
            if (!zero_defect) { EXPECT_GT(parallel.report.damping_backtracks, 0); }
        }
    }
}

TEST(ActualMapDefectParallel, AndersonFailurePreservesFullPublishedReportSentinel)
{
    OneOccupiedReportCase test;
    const double seed = 1e-4;
    const Matrix q{std::sqrt(1.0 - seed * seed), seed, 0.0, 0.0};
    const Matrix local = test.local(q);
    for (int scenario = 0; scenario < 4; ++scenario)
    {
        SCOPED_TRACE(scenario);
        const int failure = scenario / 2;
        Input input = constant_report_input(true);
        input.settings.solver = scenario % 2 == 0 ? module_rt::ActualMapDefectSolver::DenseReference
                                                : module_rt::ActualMapDefectSolver::LowRank;
        if (failure == 0) { input.settings.anderson.history_depth = 0; }
        else { input.settings.max_iterations = 1; }
        const Input* payload = test.grid.owner ? &input : nullptr;
        Result published;
        published.coefficients.assign(3, Complex(17.0, -4.0));
        published.report.iterations = 71;
        published.report.full_cn_factorizations = 72;
        published.report.small_factorizations = 73;
        published.report.root_cholesky_checks = 74;
        published.report.map_evaluations = 75;
        published.report.svd_factorizations = 76;
        published.report.last_svd_rank = 77;
        published.report.anderson_attempts = 78;
        published.report.anderson_accepted = 79;
        published.report.anderson_rejected = 80;
        published.report.history_resets = 81;
        published.report.damping_backtracks = 82;
        published.report.fallback_steps = 83;
        published.report.fresh_closure_failures = 84;
        published.report.closure_residual = 0.125;
        published.report.endpoint_gram_error = 0.25;
        published.report.max_cn_backward_error = 0.5;
        const auto before = published;
        EXPECT_THROW(published = module_rt::actual_map_defect_packed_parallel(
            test.layout, 4, 1, local, payload), std::runtime_error);
        EXPECT_EQ(published.coefficients, before.coefficients);
        EXPECT_EQ(complete_report_counts(published.report), complete_report_counts(before.report));
        EXPECT_EQ(complete_report_metrics(published.report), complete_report_metrics(before.report));
    }
}

namespace
{
using WorkReport = module_rt::ActualMapDefectParallelReport;
using WorkSummary = module_rt::ActualMapDefectWorkSummary;
using WorkCount = unsigned long long;
using SummaryCostMember = WorkCount WorkSummary::*;
using ReportIntegerMember = int WorkReport::*;

std::array<SummaryCostMember, 12> summary_cost_members()
{
    return {{&WorkSummary::full_cn_factorizations, &WorkSummary::small_factorizations,
        &WorkSummary::root_cholesky_checks, &WorkSummary::map_evaluations,
        &WorkSummary::svd_factorizations, &WorkSummary::anderson_attempts,
        &WorkSummary::anderson_accepted, &WorkSummary::anderson_rejected,
        &WorkSummary::history_resets, &WorkSummary::damping_backtracks,
        &WorkSummary::fallback_steps, &WorkSummary::fresh_closure_failures}};
}

std::array<ReportIntegerMember, 14> report_integer_members()
{
    return {{&WorkReport::iterations, &WorkReport::full_cn_factorizations, &WorkReport::small_factorizations,
        &WorkReport::root_cholesky_checks, &WorkReport::map_evaluations, &WorkReport::svd_factorizations,
        &WorkReport::last_svd_rank, &WorkReport::anderson_attempts, &WorkReport::anderson_accepted,
        &WorkReport::anderson_rejected, &WorkReport::history_resets, &WorkReport::damping_backtracks,
        &WorkReport::fallback_steps, &WorkReport::fresh_closure_failures}};
}

WorkReport first_work_report()
{
    WorkReport report;
    report.iterations = 5;
    report.full_cn_factorizations = 1;
    report.small_factorizations = 9;
    report.root_cholesky_checks = 3;
    report.map_evaluations = 9;
    report.svd_factorizations = 3;
    report.last_svd_rank = 2;
    report.anderson_attempts = 3;
    report.anderson_accepted = 2;
    report.anderson_rejected = 1;
    report.history_resets = 1;
    report.damping_backtracks = 1;
    report.fallback_steps = 2;
    report.fresh_closure_failures = 1;
    report.closure_residual = 1e-14;
    report.endpoint_gram_error = 3e-15;
    report.max_cn_backward_error = 5e-16;
    return report;
}

void expect_summary_same(const WorkSummary& actual, const WorkSummary& expected)
{
    EXPECT_EQ(actual.report_count, expected.report_count);
    EXPECT_EQ(actual.max_iterations, expected.max_iterations);
    const std::array<double WorkSummary::*, 3> metrics{{&WorkSummary::max_closure_residual,
        &WorkSummary::max_endpoint_gram_error, &WorkSummary::max_cn_backward_error}};
    for (const auto member : metrics)
    {
        if (std::isnan(expected.*member)) { EXPECT_TRUE(std::isnan(actual.*member)); }
        else { EXPECT_EQ(actual.*member, expected.*member); }
    }
    const auto costs = summary_cost_members();
    for (const auto member : costs) { EXPECT_EQ(actual.*member, expected.*member); }
    EXPECT_EQ(actual.max_correction_retries, expected.max_correction_retries);
}
}

TEST(ActualMapDefectParallel, SuccessfulPerKSummarySumsCostsAndMaxesMetricsWithoutGridMultiplicity)
{
    const WorkReport first = first_work_report();
    WorkReport second;
    second.iterations = 8;
    second.full_cn_factorizations = 14;
    second.small_factorizations = 0;
    second.root_cholesky_checks = 3;
    second.map_evaluations = 13;
    second.svd_factorizations = 5;
    second.last_svd_rank = 4;
    second.anderson_attempts = 5;
    second.anderson_accepted = 3;
    second.anderson_rejected = 2;
    second.history_resets = 2;
    second.damping_backtracks = 2;
    second.fallback_steps = 4;
    second.fresh_closure_failures = 1;
    second.correction_retries = 2;
    second.closure_residual = 7e-15;
    second.endpoint_gram_error = 9e-15;
    second.max_cn_backward_error = 4e-16;
    WorkSummary actual;
    module_rt::accumulate_actual_map_defect_report(actual, first);
    module_rt::accumulate_actual_map_defect_report(actual, second);
    WorkSummary expected;
    expected.report_count = 2;
    expected.max_iterations = 8;
    expected.max_closure_residual = 1e-14;
    expected.max_endpoint_gram_error = 9e-15;
    expected.max_cn_backward_error = 5e-16;
    expected.full_cn_factorizations = 15;
    expected.small_factorizations = 9;
    expected.root_cholesky_checks = 6;
    expected.map_evaluations = 22;
    expected.svd_factorizations = 8;
    expected.anderson_attempts = 8;
    expected.anderson_accepted = 5;
    expected.anderson_rejected = 3;
    expected.history_resets = 3;
    expected.damping_backtracks = 3;
    expected.fallback_steps = 6;
    expected.fresh_closure_failures = 2;
    expected.max_correction_retries = 2;
    // Every MPI rank performs the same two local accumulations. These exact
    // totals must be two reports, never two times the number of grid ranks.
    expect_summary_same(actual, expected);
}

TEST(ActualMapDefectParallel, PerKSummaryRejectsInvalidReportsAndMaximaTransactionally)
{
    const WorkReport valid = first_work_report();
    WorkSummary baseline;
    module_rt::accumulate_actual_map_defect_report(baseline, valid);
    const auto integers = report_integer_members();
    for (const auto member : integers)
    {
        WorkReport invalid = valid;
        invalid.*member = -1;
        auto actual = baseline;
        EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(actual, invalid), std::invalid_argument);
        expect_summary_same(actual, baseline);
    }
    for (int incomplete = 0; incomplete < 3; ++incomplete)
    {
        WorkReport invalid = valid;
        if (incomplete == 0) { invalid = WorkReport(); }
        if (incomplete == 1) { invalid.full_cn_factorizations = 0; }
        if (incomplete == 2) { invalid.root_cholesky_checks = 2; }
        auto actual = baseline;
        EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(actual, invalid), std::invalid_argument);
        expect_summary_same(actual, baseline);
    }
    const std::array<double, 3> bad_values{{-1.0, std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()}};
    const std::array<double WorkReport::*, 3> report_metrics{{&WorkReport::closure_residual,
        &WorkReport::endpoint_gram_error, &WorkReport::max_cn_backward_error}};
    const std::array<double WorkSummary::*, 3> summary_metrics{{&WorkSummary::max_closure_residual,
        &WorkSummary::max_endpoint_gram_error, &WorkSummary::max_cn_backward_error}};
    for (const double bad : bad_values)
    {
        for (const auto member : report_metrics)
        {
            WorkReport invalid = valid;
            invalid.*member = bad;
            auto actual = baseline;
            EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(actual, invalid), std::invalid_argument);
            expect_summary_same(actual, baseline);
        }
        for (const auto member : summary_metrics)
        {
            auto actual = baseline;
            actual.*member = bad;
            const auto before = actual;
            EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(actual, valid), std::invalid_argument);
            expect_summary_same(actual, before);
        }
    }
    auto invalid_iterations = baseline;
    invalid_iterations.max_iterations = -1;
    const auto before = invalid_iterations;
    EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(invalid_iterations, valid), std::invalid_argument);
    expect_summary_same(invalid_iterations, before);
    auto invalid_retries = baseline;
    invalid_retries.max_correction_retries = -1;
    const auto retries_before = invalid_retries;
    EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(invalid_retries, valid), std::invalid_argument);
    expect_summary_same(invalid_retries, retries_before);
}

TEST(ActualMapDefectParallel, PerKSummaryRejectsEveryUnsignedOverflowWithoutPartialUpdate)
{
    const WorkReport valid = first_work_report();
    WorkSummary baseline;
    module_rt::accumulate_actual_map_defect_report(baseline, valid);
    auto count_overflow = baseline;
    count_overflow.report_count = std::numeric_limits<WorkCount>::max();
    const auto count_before = count_overflow;
    EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(count_overflow, valid), std::overflow_error);
    expect_summary_same(count_overflow, count_before);
    const auto costs = summary_cost_members();
    for (const auto member : costs)
    {
        auto actual = baseline;
        actual.*member = std::numeric_limits<WorkCount>::max();
        const auto before = actual;
        EXPECT_THROW(module_rt::accumulate_actual_map_defect_report(actual, valid), std::overflow_error);
        expect_summary_same(actual, before);
    }
}

namespace
{
Matrix frozen_midpoint_parallel()
{
    // Full rank, deliberately non-I Gram and spread over both row fragments.
    return {0.6, Complex(0.1, 0.2), 0.3, Complex(-0.2, 0.1),
            Complex(0.1, -0.1), 0.8, Complex(0.2, 0.3), 0.4};
}

Matrix frozen_tangent_parallel(const Matrix& q)
{
    Matrix a(16);
    a[0] = Complex(0.0, 0.3);
    a[5] = Complex(0.0, -0.2);
    a[10] = Complex(0.0, 0.1);
    a[15] = Complex(0.0, -0.4);
    a[1] = Complex(0.17, -0.09);
    a[4] = -std::conj(a[1]);
    a[2] = Complex(0.2, 0.1);
    a[8] = -std::conj(a[2]);
    a[7] = Complex(-0.3, 0.08);
    a[13] = -std::conj(a[7]);
    return product(a, q);
}

void expect_frozen_report(const module_rt::GramTangentCayleyReport& actual,
                          const module_rt::GramTangentCayleyReport& expected)
{
    EXPECT_EQ(actual.gram_factorizations, expected.gram_factorizations);
    EXPECT_EQ(actual.small_factorizations, expected.small_factorizations);
    EXPECT_EQ(actual.dense_factorizations, expected.dense_factorizations);
    EXPECT_NEAR(actual.tangent_residual_absolute, expected.tangent_residual_absolute, 2e-14);
    EXPECT_NEAR(actual.tangent_residual, expected.tangent_residual, 2e-14);
    EXPECT_NEAR(actual.factor_action_residual_absolute, expected.factor_action_residual_absolute, 2e-14);
    EXPECT_NEAR(actual.factor_action_residual, expected.factor_action_residual, 2e-14);
    EXPECT_NEAR(actual.linear_residual_absolute, expected.linear_residual_absolute, 2e-14);
    EXPECT_NEAR(actual.linear_backward_error, expected.linear_backward_error, 2e-14);
    EXPECT_NEAR(actual.gram_change_absolute, expected.gram_change_absolute, 2e-14);
    EXPECT_NEAR(actual.gram_change, expected.gram_change, 2e-14);
    EXPECT_NEAR(actual.midpoint_gram_deviation, expected.midpoint_gram_deviation, 2e-14);
}
}

TEST(GramTangentCayleyParallel, FrozenMultiCallMatchesDenseInRowAndColumnLayouts)
{
    const Matrix q = frozen_midpoint_parallel();
    const Matrix v = frozen_tangent_parallel(q);
    const Matrix left = initial_pair();
    for (const bool rows : {true, false})
    {
        PackedCase test(rows);
        const Matrix lq = test.local(q);
        const Matrix lv = test.local(v);
        const Matrix ll = test.local(left);
        if (rows && test.grid.size == 2)
        {
            // Global Q^H V is skew, but its individual row fragments are not.
            double local_defect = 0.0;
            for (int a = 0; a < 2; ++a)
            {
                for (int b = 0; b < 2; ++b)
                {
                    Complex value = 0.0;
                    for (int r = 0; r < test.rhs.nrow; ++r)
                    {
                        const int ia = r + a * test.layout.desc_wfc[8];
                        const int ib = r + b * test.layout.desc_wfc[8];
                        value += std::conj(lq[ia]) * lv[ib] + std::conj(lv[ia]) * lq[ib];
                    }
                    local_defect += std::norm(value);
                }
            }
            EXPECT_GT(local_defect, 1e-6);
        }
        for (const auto solver : {module_rt::ActualMapDefectSolver::LowRank,
                                  module_rt::ActualMapDefectSolver::DenseReference})
        {
            module_rt::GramTangentCayleySettings settings;
            settings.solver = solver;
            for (int call = 0; call < 2; ++call)
            {
                const double h = call == 0 ? 0.4 : 2.7;
                const auto expected = module_rt::gram_tangent_cayley_step(4, 2, 2, left, q, v, h, settings);
                const auto actual = module_rt::gram_tangent_cayley_packed_parallel(
                    test.layout, 4, 2, ll, lq, lv, call, h, settings);
                test.expect_local(actual.endpoint, expected.endpoint, 3e-13);
                expect_frozen_report(actual.report, expected.report);
            }
        }
        EXPECT_EQ(lq, test.local(q));
        EXPECT_EQ(lv, test.local(v));
        EXPECT_EQ(ll, test.local(left));
    }
}

TEST(GramTangentCayleyParallel, RankLocalMetadataAndDataErrorsRejectThenRecover)
{
    for (const bool rows : {false, true})
    {
        PackedCase test(rows);
        const Matrix q = frozen_midpoint_parallel();
        const Matrix v = frozen_tangent_parallel(q);
        const Matrix left = initial_pair();
        const Matrix lq = test.local(q);
        const Matrix lv = test.local(v);
        const Matrix ll = test.local(left);
        for (int scenario = 0; scenario < 11; ++scenario)
        {
            SCOPED_TRACE(scenario);
            module_rt::GramTangentCayleySettings settings;
            Matrix bad_l(ll);
            Matrix bad_q(lq);
            Matrix bad_v(lv);
            double h = 0.4;
            int call = 3;
            const int descriptor = test.layout.desc_wfc[8];
            if (test.grid.rank == 0)
            {
                if (scenario == 0) { bad_l[0] = std::numeric_limits<double>::quiet_NaN(); }
                if (scenario == 1) { bad_q[0] = std::numeric_limits<double>::infinity(); }
                if (scenario == 2) { bad_v.clear(); }
                if (scenario == 3) { h = -0.4; }
                if (scenario == 4) { settings.linear_tolerance = 0.0; }
                if (scenario == 5) { call = -1; }
                if (scenario == 6) { test.layout.desc_wfc[8] = 0; }
                if (scenario == 7) { settings.solver = static_cast<module_rt::ActualMapDefectSolver>(9); }
                if (scenario == 8) { call = 4; }
                if (scenario == 9) { h = 0.5; }
                if (scenario == 10) { settings.factor_tolerance *= 2.0; }
            }
            // Mismatches require multiple ranks; single-rank valid variants
            // are not failures and are skipped in this rejection test.
            if (scenario >= 8 && test.grid.size == 1) { continue; }
            module_rt::GramTangentCayleyParallelResult published;
            published.endpoint.assign(1, Complex(42.0, -7.0));
            EXPECT_THROW(published = module_rt::gram_tangent_cayley_packed_parallel(
                test.layout, 4, 2, bad_l, bad_q, bad_v, call, h, settings), std::invalid_argument);
            EXPECT_EQ(published.endpoint, Matrix(1, Complex(42.0, -7.0)));
            test.layout.desc_wfc[8] = descriptor;
            module_rt::GramTangentCayleySettings valid;
            const auto recovered = module_rt::gram_tangent_cayley_packed_parallel(
                test.layout, 4, 2, ll, lq, lv, 3, 0.4, valid);
            const auto expected = module_rt::gram_tangent_cayley_step(4, 2, 2, left, q, v, 0.4, valid);
            test.expect_local(recovered.endpoint, expected.endpoint, 3e-13);
        }
    }
}

TEST(GramTangentCayleyParallel, GlobalTangentAndRankFailuresPropagateWithoutPublishing)
{
    for (const bool rows : {false, true})
    {
        PackedCase test(rows);
        const Matrix q = frozen_midpoint_parallel();
        const Matrix v = frozen_tangent_parallel(q);
        const Matrix left = initial_pair();
        const Matrix lq = test.local(q);
        const Matrix lv = test.local(v);
        const Matrix ll = test.local(left);
        module_rt::GramTangentCayleySettings settings;
        for (const bool singular : {false, true})
        {
            Matrix bad_q(lq);
            Matrix bad_v(lv);
            if (singular)
            {
                bad_q.assign(lq.size(), 0.0);
                bad_v.assign(lv.size(), 0.0);
            }
            else if (test.grid.rank == 0) { bad_v[0] += 0.1; }
            module_rt::GramTangentCayleyParallelResult published;
            published.endpoint.assign(1, Complex(42.0, -7.0));
            EXPECT_THROW(published = module_rt::gram_tangent_cayley_packed_parallel(
                test.layout, 4, 2, ll, bad_q, bad_v, 0, 0.4, settings), std::runtime_error);
            EXPECT_EQ(published.endpoint, Matrix(1, Complex(42.0, -7.0)));
            const auto recovered = module_rt::gram_tangent_cayley_packed_parallel(
                test.layout, 4, 2, ll, lq, lv, 0, 0.4, settings);
            const auto expected = module_rt::gram_tangent_cayley_step(4, 2, 2, left, q, v, 0.4, settings);
            test.expect_local(recovered.endpoint, expected.endpoint, 3e-13);
        }
    }
}

TEST(GramTangentCayleyParallel, EmptyRowAndColumnShardsKeepZeroVelocityIdentity)
{
    for (const bool rows : {false, true})
    {
        Grid grid(rows);
        Parallel_Orbitals layout;
        layout.set(1, 1, 1, grid.context);
        layout.nbands = 1;
        layout.ncol_bands = layout.ncol;
        layout.nrow_bands = layout.nrow;
        layout.nloc_wfc = layout.nloc;
        const int leading = std::max(1, layout.nrow);
        layout.set_desc_wfc_Eij(1, 1, leading);
        const bool active = layout.nrow > 0 && layout.ncol > 0;
        const Matrix left = active ? Matrix(1, Complex(0.8, 0.2)) : Matrix();
        const Matrix q = active ? Matrix(1, 0.6) : Matrix();
        const Matrix v = active ? Matrix(1, 0.0) : Matrix();
        module_rt::GramTangentCayleySettings settings;
        const auto actual = module_rt::gram_tangent_cayley_packed_parallel(
            layout, 1, 1, left, q, v, 0, 0.4, settings);
        ASSERT_EQ(actual.endpoint.size(), 1u);
        EXPECT_EQ(actual.endpoint[0], active ? Complex(0.8, 0.2) : Complex(0.0, 0.0));
        EXPECT_EQ(actual.report.gram_factorizations, 1);
        EXPECT_EQ(actual.report.small_factorizations, 0);
        EXPECT_EQ(actual.report.dense_factorizations, 0);
        EXPECT_NEAR(actual.report.midpoint_gram_deviation, 0.64, 2e-15);
    }
}

namespace
{
struct ReplicationCase
{
    std::array<int, 9> descriptor;
    Matrix local;
    Matrix dense;
};

ReplicationCase replication_case(const PackedCase& fixture, const int rows, const int columns,
                                 const bool shifted_source, const int row_block, const int column_block)
{
    int nr = 0;
    int nc = 0;
    int ir = 0;
    int ic = 0;
    Cblacs_gridinfo(fixture.layout.blacs_ctxt, &nr, &nc, &ir, &ic);
    const int source_row = shifted_source && nr > 1 ? 1 : 0;
    const int source_column = shifted_source && nc > 1 ? 1 : 0;
    const int local_rows = numroc_(&rows, &row_block, &ir, &source_row, &nr);
    const int local_columns = numroc_(&columns, &column_block, &ic, &source_column, &nc);
    const int leading = std::max(1, local_rows) + fixture.grid.rank % 2;
    ReplicationCase result;
    result.descriptor = {{1,fixture.layout.blacs_ctxt,rows,columns,row_block,column_block,source_row,source_column,leading}};
    result.dense.resize(static_cast<std::size_t>(rows) * columns);
    if (local_rows > 0 && local_columns > 0)
    {
        result.local.resize(static_cast<std::size_t>(leading) * local_columns);
    }
    for (int column = 0; column < columns; ++column)
    {
        for (int row = 0; row < rows; ++row)
        {
            const Complex value(row + 10.0*column + .25, .3*row - .7*column);
            result.dense[row + rows*column] = value;
            const int row_block_index = row / row_block;
            const int column_block_index = column / column_block;
            if ((row_block_index + source_row) % nr == ir && (column_block_index + source_column) % nc == ic)
            {
                const int local_row = (row_block_index / nr) * row_block + row % row_block;
                const int local_column = (column_block_index / nc) * column_block + column % column_block;
                result.local[local_row + leading*local_column] = value;
            }
        }
    }
    return result;
}
}

TEST(ReplicateRtMatrix, SquareRectangularAndEmptyShardsWithShiftedSources)
{
    for (const bool rows : {false,true})
    {
        PackedCase fixture(rows);
        for (const bool shifted : {false,true})
        {
            for (const auto dimensions : {std::array<int,4>{{4,4,1,1}},std::array<int,4>{{4,2,1,1}},
                                          std::array<int,4>{{1,3,1,1}},std::array<int,4>{{5,3,2,2}},
                                          std::array<int,4>{{5,4,2,3}}})
            {
                const auto input = replication_case(fixture,dimensions[0],dimensions[1],shifted,dimensions[2],dimensions[3]);
                const Matrix saved = input.local;
                const auto result = module_rt::replicate_rt_matrix(fixture.layout,dimensions[0],dimensions[1],
                    input.local,input.descriptor,17);
                EXPECT_EQ(result,input.dense);
                EXPECT_EQ(input.local,saved);
            }
        }
    }
}

TEST(ReplicateRtMatrix, LocalLeadingDimensionsAndUnusedPaddingAreNotGlobalMetadata)
{
    PackedCase fixture(true);
    auto input = replication_case(fixture,4,2,false,1,1);
    const int local_rows = fixture.layout.nrow;
    const int local_columns = fixture.rhs.ncol;
    for (int column = 0; column < local_columns; ++column)
    {
        for (int row = local_rows; row < input.descriptor[8]; ++row)
        {
            input.local[row + input.descriptor[8]*column] = std::numeric_limits<double>::quiet_NaN();
        }
    }
    const auto result = module_rt::replicate_rt_matrix(fixture.layout,4,2,input.local,input.descriptor,18);
    EXPECT_EQ(result,input.dense);
}

TEST(ReplicateRtMatrix, RankLocalErrorsAndIntegerOverflowRejectBeforeTransferThenRecover)
{
    PackedCase fixture(true);
    const auto valid = replication_case(fixture,4,2,false,1,1);
    const bool corrupt = fixture.grid.rank == 0;
    auto desc = valid.descriptor;
    if (corrupt) { desc[1] += 99; }
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,valid.local,desc,19),std::invalid_argument);
    desc = valid.descriptor;
    if (corrupt) { desc[8] = 0; }
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,valid.local,desc,19),std::invalid_argument);
    Matrix short_values = valid.local;
    if (corrupt) { short_values.clear(); }
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,short_values,valid.descriptor,19),std::invalid_argument);
    Matrix nonfinite = valid.local;
    if (corrupt) { nonfinite[0] = std::numeric_limits<double>::infinity(); }
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,nonfinite,valid.descriptor,19),std::invalid_argument);
    const int negative_tag = corrupt ? -1 : 19;
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,valid.local,valid.descriptor,negative_tag),std::invalid_argument);
    if (fixture.grid.size > 1)
    {
        const int changed_tag = corrupt ? 20 : 19;
        EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,4,2,valid.local,valid.descriptor,changed_tag),std::invalid_argument);
    }
    desc = valid.descriptor;
    const int huge = std::numeric_limits<int>::max();
    desc[2] = huge;
    EXPECT_THROW(module_rt::replicate_rt_matrix(fixture.layout,huge,2,valid.local,desc,19),std::invalid_argument);
    const auto recovered = module_rt::replicate_rt_matrix(fixture.layout,4,2,valid.local,valid.descriptor,19);
    EXPECT_EQ(recovered,valid.dense);
}
