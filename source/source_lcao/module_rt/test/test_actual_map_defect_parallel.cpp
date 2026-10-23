#include "../actual_map_defect_parallel.h"
#include "../occupied_lowdin.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>

#include <algorithm>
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
