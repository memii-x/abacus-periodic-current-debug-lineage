#include "source_lcao/module_rt/selected_band_transfer.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_global.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <complex>
#include <vector>

namespace
{
using Complex = std::complex<double>;

Complex original_value(const int row, const int col)
{
    return Complex(100 * col + row, -col);
}

void check_transfer(const int requested_rows, const int full_block, const int packed_block,
                     const std::vector<int>& selected, const std::size_t expected_calls)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> mapping(size);
    for (int index = 0; index < size; ++index)
    {
        mapping[index] = size - index - 1;
    }
    const int rows = requested_rows == 0 ? size : requested_rows;
    const int cols = size / rows;
    Cblacs_gridmap(&context, mapping.data(), rows, rows, cols);
    {
        const int basis = 3;
        const int bands = 7;
        const int count = static_cast<int>(selected.size());
        Parallel_2D full;
        Parallel_2D packed;
        full.set(basis, bands, full_block, context);
        packed.set(basis, count, packed_block, context);
        // Different padding must not change row/column ownership or be copied.
        full.desc[8] += 2;
        packed.desc[8] += 1;
        const int full_cols = std::max(1, full.ncol);
        const int packed_cols = std::max(1, packed.ncol);
        const int full_size = full.desc[8] * full_cols;
        const int packed_size = packed.desc[8] * packed_cols;
        const Complex guard(-999.0, 12.0);
        std::vector<Complex> coefficients(full_size, guard);
        std::vector<Complex> compact(packed_size, guard);
        for (int col = 0; col < full.ncol; ++col)
        {
            for (int row = 0; row < full.nrow; ++row)
            {
                const int global_row = full.local2global_row(row);
                const int global_col = full.local2global_col(col);
                coefficients[col * full.desc[8] + row] = original_value(global_row, global_col);
            }
        }
        const auto before = coefficients;
        const auto pack_calls = module_rt::transfer_selected_band_columns(
            basis, selected, coefficients.data(), full.desc, compact.data(), packed.desc, true);
        EXPECT_EQ(pack_calls, expected_calls);
        EXPECT_EQ(coefficients, before);
        for (int col = 0; col < packed.ncol; ++col)
        {
            const int global_col = packed.local2global_col(col);
            for (int row = 0; row < packed.nrow; ++row)
            {
                const int global_row = packed.local2global_row(row);
                EXPECT_EQ(compact[col * packed.desc[8] + row],
                          original_value(global_row, selected[global_col]));
                compact[col * packed.desc[8] + row] += Complex(1.0, 0.5);
            }
            for (int row = packed.nrow; row < packed.desc[8]; ++row)
            {
                EXPECT_EQ(compact[col * packed.desc[8] + row], guard);
            }
        }
        const auto unpack_calls = module_rt::transfer_selected_band_columns(
            basis, selected, coefficients.data(), full.desc, compact.data(), packed.desc, false);
        EXPECT_EQ(unpack_calls, expected_calls);
        for (int col = 0; col < full.ncol; ++col)
        {
            const int global_col = full.local2global_col(col);
            const bool chosen = std::find(selected.begin(), selected.end(), global_col) != selected.end();
            for (int row = 0; row < full.nrow; ++row)
            {
                const int offset = col * full.desc[8] + row;
                Complex expected = before[offset];
                if (chosen)
                {
                    expected += Complex(1.0, 0.5);
                }
                EXPECT_EQ(coefficients[offset], expected);
            }
            for (int row = full.nrow; row < full.desc[8]; ++row)
            {
                EXPECT_EQ(coefficients[col * full.desc[8] + row], guard);
            }
        }
    }
    Cblacs_gridexit(context);
}
}

TEST(SelectedBandTransfer, LeadingColumnsNeedNoRedistributionOnReversedGrids)
{
    for (const int rows : {0, 1})
    {
        check_transfer(rows, 1, 1, {0, 1}, 0);
        check_transfer(rows, 3, 3, {0, 1}, 0);
        check_transfer(rows, 1, 1, {0, 1, 2, 3, 4, 5, 6}, 0);
    }
}

TEST(SelectedBandTransfer, OffsetAndNoncontiguousSelectionsUseContiguousRuns)
{
    for (const int rows : {0, 1})
    {
        check_transfer(rows, 1, 1, {2, 3, 4}, 1);
        check_transfer(rows, 1, 1, {0, 1, 4, 5}, 2);
        check_transfer(rows, 1, 1, {5, 2, 3, 0}, 3);
        check_transfer(rows, 3, 3, {0, 1, 4, 5}, 2);
        check_transfer(rows, 1, 3, {0, 1}, 1);
    }
}

TEST(SelectedBandTransfer, SquareGridDoesNotAssumeWorldRankOrder)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size != 4)
    {
        GTEST_SKIP() << "Requires four MPI ranks";
    }
    check_transfer(2, 1, 1, {0, 1}, 0);
    check_transfer(2, 1, 1, {1, 2, 5}, 2);
}

TEST(SelectedBandTransfer, CompactDensityPreservesFirstIndexConjugation)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    {
        const int n = std::max(8, size);
        Parallel_2D basis;
        basis.set(n, n, 1, context);
        std::vector<Complex> c(basis.nloc);
        std::vector<Complex> dm(basis.nloc);
        std::vector<Complex> work;
        std::vector<double> f(n, 0.0);
        for (int j = 0; j < basis.ncol; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                c[i + j * n] = original_value(i, basis.local2global_col(j));
            }
        }
        for (int width : {3, 1, 0})
        {
            f[0] = width ? 0.5 : 0.0;
            f[2] = width == 3 ? 0.125 : 0.0;
            module_rt::occupied_span_density(basis, basis.desc, f.data(), c.data(), dm.data(), work);
            for (int j = 0; j < basis.ncol; ++j)
            {
                const int col = basis.local2global_col(j);
                for (int i = 0; i < n; ++i)
                {
                    Complex expected(0);
                    for (int b = 0; b < n; ++b)
                    {
                        expected += f[b] * std::conj(original_value(i, b)) * original_value(col, b);
                    }
                    EXPECT_NEAR(std::abs(dm[i + j * n] - expected), 0.0, 1e-12);
                }
            }
        }
    }
    Cblacs_gridexit(context);
}

int main(int argc, char** argv)
{
    int size = 0;
    int threads = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
