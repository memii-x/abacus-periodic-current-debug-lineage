#include "source_lcao/module_rt/occupied_lowdin_parallel.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_lcao/module_rt/sewing_timing.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace
{
void check_grid(const int requested_rows, const int block_size)
{
    using Complex = std::complex<double>;
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> map(size);
    for (int i = 0; i < size; ++i)
    {
        map[i] = size - 1 - i;
    }
    // BLACS (0,0) is the last world rank, not the usual world root.
    const int grid_rows = requested_rows == 0 ? size : requested_rows;
    const int grid_cols = size / grid_rows;
    Cblacs_gridmap(&context, map.data(), grid_rows, grid_rows, grid_cols);
    {
        Parallel_Orbitals orbitals;
        orbitals.set(2, 2, block_size, context);
        Parallel_2D wfc_layout;
        wfc_layout.set(2, 3, block_size, context);
        std::copy(wfc_layout.desc, wfc_layout.desc + 9, orbitals.desc_wfc);
        const std::vector<Complex> dense_s = {2.0, Complex(0.2, -0.1), Complex(0.2, 0.1), 1.5};
        const std::vector<Complex> dense_c = {Complex(1.1, 0.1), Complex(0.1, 0.2),
                                             Complex(7.0, 2.0), Complex(9.0, 1.0),
                                             Complex(0.2, -0.1), Complex(0.9, 0.1)};
        std::vector<Complex> s(std::max<std::size_t>(1, orbitals.get_local_size()));
        std::vector<Complex> c(std::max<std::size_t>(1, wfc_layout.get_local_size()));
        for (int col = 0; col < orbitals.ncol; ++col)
        {
            for (int row = 0; row < orbitals.nrow; ++row)
            {
                const int global_col = orbitals.local2global_col(col);
                const int global_row = orbitals.local2global_row(row);
                s[col * orbitals.nrow + row] = dense_s[global_col * 2 + global_row];
            }
        }
        for (int col = 0; col < wfc_layout.ncol; ++col)
        {
            for (int row = 0; row < wfc_layout.nrow; ++row)
            {
                const int global_col = wfc_layout.local2global_col(col);
                const int global_row = wfc_layout.local2global_row(row);
                c[col * wfc_layout.nrow + row] = dense_c[global_col * 2 + global_row];
            }
        }
        const std::vector<int> selection = {2, 0};
        auto expected = dense_c;
        module_rt::occupied_lowdin(2, 3, dense_s, selection, 1e-12, expected);
        module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), selection, 1e-12, c.data());
        for (int col = 0; col < wfc_layout.ncol; ++col)
        {
            for (int row = 0; row < wfc_layout.nrow; ++row)
            {
                const int global_col = wfc_layout.local2global_col(col);
                const int global_row = wfc_layout.local2global_row(row);
                const Complex value = c[col * wfc_layout.nrow + row];
                EXPECT_NEAR(std::abs(value - expected[global_col * 2 + global_row]), 0.0, 2e-14);
                if (global_col == 1)
                {
                    EXPECT_EQ(value, dense_c[global_col * 2 + global_row]);
                }
            }
        }
        const auto before_failure = c;
        // A high floor rejects the metric on the non-world root; all ranks
        // must receive failure before any selected column is written back.
        EXPECT_THROW(module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), selection, 2.0, c.data()),
                     std::runtime_error);
        EXPECT_EQ(c, before_failure);
        const std::vector<int> empty;
        module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), empty, 1e-12, c.data());
        EXPECT_EQ(c, before_failure);
        const std::vector<int> duplicate = {0, 0};
        EXPECT_THROW(module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), duplicate, 1e-12, c.data()),
                     std::invalid_argument);
        EXPECT_EQ(c, before_failure);
        auto weighted_expected = dense_c;
        const std::vector<double> weights = {1.0, 1e-6};
        module_rt::occupied_orthonormalize(2, 3, dense_s, selection, weights,
                                          1e-12, true, nullptr, weighted_expected);
        for (int col = 0; col < wfc_layout.ncol; ++col)
        {
            for (int row = 0; row < wfc_layout.nrow; ++row)
            {
                c[col * wfc_layout.nrow + row]
                    = dense_c[wfc_layout.local2global_col(col) * 2 + wfc_layout.local2global_row(row)];
            }
        }
        const auto before_skip = c;
        module_rt::OccupiedGramDiagnostics raw;
        module_rt::occupied_orthonormalize_parallel(orbitals, 2, 3, s.data(), selection,
                                                    weights, 1e-12, false, &raw, c.data());
        module_rt::OccupiedGramDiagnostics dense_raw;
        auto raw_expected = dense_c;
        module_rt::occupied_orthonormalize(2, 3, dense_s, selection, weights,
                                          1e-12, false, &dense_raw, raw_expected);
        EXPECT_EQ(c, before_skip);
        EXPECT_TRUE(raw.available);
        EXPECT_GT(raw.frobenius_error, 0.1);
        EXPECT_NEAR(raw.max_diagonal_error, dense_raw.max_diagonal_error, 2e-14);
        EXPECT_NEAR(raw.max_offdiagonal_error, dense_raw.max_offdiagonal_error, 2e-14);
        EXPECT_NEAR(raw.frobenius_error, dense_raw.frobenius_error, 2e-14);
        EXPECT_NEAR(raw.weighted_frobenius_error, dense_raw.weighted_frobenius_error, 2e-14);
        EXPECT_NEAR(raw.electron_count_error, dense_raw.electron_count_error, 2e-14);
        module_rt::occupied_orthonormalize_parallel(orbitals, 2, 3, s.data(), selection,
                                                    weights, 1e-12, true, nullptr, c.data());
        for (int col = 0; col < wfc_layout.ncol; ++col)
        {
            for (int row = 0; row < wfc_layout.nrow; ++row)
            {
                EXPECT_NEAR(std::abs(c[col * wfc_layout.nrow + row]
                                     - weighted_expected[wfc_layout.local2global_col(col) * 2
                                                         + wfc_layout.local2global_row(row)]), 0.0, 2e-14);
            }
        }
        const auto weighted_unprofiled = c;
        auto weighted_profiled = before_skip;
        std::ostringstream profile_output;
        const bool writer = rank == 0;
        ModuleRT::SewingTiming timing(true, profile_output, orbitals, writer, "hamilt2rho", 1, 1);
        timing.phase("propagate_psi");
        module_rt::occupied_orthonormalize_parallel(orbitals, 2, 3, s.data(), selection,
                                                    weights, 1e-12, true, nullptr,
                                                    weighted_profiled.data(), &timing);
        timing.finish();
        EXPECT_EQ(weighted_profiled, weighted_unprofiled);
        if (writer)
        {
            bool measured_svd = false;
            std::istringstream rows(profile_output.str());
            std::string line;
            while (std::getline(rows, line))
            {
                if (line.find("end\thamilt2rho\tpropagation.weighted_svd\t") != 0)
                {
                    continue;
                }
                std::istringstream fields(line);
                std::string value;
                for (int field = 0; field <= 12; ++field)
                {
                    std::getline(fields, value, '\t');
                }
                EXPECT_GT(std::stod(value), 0.0);
                measured_svd = true;
            }
            EXPECT_TRUE(measured_svd);
        }
        // An arbitrarily small positive tail stays in the weighted polar
        // problem. Compare the distributed SVD with the independent LAPACK path.
        for (const double tail : {1e-30, 1e-300})
        {
            const std::vector<double> tiny_weights = {1.0, tail};
            auto tiny_expected = dense_c;
            module_rt::occupied_orthonormalize(2, 3, dense_s, selection, tiny_weights,
                                              1e-12, true, nullptr, tiny_expected);
            c = before_skip;
            module_rt::occupied_orthonormalize_parallel(orbitals, 2, 3, s.data(), selection,
                                                        tiny_weights, 1e-12, true, nullptr, c.data());
            for (int col = 0; col < wfc_layout.ncol; ++col)
            {
                for (int row = 0; row < wfc_layout.nrow; ++row)
                {
                    const int global_col = wfc_layout.local2global_col(col);
                    const int global_row = wfc_layout.local2global_row(row);
                    EXPECT_NEAR(std::abs(c[col * wfc_layout.nrow + row]
                                         - tiny_expected[global_col * 2 + global_row]), 0.0, 2e-14);
                }
            }
        }
        c = before_skip;
        auto single_expected = dense_c;
        const std::vector<int> single = {2};
        module_rt::occupied_lowdin(2, 3, dense_s, single, 1e-12, single_expected);
        module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), single, 1e-12, c.data());
        for (int col = 0; col < wfc_layout.ncol; ++col)
        {
            for (int row = 0; row < wfc_layout.nrow; ++row)
            {
                const int global_col = wfc_layout.local2global_col(col);
                const int global_row = wfc_layout.local2global_row(row);
                EXPECT_NEAR(std::abs(c[col * wfc_layout.nrow + row]
                                     - single_expected[global_col * 2 + global_row]), 0.0, 2e-14);
            }
        }
        // Only the owner of one overlap entry sees NaN locally; every grid rank
        // must reject the resulting Gram before any wavefunction writeback.
        const auto before_nonfinite = c;
        if (orbitals.in_this_processor(0, 0))
        {
            const int local_row = orbitals.global2local_row(0);
            const int local_col = orbitals.global2local_col(0);
            s[local_col * orbitals.desc[8] + local_row] = std::numeric_limits<double>::quiet_NaN();
        }
        EXPECT_THROW(module_rt::occupied_lowdin_parallel(orbitals, 2, 3, s.data(), selection, 1e-12, c.data()),
                     std::runtime_error);
        EXPECT_EQ(c, before_nonfinite);
    }
    Cblacs_gridexit(context);
}
}

TEST(OccupiedLowdinParallel, ReversedColumnGridAndTransactionalSelection)
{
    check_grid(1, 1);
}

TEST(OccupiedLowdinParallel, ReversedRowGridAndTransactionalSelection)
{
    check_grid(0, 1);
}

TEST(OccupiedLowdinParallel, ReversedSquareGrid)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    const int rows = static_cast<int>(std::sqrt(size));
    if (rows * rows != size)
    {
        GTEST_SKIP() << "Requires a square process count";
    }
    check_grid(rows, 1);
}

TEST(OccupiedLowdinParallel, BlockLargerThanSelectedSet)
{
    check_grid(1, 3);
    check_grid(0, 3);
}

TEST(OccupiedLowdinParallel, AllSelectedWithDifferentCoefficientBlocking)
{
    using Complex = std::complex<double>;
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
    Cblacs_gridmap(&context, mapping.data(), 1, 1, size);
    {
        Parallel_Orbitals orbitals;
        orbitals.set(2, 2, 1, context);
        Parallel_2D wfc;
        wfc.set(2, 2, 3, context);
        std::copy(wfc.desc, wfc.desc + 9, orbitals.desc_wfc);
        const std::vector<Complex> dense_s = {2.0, 0.1, 0.1, 1.5};
        const std::vector<Complex> dense_c = {1.0, 0.2, 0.3, 0.9};
        std::vector<Complex> s(std::max<long>(1, orbitals.get_local_size()));
        std::vector<Complex> c(std::max<long>(1, wfc.get_local_size()));
        for (int col = 0; col < orbitals.ncol; ++col)
        {
            for (int row = 0; row < orbitals.nrow; ++row)
            {
                const int index = orbitals.local2global_col(col) * 2 + orbitals.local2global_row(row);
                s[col * orbitals.desc[8] + row] = dense_s[index];
            }
        }
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const int index = wfc.local2global_col(col) * 2 + wfc.local2global_row(row);
                c[col * wfc.desc[8] + row] = dense_c[index];
            }
        }
        const std::vector<int> selected = {0, 1};
        auto expected = dense_c;
        module_rt::occupied_lowdin(2, 2, dense_s, selected, 1e-12, expected);
        module_rt::occupied_lowdin_parallel(orbitals, 2, 2, s.data(), selected, 1e-12, c.data());
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const int index = wfc.local2global_col(col) * 2 + wfc.local2global_row(row);
                EXPECT_NEAR(std::abs(c[col * wfc.desc[8] + row] - expected[index]), 0.0, 2e-14);
            }
        }
    }
    Cblacs_gridexit(context);
}

// The shared historical test main omits MPI finalization. Use the normal
// guarded lifecycle so a passing multi-rank test also exits cleanly.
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
