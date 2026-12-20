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
#include <memory>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace
{
void check_metric_timing(const std::string& profile, bool compact)
{
    bool eigensystem = false;
    bool measured_svd = false;
    int measured_children = 0;
    std::istringstream rows(profile);
    std::string line;
    while (std::getline(rows, line))
    {
        const bool eigen = line.find("end\thamilt2rho\tpropagation.eigensystem\t") == 0;
        const bool parent = line.find("end\thamilt2rho\tpropagation.weighted_svd\t") == 0;
        const bool child = line.find("end\thamilt2rho\tpropagation.weighted_svd.") == 0;
        if (!eigen && !parent && !child) { continue; }
        std::istringstream fields(line);
        std::string value;
        for (int field = 0; field <= 12; ++field)
        {
            std::getline(fields, value, '\t');
        }
        const double duration = std::stod(value);
        if (eigen || !compact) { EXPECT_GT(duration, 0.0); }
        else { EXPECT_EQ(duration, 0.0); }
        eigensystem = eigensystem || eigen;
        measured_svd = measured_svd || parent;
        if (child) { ++measured_children; }
    }
    EXPECT_TRUE(eigensystem);
    EXPECT_TRUE(measured_svd);
    EXPECT_EQ(measured_children, 5);
}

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
        if (writer) { check_metric_timing(profile_output.str(), true); }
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

namespace
{
void check_workspace_reuse(const int requested_rows)
{
    using Complex = std::complex<double>;
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> mapping(size);
    for (int i = 0; i < size; ++i)
    {
        mapping[i] = size - 1 - i;
    }
    const int rows = requested_rows == 0 ? size : requested_rows;
    Cblacs_gridmap(&context, mapping.data(), rows, rows, size / rows);
    {
        const int basis = 3;
        const int bands = 4;
        std::unique_ptr<module_rt::OccupiedLowdinWorkspace> workspace;
        workspace.reset(new module_rt::OccupiedLowdinWorkspace);
        int weighted_successes = 0;
        for (const int block : {1, 4})
        {
            Parallel_Orbitals orbitals;
            orbitals.set(basis, basis, block, context);
            Parallel_2D wfc;
            wfc.set(basis, bands, block + 1, context);
            std::copy(wfc.desc, wfc.desc + 9, orbitals.desc_wfc);
            for (const int count : {2, 3, 2})
            {
                std::vector<int> selection = {3, 0};
                if (count == 3)
                {
                    selection.push_back(2);
                }
                std::size_t warmed_growths = 0;
                std::size_t warmed_eigen_queries = 0;
                std::size_t warmed_svd_queries = 0;
                bool warmed = false;
                for (int sample = 0; sample < 6; ++sample)
                {
                    SCOPED_TRACE("rows=" + std::to_string(rows) + " block=" + std::to_string(block)
                        + " count=" + std::to_string(count) + " sample=" + std::to_string(sample));
                    const double change = 0.01 * sample;
                    std::vector<Complex> dense_s = {
                        1.8 + change, Complex(0.1, -0.02), 0.03,
                        Complex(0.1, 0.02), 1.5, 0.04,
                        0.03, 0.04, 1.2 + change};
                    std::vector<Complex> dense_c = {
                        1.0, Complex(0.1, change), 0.02,
                        7.0, 8.0, 9.0,
                        0.1, 0.2, 1.0,
                        0.03, 0.9, Complex(0.2, -change)};
                    if (sample == 5)
                    {
                        // A diagonal positive control must succeed even on
                        // backends that reject some nontrivial matrices below.
                        dense_s = {1.8 + change, 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 1.2 + change};
                        dense_c = {1.0, 0.0, 0.0, 7.0, 8.0, 9.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0};
                    }
                    std::vector<double> weights(count, 1.0);
                    const std::vector<double> tails = {0.2, 1.0, 1e-30, 1e-300, 0.1, 0.3};
                    weights.back() = tails[sample];
                    std::vector<Complex> s(std::max<long>(1, orbitals.get_local_size()));
                    std::vector<Complex> input(std::max<long>(1, wfc.get_local_size()));
                    for (int col = 0; col < orbitals.ncol; ++col)
                    {
                        for (int row = 0; row < orbitals.nrow; ++row)
                        {
                            const int global = orbitals.local2global_col(col) * basis
                                               + orbitals.local2global_row(row);
                            s[col * orbitals.desc[8] + row] = dense_s[global];
                        }
                    }
                    for (int col = 0; col < wfc.ncol; ++col)
                    {
                        for (int row = 0; row < wfc.nrow; ++row)
                        {
                            const int global = wfc.local2global_col(col) * basis + wfc.local2global_row(row);
                            input[col * wfc.desc[8] + row] = dense_c[global];
                        }
                    }
                    auto cold = input;
                    auto reused = input;
                    auto expected = dense_c;
                    module_rt::occupied_orthonormalize(basis, bands, dense_s, selection, weights,
                                                       1e-12, true, nullptr, expected);
                    // The original four-rank weighted fixture can provoke
                    // INFO=N+1. Every valid case must now match the dense
                    // reference. The singular-input transaction is tested below.
                    ASSERT_NO_THROW(module_rt::occupied_orthonormalize_parallel(orbitals, basis, bands, s.data(), selection,
                        weights, 1e-12, true, nullptr, cold.data(), nullptr));
                    ASSERT_NO_THROW(module_rt::occupied_orthonormalize_parallel(orbitals, basis, bands, s.data(), selection,
                        weights, 1e-12, true, nullptr, reused.data(), nullptr, workspace.get()));
                    EXPECT_EQ(reused, cold);
                    for (int col = 0; col < wfc.ncol; ++col)
                    {
                        for (int row = 0; row < wfc.nrow; ++row)
                        {
                            const int global = wfc.local2global_col(col) * basis + wfc.local2global_row(row);
                            EXPECT_NEAR(std::abs(reused[col * wfc.desc[8] + row] - expected[global]), 0.0, 2e-13);
                        }
                    }
                    if (!warmed && weights.back() != 1.0)
                    {
                        warmed = true;
                        warmed_growths = workspace->buffer_growths();
                        warmed_eigen_queries = workspace->eigensystem_workspace_queries();
                        warmed_svd_queries = workspace->svd_workspace_queries();
                    }
                    if (weights.back() != 1.0)
                    {
                        ++weighted_successes;
                    }
                    if (warmed)
                    {
                        EXPECT_EQ(workspace->buffer_growths(), warmed_growths);
                        EXPECT_EQ(workspace->eigensystem_workspace_queries(), warmed_eigen_queries);
                        EXPECT_EQ(workspace->svd_workspace_queries(), warmed_svd_queries);
                    }
                    module_rt::OccupiedGramDiagnostics repaired;
                    auto diagnostic = reused;
                    module_rt::occupied_orthonormalize_parallel(orbitals, basis, bands, s.data(), selection,
                        weights, 1e-12, false, &repaired, diagnostic.data(), nullptr, workspace.get());
                    EXPECT_EQ(diagnostic, reused);
                    EXPECT_LT(repaired.frobenius_error, 3e-13);
                    EXPECT_LT(std::abs(repaired.electron_count_error), 3e-13);
                    if (warmed)
                    {
                        EXPECT_EQ(workspace->eigensystem_workspace_queries(), warmed_eigen_queries);
                        EXPECT_EQ(workspace->svd_workspace_queries(), warmed_svd_queries);
                    }
                    if (sample == 2)
                    {
                        auto failing = input;
                        EXPECT_THROW(module_rt::occupied_orthonormalize_parallel(orbitals, basis, bands,
                            s.data(), selection, weights, 1e6, true, nullptr, failing.data(), nullptr, workspace.get()),
                            std::runtime_error);
                        EXPECT_EQ(failing, input);
                    }
                    if (sample == 5)
                    {
                        // Only the non-world BLACS root loses its cache. Query
                        // agreement must still prevent divergent collectives.
                        if (rank == size - 1)
                        {
                            workspace.reset(new module_rt::OccupiedLowdinWorkspace);
                        }
                        reused = input;
                        module_rt::occupied_orthonormalize_parallel(orbitals, basis, bands, s.data(), selection,
                            weights, 1e-12, true, nullptr, reused.data(), nullptr, workspace.get());
                        EXPECT_EQ(reused, cold);
                    }
                }
            }
        }
        EXPECT_GT(weighted_successes, 0);
        if (rank == 0)
        {
            std::cout << "WORKSPACE_REUSE rows=" << rows << " weighted_successes=" << weighted_successes << '\n';
        }
    }
    Cblacs_gridexit(context);
}
}

// Exercise both sides of the small-metric boundary and a reordered grid.
// Selection order differs from file order and one native column stays idle.
namespace
{
void check_metric_layout(bool reverse)
{
    using Complex = std::complex<double>;
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> mapping(size);
    const int rows = size % 2 == 0 ? 2 : 1;
    const int cols = size / rows;
    for (int j = 0; j < size; ++j)
    {
        const int linear = (j % rows) * cols + j / rows;
        mapping[j] = reverse ? size - 1 - linear : linear;
    }
    Cblacs_gridmap(&context, mapping.data(), rows, rows, cols);
    for (const int count : {10, 33, 256, 257})
    {
        SCOPED_TRACE(count);
        const int n = count + 1;
        Parallel_Orbitals orbitals;
        orbitals.set(n, n, 4, context);
        std::copy(orbitals.desc, orbitals.desc + 9, orbitals.desc_wfc);
        std::vector<Complex> s(n * n);
        std::vector<Complex> c(n * n);
        std::vector<double> weights(count);
        std::vector<int> selected(count);
        for (int i = 0; i < n; ++i)
        {
            s[i * n + i] = 1.0 + 0.03 * i;
            c[i * n + i] = Complex(1.0, 0.002 * i);
            c[i * n + (i + 1) % n] = Complex(0.06, -0.01);
            if (i < count)
            {
                selected[i] = count - 1 - i;
                weights[i] = 1.0 / (1.0 + 0.04 * i);
            }
        }
        std::vector<Complex> local_s(std::max<long>(1, orbitals.get_local_size()));
        std::vector<Complex> local_c(local_s.size());
        for (int col = 0; col < orbitals.ncol; ++col)
        {
            for (int row = 0; row < orbitals.nrow; ++row)
            {
                const int global = orbitals.local2global_col(col) * n + orbitals.local2global_row(row);
                const int here = col * orbitals.desc[8] + row;
                local_s[here] = s[global];
                local_c[here] = c[global];
            }
        }
        module_rt::occupied_orthonormalize(n, n, s, selected, weights, 1e-12, true, nullptr, c);
        std::ostringstream timing_log;
        const bool writer = rank == 0;
        ModuleRT::SewingTiming timing(true, timing_log, orbitals, writer, "hamilt2rho", 1, 1);
        timing.phase("propagate_psi");
        module_rt::occupied_orthonormalize_parallel(orbitals, n, n, local_s.data(), selected,
                                                   weights, 1e-12, true, nullptr, local_c.data(), &timing);
        timing.finish();
        const bool compact = count <= 256 || (reverse && size > 1);
        if (writer) { check_metric_timing(timing_log.str(), compact); }
        double worst = 0.0;
        for (int col = 0; col < orbitals.ncol; ++col)
        {
            for (int row = 0; row < orbitals.nrow; ++row)
            {
                const int global = orbitals.local2global_col(col) * n + orbitals.local2global_row(row);
                const int here = col * orbitals.desc[8] + row;
                const double delta = std::abs(local_c[here] - c[global]);
                EXPECT_TRUE(std::isfinite(delta));
                worst = std::max(worst, delta);
            }
        }
        EXPECT_LT(worst, 2.e-13);
    }
    Cblacs_gridexit(context);
}

} // namespace

TEST(OccupiedLowdinParallel, WeightedMetricAcrossBlockBoundary)
{
    check_metric_layout(false);
    check_metric_layout(true);
}

TEST(OccupiedLowdinParallel, WorkspaceReuseReversedColumnGrid)
{
    check_workspace_reuse(1);
}

TEST(OccupiedLowdinParallel, WorkspaceReuseReversedRowGrid)
{
    check_workspace_reuse(0);
}

TEST(OccupiedLowdinParallel, WorkspaceReuseReversedSquareGrid)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    const int rows = static_cast<int>(std::sqrt(size));
    if (rows * rows != size)
    {
        GTEST_SKIP() << "Requires a square process count";
    }
    check_workspace_reuse(rows);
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
