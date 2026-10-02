#include "source_lcao/module_rt/occupied_lowdin_parallel.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace
{
void check_grid(const bool distribute_rows)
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
    const int grid_rows = distribute_rows ? size : 1;
    const int grid_cols = distribute_rows ? 1 : size;
    Cblacs_gridmap(&context, map.data(), grid_rows, grid_rows, grid_cols);
    {
        Parallel_Orbitals orbitals;
        orbitals.set(2, 2, 1, context);
        Parallel_2D wfc_layout;
        wfc_layout.set(2, 3, 1, context);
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
    }
    Cblacs_gridexit(context);
}
}

TEST(OccupiedLowdinParallel, ReversedColumnGridAndTransactionalSelection)
{
    check_grid(false);
}

TEST(OccupiedLowdinParallel, ReversedRowGridAndTransactionalSelection)
{
    check_grid(true);
}
