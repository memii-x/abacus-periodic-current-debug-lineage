#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace
{
using Complex = std::complex<double>;

class MatrixHamiltonian : public hamilt::Hamilt<Complex>
{
  public:
    MatrixHamiltonian(const Parallel_Orbitals& layout, std::vector<Complex>& h, std::vector<Complex>& s)
        : layout_(layout), h_(h), s_(s)
    {
    }
    void matrix(hamilt::MatrixBlock<Complex>& h, hamilt::MatrixBlock<Complex>& s) override
    {
        h.p = h_.data();
        s.p = s_.data();
        h.desc = s.desc = layout_.desc;
        h.row = s.row = layout_.nrow;
        h.col = s.col = layout_.ncol;
    }

  private:
    const Parallel_Orbitals& layout_;
    std::vector<Complex>& h_;
    std::vector<Complex>& s_;
};

void check_selected_propagation(const bool distribute_rows)
{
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
    const int rows = distribute_rows ? size : 1;
    Cblacs_gridmap(&context, map.data(), rows, rows, distribute_rows ? 1 : size);
    {
        // Every rank owns basis-matrix entries, while the two occupied RHS
        // columns leave some ranks empty on a four-column grid.
        const int basis = std::max(4, size);
        const int bands = 3;
        Parallel_Orbitals layout;
        layout.set(basis, basis, 1, context);
        Parallel_2D wfc;
        wfc.set(basis, bands, 1, context);
        layout.nbands = bands;
        layout.ncol_bands = wfc.ncol;
        layout.nrow_bands = layout.nrow;
        layout.nloc_wfc = wfc.get_local_size();
        layout.nloc_Eij = layout.nloc;
        layout.set_desc_wfc_Eij(basis, bands, std::max(1, layout.nrow));
        std::vector<Complex> dense_s(basis * basis, 0.0);
        for (int i = 0; i < basis; ++i)
        {
            dense_s[i * basis + i] = 1.5 + 0.1 * i;
        }
        dense_s[1] = Complex(0.2, -0.1);
        dense_s[basis] = std::conj(dense_s[1]);
        std::vector<Complex> dense_c(basis * bands, 0.0);
        dense_c[0] = Complex(1.1, 0.1);
        dense_c[1] = Complex(0.1, 0.2);
        dense_c[2 * basis] = Complex(0.2, -0.1);
        dense_c[2 * basis + 1] = Complex(0.9, 0.1);
        for (int i = 0; i < basis; ++i)
        {
            dense_c[basis + i] = Complex(7.0 + i, 2.0);
        }
        std::vector<Complex> s(std::max<long>(1, layout.nloc));
        std::vector<Complex> h(std::max<long>(1, layout.nloc), 0.0);
        for (int col = 0; col < layout.ncol; ++col)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                s[col * layout.nrow + row] = dense_s[layout.local2global_col(col) * basis
                                                       + layout.local2global_row(row)];
            }
        }
        std::vector<Complex> c(std::max(1, static_cast<int>(layout.nloc_wfc)));
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                c[col * wfc.nrow + row] = dense_c[wfc.local2global_col(col) * basis + wfc.local2global_row(row)];
            }
        }
        auto previous = c;
        auto old_s = s;
        for (auto& entry : old_s)
        {
            entry *= 2.0;
        }
        MatrixHamiltonian hamilt(layout, h, s);
        std::ofstream log;
        double energies[] = {7.0, 8.0, 9.0};
        const std::vector<int> selected = {2, 0};
        auto expected = dense_c;
        module_rt::occupied_lowdin(basis, bands, dense_s, selected, 1e-12, expected);
        // H=0 makes propagation the identity at any dt, independently of
        // global parameter state. The distinct old S checks the metric stage.
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                              h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected);
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const int global_col = wfc.local2global_col(col);
                const int global_row = wfc.local2global_row(row);
                EXPECT_NEAR(std::abs(c[col * wfc.nrow + row] - expected[global_col * basis + global_row]), 0.0, 5e-13);
                if (global_col == 1)
                {
                    EXPECT_EQ(c[col * wfc.nrow + row], previous[col * wfc.nrow + row]);
                }
            }
        }
        EXPECT_DOUBLE_EQ(energies[0], 0.0);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        EXPECT_DOUBLE_EQ(energies[2], 0.0);
        const auto after = c;
        EXPECT_EQ(previous.size(), c.size());
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                EXPECT_EQ(previous[col * wfc.nrow + row],
                          dense_c[wfc.local2global_col(col) * basis + wfc.local2global_row(row)]);
            }
        }
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                              h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, {});
        EXPECT_EQ(c, after);
        const std::vector<int> duplicate = {0, 0};
        EXPECT_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                                           h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, duplicate),
                     std::invalid_argument);
        EXPECT_EQ(c, after);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        for (int col = 0; col < wfc.ncol; ++col)
        {
            if (wfc.local2global_col(col) == 2)
            {
                for (int row = 0; row < wfc.nrow; ++row)
                {
                    previous[col * wfc.nrow + row] = dense_c[wfc.local2global_row(row)];
                }
            }
        }
        EXPECT_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                                           h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected),
                     std::runtime_error);
        EXPECT_EQ(c, after);
        EXPECT_DOUBLE_EQ(energies[0], 0.0);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        EXPECT_DOUBLE_EQ(energies[2], 0.0);
    }
    Cblacs_gridexit(context);
}
}

TEST(EvolveSelected, ReversedColumnGridWithEmptyLocalRhs)
{
    check_selected_propagation(false);
}

TEST(EvolveSelected, ReversedRowGridWithNonPrefixSelection)
{
    check_selected_propagation(true);
}

TEST(EvolveSelected, TensorLapackPreservesExcludedColumnsAndEnergies)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size != 1)
    {
        GTEST_SKIP() << "This test exercises the dense single-root tensor path";
    }
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, 1);
    {
        Parallel_Orbitals layout;
        layout.set(4, 4, 1, context);
        layout.nbands = layout.ncol_bands = 3;
        layout.nrow_bands = 4;
        layout.nloc_wfc = 12;
        layout.nloc_Eij = 16;
        layout.set_desc_wfc_Eij(4, 3, 4);
        std::vector<Complex> s(16, 0.0), h(16, 0.0);
        for (int i = 0; i < 4; ++i)
        {
            s[5 * i] = 1.5 + i * 0.1;
        }
        s[1] = Complex(0.2, -0.1);
        s[4] = std::conj(s[1]);
        const std::vector<Complex> initial = {1.1, Complex(0.1, 0.2), 0.0, 0.0,
                                               7.0, 8.0, 9.0, 10.0,
                                               Complex(0.2, -0.1), 0.9, 0.0, 0.0};
        auto expected = initial;
        const std::vector<int> selected = {2, 0};
        module_rt::occupied_lowdin(4, 3, s, selected, 1e-12, expected);
        ct::Tensor current(ct::DataType::DT_COMPLEX_DOUBLE, ct::TensorShape({3, 4}));
        ct::Tensor previous(ct::DataType::DT_COMPLEX_DOUBLE, ct::TensorShape({3, 4}));
        ct::Tensor old_h(ct::DataType::DT_COMPLEX_DOUBLE, ct::TensorShape({16}));
        ct::Tensor old_s(ct::DataType::DT_COMPLEX_DOUBLE, ct::TensorShape({16}));
        ct::Tensor energies(ct::DataType::DT_DOUBLE, ct::TensorShape({3}));
        std::copy(initial.begin(), initial.end(), current.data<Complex>());
        std::copy(initial.begin(), initial.end(), previous.data<Complex>());
        std::copy(h.begin(), h.end(), old_h.data<Complex>());
        std::transform(s.begin(), s.end(), old_s.data<Complex>(), [](Complex x) { return 2.0 * x; });
        energies.data<double>()[0] = 7.0;
        energies.data<double>()[1] = 8.0;
        energies.data<double>()[2] = 9.0;
        MatrixHamiltonian hamilt(layout, h, s);
        std::ofstream log;
        CublasMpResources resources;
        module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected);
        for (int i = 0; i < 12; ++i)
        {
            EXPECT_NEAR(std::abs(current.data<Complex>()[i] - expected[i]), 0.0, 5e-13);
            EXPECT_EQ(previous.data<Complex>()[i], initial[i]);
            if (i >= 4 && i < 8)
            {
                EXPECT_EQ(current.data<Complex>()[i], initial[i]);
            }
        }
        EXPECT_DOUBLE_EQ(energies.data<double>()[0], 0.0);
        EXPECT_DOUBLE_EQ(energies.data<double>()[1], 8.0);
        EXPECT_DOUBLE_EQ(energies.data<double>()[2], 0.0);
        const std::vector<Complex> after(current.data<Complex>(), current.data<Complex>() + 12);
        module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, {});
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        std::copy(initial.begin(), initial.begin() + 4, previous.data<Complex>() + 8);
        EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected),
            std::runtime_error);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        EXPECT_DOUBLE_EQ(energies.data<double>()[0], 0.0);
        EXPECT_DOUBLE_EQ(energies.data<double>()[1], 8.0);
        EXPECT_DOUBLE_EQ(energies.data<double>()[2], 0.0);
        const std::vector<int> invalid = {3};
        EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, invalid),
            std::invalid_argument);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
    }
    Cblacs_gridexit(context);
}
