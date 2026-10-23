#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_base/constants.h"
#include "source_io/module_parameter/parameter.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

// Parameter already grants this test accessor friendship. Restore the global
// timestep after each case, including assertion failures and exceptions.
class TestParameters
{
  public:
    TestParameters(Parameter& parameter, const double timestep) : parameter_(parameter)
    {
        previous_timestep_ = parameter_.input.td_dt;
        parameter_.input.td_dt = timestep;
    }
    ~TestParameters()
    {
        parameter_.input.td_dt = previous_timestep_;
    }

  private:
    Parameter& parameter_;
    double previous_timestep_ = 0.0;
};

namespace
{
using Complex = std::complex<double>;

std::vector<Complex> diagonal_normalized(const int basis, const std::vector<Complex>& s,
                                         const std::vector<Complex>& initial)
{
    auto result = initial;
    for (std::size_t col = 0; col < initial.size() / basis; ++col)
    {
        Complex norm = 0.0;
        for (int i = 0; i < basis; ++i)
        {
            for (int j = 0; j < basis; ++j)
            {
                norm += std::conj(initial[col * basis + i]) * s[j * basis + i] * initial[col * basis + j];
            }
        }
        for (int i = 0; i < basis; ++i)
        {
            result[col * basis + i] /= std::sqrt(norm.real());
        }
    }
    return result;
}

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

void check_selected_propagation(const bool distribute_rows, const bool use_endpoint)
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
        auto endpoint_dense_s = dense_s;
        auto endpoint_s = s;
        for (auto& entry : endpoint_dense_s) { entry *= 3.0; }
        for (auto& entry : endpoint_s) { entry *= 3.0; }
        auto endpoint_h = endpoint_s;
        for (auto& entry : endpoint_h) { entry *= 2.0; }
        module_rt::EndpointMatrices endpoint = {
            {endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        const auto* pair = use_endpoint ? &endpoint : nullptr;
        const double expected_energy = use_endpoint ? 2.0 : 0.0;
        module_rt::occupied_lowdin(basis, bands, use_endpoint ? endpoint_dense_s : dense_s, selected, 1e-12, expected);
        // H=0 makes propagation the identity at any dt, independently of
        // global parameter state. The distinct old S checks the metric stage.
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                              h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected, pair);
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
        EXPECT_NEAR(energies[0], expected_energy, 5e-13);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        EXPECT_NEAR(energies[2], expected_energy, 5e-13);
        // An intervening electronic step still propagates only the selected
        // columns, but leaves their raw Gram uncorrected when apply=false.
        auto skipped = previous;
        const std::vector<double> accepted_energies(energies, energies + bands);
        module_rt::OccupiedOrthSettings skipped_settings;
        skipped_settings.apply = false;
        skipped_settings.diagnostics = true;
        skipped_settings.electronic_step = 2;
        skipped_settings.scf_iteration = 3;
        skipped_settings.k_index = 4;
        skipped_settings.weights = {0.2, 1.0};
        std::ostringstream diagnostic_capture;
        skipped_settings.diagnostic_output = rank == 0 ? &diagnostic_capture : nullptr;
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, skipped.data(), previous.data(),
                              h.data(), old_s.data(), nullptr, false, energies, 3, log, 0,
                              true, selected, pair, skipped_settings);
        for (std::size_t i = 0; i < skipped.size(); ++i)
        {
            EXPECT_NEAR(std::abs(skipped[i] - previous[i]), 0.0, 5e-13);
        }
        if (rank == 0)
        {
            EXPECT_NE(diagnostic_capture.str().find("2\t3\t4\traw\t0\t2\t"), std::string::npos);
            EXPECT_EQ(diagnostic_capture.str().find("repaired"), std::string::npos);
        }
        std::copy(accepted_energies.begin(), accepted_energies.end(), energies);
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
                              h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, {}, pair);
        EXPECT_EQ(c, after);
        const std::vector<int> duplicate = {0, 0};
        EXPECT_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                                           h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, duplicate, pair),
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
                                           h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected, pair),
                     std::runtime_error);
        EXPECT_EQ(c, after);
        EXPECT_NEAR(energies[0], expected_energy, 5e-13);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        EXPECT_NEAR(energies[2], expected_energy, 5e-13);
        auto invalid_endpoint = endpoint;
        invalid_endpoint.s.p = nullptr;
        EXPECT_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                     h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected, &invalid_endpoint),
                     std::invalid_argument);
        EXPECT_EQ(c, after);
        auto invalid_midpoint = module_rt::MidpointMatrices{
            {endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        invalid_midpoint.s.p = nullptr;
        EXPECT_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                     h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, false, {}, nullptr,
                     module_rt::OccupiedOrthSettings{}, &invalid_midpoint),
                     std::invalid_argument);
        EXPECT_EQ(c, after);
        auto midpoint_current = after;
        auto midpoint_previous = after;
        auto midpoint_energies = std::vector<double>(energies, energies + bands);
        auto valid_midpoint = module_rt::MidpointMatrices{
            {endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        EXPECT_NO_THROW(module_rt::evolve_psi(bands, basis, &layout, &hamilt, midpoint_current.data(), midpoint_previous.data(),
                     h.data(), old_s.data(), nullptr, false, midpoint_energies.data(), 3, log, 0, true, selected, nullptr,
                     module_rt::OccupiedOrthSettings{}, &valid_midpoint));
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, midpoint_current.data(), midpoint_previous.data(),
                              h.data(), old_s.data(), nullptr, false, midpoint_energies.data(), 3, log, 0, false, {}, nullptr,
                              module_rt::OccupiedOrthSettings{}, &valid_midpoint);
        for (const auto& value : midpoint_current) { EXPECT_TRUE(std::isfinite(value.real()) && std::isfinite(value.imag())); }
        if (use_endpoint && size == 1)
        {
            previous = dense_c;
            const auto diagonal_expected = diagonal_normalized(basis, endpoint_dense_s, dense_c);
            module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, false, {}, pair);
            for (std::size_t i = 0; i < c.size(); ++i)
            {
                EXPECT_NEAR(std::abs(c[i] - diagonal_expected[i]), 0.0, 5e-13);
            }
            for (const auto energy : energies) { EXPECT_NEAR(energy, 2.0, 5e-13); }
        }
    }
    Cblacs_gridexit(context);
}

void check_selected_midpoint(const bool distribute_rows, const double coupling_scale)
{
    const double dt_fs = 0.02;
    TestParameters timestep(PARAM, dt_fs);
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
    const int columns = distribute_rows ? 1 : size;
    Cblacs_gridmap(&context, map.data(), rows, rows, columns);
    {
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
        const int leading = std::max(1, layout.nrow);
        layout.set_desc_wfc_Eij(basis, bands, leading);

        std::vector<double> metric(basis);
        for (int i = 0; i < basis; ++i)
        {
            metric[i] = 1.0 + 0.2 * i;
        }
        std::vector<Complex> dense_h(basis * basis, 0.0);
        dense_h[2] = coupling_scale * Complex(0.3, -0.1);
        dense_h[2 * basis] = std::conj(dense_h[2]);
        dense_h[basis + 3] = coupling_scale * Complex(-0.2, 0.15);
        dense_h[3 * basis + 1] = std::conj(dense_h[basis + 3]);
        std::vector<Complex> dense_c(basis * bands, 0.0);
        dense_c[1] = 1.0 / std::sqrt(metric[1]);
        dense_c[2 * basis] = 1.0 / std::sqrt(metric[0]);
        for (int i = 0; i < basis; ++i)
        {
            dense_c[basis + i] = Complex(7.0 + i, 2.0);
        }
        auto expected = dense_c;
        const double endpoint_scale = 1.7;
        const double cayley_factor = dt_fs / ModuleBase::AU_to_FS / 4.0;
        const std::vector<int> selected = {2, 0};
        // Independent analytic CN for two disjoint Hermitian two-level
        // blocks. H is in Ry, hence dt_au/4. A distinct endpoint S checks
        // that final normalization does not accidentally use the stage S.
        for (int occupied = 0; occupied < 2; ++occupied)
        {
            const int band = selected[occupied];
            const int empty = occupied + 2;
            const Complex g = dense_h[occupied * basis + empty]
                / std::sqrt(metric[occupied] * metric[empty]);
            const double squared = cayley_factor * cayley_factor * std::norm(g);
            const double denominator = 1.0 + squared;
            expected[band * basis + occupied] = (1.0 - squared) / denominator
                / std::sqrt(endpoint_scale * metric[occupied]);
            expected[band * basis + empty] = Complex(0.0, -2.0) * cayley_factor * g / denominator
                / std::sqrt(endpoint_scale * metric[empty]);
        }
        std::vector<Complex> h(layout.nloc, 0.0);
        std::vector<Complex> s(layout.nloc, 0.0);
        std::vector<Complex> old_h(layout.nloc, 0.0);
        std::vector<Complex> old_s(layout.nloc, 0.0);
        std::vector<Complex> midpoint_h(layout.nloc, 0.0);
        std::vector<Complex> midpoint_s(layout.nloc, 0.0);
        std::vector<Complex> endpoint_h(layout.nloc, 0.0);
        std::vector<Complex> endpoint_s(layout.nloc, 0.0);
        for (int col = 0; col < layout.ncol; ++col)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int local = col * layout.nrow + row;
                const int global_col = layout.local2global_col(col);
                const int global_row = layout.local2global_row(row);
                midpoint_h[local] = dense_h[global_col * basis + global_row];
                if (global_col == global_row)
                {
                    midpoint_s[local] = metric[global_row];
                    s[local] = 2.3 * metric[global_row];
                    old_s[local] = 3.1 * metric[global_row];
                    h[local] = 0.9 * metric[global_row];
                    old_h[local] = -0.4 * metric[global_row];
                    endpoint_s[local] = endpoint_scale * metric[global_row];
                    endpoint_h[local] = 2.0 * endpoint_s[local];
                }
            }
        }
        const std::size_t local_storage = std::max<std::size_t>(1, wfc.get_local_size());
        std::vector<Complex> current(local_storage);
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                current[col * wfc.nrow + row] = dense_c[wfc.local2global_col(col) * basis
                    + wfc.local2global_row(row)];
            }
        }
        auto previous = current;
        const auto before = previous;
        const std::vector<std::vector<Complex>> input_matrices = {
            h, s, old_h, old_s, midpoint_h, midpoint_s, endpoint_h, endpoint_s};
        MatrixHamiltonian hamilt(layout, h, s);
        module_rt::MidpointMatrices midpoint = {
            {midpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {midpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        module_rt::EndpointMatrices endpoint = {
            {endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        module_rt::OccupiedOrthSettings settings;
        settings.weights = {0.7, 0.7};
        double energies[] = {7.0, 8.0, 9.0};
        std::ofstream log;
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, current.data(), previous.data(),
            old_h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, selected, &endpoint,
            settings, &midpoint);
        for (int col = 0; col < wfc.ncol; ++col)
        {
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const int local = col * wfc.nrow + row;
                const int global_col = wfc.local2global_col(col);
                const int global_row = wfc.local2global_row(row);
                EXPECT_NEAR(std::abs(current[local] - expected[global_col * basis + global_row]), 0.0, 5e-13);
                if (global_col == 1) { EXPECT_EQ(current[local], before[local]); }
            }
        }
        EXPECT_EQ(previous, before);
        const std::vector<std::vector<Complex>> after_matrices = {
            h, s, old_h, old_s, midpoint_h, midpoint_s, endpoint_h, endpoint_s};
        EXPECT_EQ(after_matrices, input_matrices);
        EXPECT_NEAR(energies[0], 2.0, 5e-13);
        EXPECT_DOUBLE_EQ(energies[1], 8.0);
        EXPECT_NEAR(energies[2], 2.0, 5e-13);
        const auto accepted = current;
        const std::vector<double> accepted_energies(energies, energies + bands);
        const std::vector<int> empty_selection;
        module_rt::evolve_psi(bands, basis, &layout, &hamilt, current.data(), previous.data(),
            old_h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, true, empty_selection, &endpoint,
            settings, &midpoint);
        EXPECT_EQ(current, accepted);
        EXPECT_EQ(previous, before);
        const std::vector<double> empty_energies(energies, energies + bands);
        EXPECT_EQ(empty_energies, accepted_energies);
    }
    Cblacs_gridexit(context);
}
}

TEST(EvolveSelected, SuppliedMidpointOnReversedColumnGrid)
{
    check_selected_midpoint(false, 0.0);
    check_selected_midpoint(false, 1.0);
}

TEST(EvolveSelected, SuppliedMidpointOnReversedRowGrid)
{
    check_selected_midpoint(true, 0.0);
    check_selected_midpoint(true, 1.0);
}

TEST(EvolveSelected, ReversedColumnGridWithEmptyLocalRhs)
{
    check_selected_propagation(false, false);
}

TEST(EvolveSelected, ReversedRowGridWithNonPrefixSelection)
{
    check_selected_propagation(true, false);
}

TEST(EvolveSelected, EndpointMatricesOnReversedColumnGrid)
{
    check_selected_propagation(false, true);
}

TEST(EvolveSelected, EndpointMatricesOnReversedRowGrid)
{
    check_selected_propagation(true, true);
}

TEST(EvolveSelected, EmptyFullBasisBlockRejectedOnEveryRank)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    {
        Parallel_Orbitals layout;
        layout.set(1, 1, 1, context);
        if (size == 1)
        {
            EXPECT_NO_THROW(module_rt::validate_propagation_basis(layout));
        }
        else
        {
            EXPECT_THROW(module_rt::validate_propagation_basis(layout), std::invalid_argument);
            std::ofstream log;
            const std::vector<int> selection = {0};
            EXPECT_THROW(module_rt::evolve_psi(1, 1, &layout, nullptr, nullptr, nullptr,
                                               nullptr, nullptr, nullptr, false, nullptr,
                                               3, log, 0, true, selection, nullptr),
                         std::invalid_argument);
        }
    }
    Cblacs_gridexit(context);
}

TEST(EvolveSelected, OneRankInvalidEndpointRejectedCollectively)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    {
        const int basis = std::max(4, size);
        Parallel_Orbitals layout;
        layout.set(basis, basis, 1, context);
        std::vector<Complex> storage(layout.nloc, 1.0);
        module_rt::EndpointMatrices endpoint;
        endpoint.h = {storage.data(), static_cast<std::size_t>(layout.nrow),
                      static_cast<std::size_t>(layout.ncol), layout.desc};
        endpoint.s = endpoint.h;
        if (rank == 0)
        {
            endpoint.s.p = nullptr;
        }
        std::ofstream log;
        const std::vector<int> selection = {0};
        EXPECT_THROW(module_rt::evolve_psi(1, basis, &layout, nullptr, nullptr, nullptr,
                                           nullptr, nullptr, nullptr, false, nullptr,
                                           3, log, 0, true, selection, &endpoint),
                     std::invalid_argument);
        if (size > 1)
        {
            endpoint.s = endpoint.h;
            const module_rt::EndpointMatrices* local_endpoint = rank == 0 ? nullptr : &endpoint;
            EXPECT_THROW(module_rt::evolve_psi(1, basis, &layout, nullptr, nullptr, nullptr,
                                               nullptr, nullptr, nullptr, false, nullptr,
                                               3, log, 0, true, selection, local_endpoint),
                         std::invalid_argument);
        }
    }
    Cblacs_gridexit(context);
}

void check_tensor_endpoint(const bool use_endpoint)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    {
        Parallel_Orbitals layout;
        layout.set(4, 4, 1, context);
        Parallel_2D wfc;
        wfc.set(4, 3, 1, context);
        layout.nbands = 3;
        layout.ncol_bands = wfc.ncol;
        layout.nrow_bands = 4;
        layout.nloc_wfc = wfc.get_local_size();
        layout.nloc_Eij = layout.nloc;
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
        auto endpoint_s = s;
        for (auto& entry : endpoint_s) { entry *= 3.0; }
        auto endpoint_h = endpoint_s;
        for (auto& entry : endpoint_h) { entry *= 2.0; }
        std::vector<Complex> local_s(layout.nloc), local_h(layout.nloc);
        std::vector<Complex> local_endpoint_s(layout.nloc), local_endpoint_h(layout.nloc);
        for (int col = 0; col < layout.ncol; ++col)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int local = col * layout.nrow + row;
                const int global = layout.local2global_col(col) * 4 + layout.local2global_row(row);
                local_s[local] = s[global];
                local_h[local] = h[global];
                local_endpoint_s[local] = endpoint_s[global];
                local_endpoint_h[local] = endpoint_h[global];
            }
        }
        module_rt::EndpointMatrices endpoint = {
            {local_endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {local_endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        const auto* pair = use_endpoint ? &endpoint : nullptr;
        const double expected_energy = use_endpoint ? 2.0 : 0.0;
        module_rt::occupied_lowdin(4, 3, use_endpoint ? endpoint_s : s, selected, 1e-12, expected);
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
        MatrixHamiltonian hamilt(layout, local_h, local_s);
        std::ofstream log;
        CublasMpResources resources;
        module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected, pair);
        for (int i = 0; rank == 0 && i < 12; ++i)
        {
            EXPECT_NEAR(std::abs(current.data<Complex>()[i] - expected[i]), 0.0, 5e-13);
            EXPECT_EQ(previous.data<Complex>()[i], initial[i]);
            if (i >= 4 && i < 8)
            {
                EXPECT_EQ(current.data<Complex>()[i], initial[i]);
            }
        }
        if (rank == 0) EXPECT_NEAR(energies.data<double>()[0], expected_energy, 5e-13);
        EXPECT_DOUBLE_EQ(energies.data<double>()[1], 8.0);
        if (rank == 0) EXPECT_NEAR(energies.data<double>()[2], expected_energy, 5e-13);
        ct::Tensor skipped(ct::DataType::DT_COMPLEX_DOUBLE, ct::TensorShape({3, 4}));
        std::copy(initial.begin(), initial.end(), skipped.data<Complex>());
        module_rt::OccupiedOrthSettings skipped_settings;
        skipped_settings.apply = false;
        skipped_settings.diagnostics = true;
        skipped_settings.electronic_step = 2;
        skipped_settings.scf_iteration = 3;
        skipped_settings.k_index = 4;
        skipped_settings.weights = {0.2, 1.0};
        std::ostringstream diagnostic_capture;
        skipped_settings.diagnostic_output = rank == 0 ? &diagnostic_capture : nullptr;
        module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            skipped, previous, old_h, old_s, energies, 0, log, 0, true, resources,
            true, selected, pair, skipped_settings);
        for (int i = 0; rank == 0 && i < 12; ++i)
        {
            EXPECT_NEAR(std::abs(skipped.data<Complex>()[i] - initial[i]), 0.0, 5e-13);
        }
        if (rank == 0)
        {
            EXPECT_NE(diagnostic_capture.str().find("2\t3\t4\traw\t0\t2\t"), std::string::npos);
            EXPECT_EQ(diagnostic_capture.str().find("repaired"), std::string::npos);
        }
        energies.data<double>()[0] = expected_energy;
        energies.data<double>()[2] = expected_energy;
        const std::vector<Complex> after(current.data<Complex>(), current.data<Complex>() + 12);
        module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, {}, pair);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        if (use_endpoint)
        {
            auto invalid_endpoint = endpoint;
            invalid_endpoint.s.col = 5;
            EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
                current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected, &invalid_endpoint),
                std::invalid_argument);
            EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        }
        module_rt::MidpointMatrices midpoint = {
            {local_endpoint_h.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc},
            {local_endpoint_s.data(), static_cast<std::size_t>(layout.nrow), static_cast<std::size_t>(layout.ncol), layout.desc}};
        EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected, nullptr,
            module_rt::OccupiedOrthSettings{}, &midpoint), std::invalid_argument);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        std::copy(initial.begin(), initial.begin() + 4, previous.data<Complex>() + 8);
        EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, selected, pair),
            std::runtime_error);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        if (rank == 0) EXPECT_NEAR(energies.data<double>()[0], expected_energy, 5e-13);
        EXPECT_DOUBLE_EQ(energies.data<double>()[1], 8.0);
        if (rank == 0) EXPECT_NEAR(energies.data<double>()[2], expected_energy, 5e-13);
        const std::vector<int> invalid = {3};
        EXPECT_THROW(module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
            current, previous, old_h, old_s, energies, 0, log, 0, true, resources, true, invalid, pair),
            std::invalid_argument);
        EXPECT_EQ(std::vector<Complex>(current.data<Complex>(), current.data<Complex>() + 12), after);
        if (use_endpoint)
        {
            std::copy(initial.begin(), initial.end(), previous.data<Complex>());
            const auto diagonal_expected = diagonal_normalized(4, endpoint_s, initial);
            module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
                current, previous, old_h, old_s, energies, 0, log, 0, true, resources, false, {}, pair);
            for (int i = 0; rank == 0 && i < 12; ++i)
            {
                EXPECT_NEAR(std::abs(current.data<Complex>()[i] - diagonal_expected[i]), 0.0, 5e-13);
            }
            for (int i = 0; rank == 0 && i < 3; ++i) { EXPECT_NEAR(energies.data<double>()[i], 2.0, 5e-13); }
        }
    }
    Cblacs_gridexit(context);
}

TEST(EvolveSelected, TensorLapackPreservesExcludedColumnsAndEnergies)
{
    check_tensor_endpoint(false);
}

TEST(EvolveSelected, TensorLapackUsesSeparateEndpointMatrices)
{
    check_tensor_endpoint(true);
}
