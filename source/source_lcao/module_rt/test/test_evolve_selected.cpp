#include "source_lcao/module_rt/evolve_psi.h"
#include "source_lcao/module_rt/occupied_lowdin.h"
#include "source_lcao/module_rt/occupied_lowdin_parallel.h"
#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_lcao/module_rt/sewing_timing.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_global.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <limits>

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
        if (use_endpoint)
        {
            module_rt::FixedSewingStep frame;
            for (int i = 0; i < basis; ++i)
            {
                frame.initial_phases.push_back(std::polar(1.0,0.17*i));
                frame.propagation_phases.push_back(std::polar(1.0,0.3*i));
                frame.endpoint_phases.push_back(std::polar(1.0,0.45*i));
                frame.connection_ry.push_back(0.08*i);
                frame.history_connection_ry.push_back(0.02*i);
            }
            auto frame_s = s;
            auto frame_h = h;
            auto arriving_s = s;
            auto arriving_h = s;
            for (int col = 0; col < layout.ncol; ++col)
            {
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int i = layout.local2global_row(row);
                    const int j = layout.local2global_col(col);
                    const int index = row+col*layout.nrow;
                    frame_s[index] = s[index]*frame.propagation_phases[i]*std::conj(frame.propagation_phases[j]);
                    frame_h[index] = frame_s[index]*frame.connection_ry[j];
                    arriving_s[index] = s[index]*frame.endpoint_phases[i]*std::conj(frame.endpoint_phases[j]);
                    arriving_h[index] = 2.0*arriving_s[index];
                }
            }
            auto frame_previous = previous;
            for (int col = 0; col < wfc.ncol; ++col)
            { for (int row = 0; row < wfc.nrow; ++row)
            { frame_previous[row+col*wfc.nrow] *= frame.initial_phases[wfc.local2global_row(row)]; } }
            auto frame_current = frame_previous;
            const auto saved_previous = frame_previous;
            const auto saved_s = frame_s;
            const auto saved_h = frame_h;
            const auto saved_arriving_s = arriving_s;
            const auto saved_arriving_h = arriving_h;
            auto chronological_h = frame_h;
            for (int col = 0; col < layout.ncol; ++col)
            {
                const int global = layout.local2global_col(col);
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int index = row+col*layout.nrow;
                    chronological_h[index] -= frame_s[index]*(0.06*global);
                }
            }
            double frame_energies[] = {7.0,8.0,9.0};
            MatrixHamiltonian frame_hamiltonian(layout,frame_h,frame_s);
            module_rt::EndpointMatrices arriving = {
                {arriving_h.data(),static_cast<std::size_t>(layout.nrow),static_cast<std::size_t>(layout.ncol),layout.desc},
                {arriving_s.data(),static_cast<std::size_t>(layout.nrow),static_cast<std::size_t>(layout.ncol),layout.desc}};
            module_rt::OccupiedOrthSettings settings;
            settings.weights = {1.0,1.0};
            module_rt::evolve_psi(bands,basis,&layout,&frame_hamiltonian,frame_current.data(),frame_previous.data(),
                chronological_h.data(),frame_s.data(),nullptr,false,frame_energies,3,log,0,true,selected,&arriving,settings,&frame);
            std::ostringstream timing_output;
            const bool writer = rank == 0;
            ModuleRT::SewingTiming timing(true, timing_output, layout, writer, "hamilt2rho", 1, 1);
            auto profiled_current = frame_previous;
            double profiled_energies[] = {7.0, 8.0, 9.0};
            module_rt::OccupiedLowdinWorkspace workspace;
            settings.workspace = &workspace;
            settings.timing = &timing;
            timing.phase("propagate_psi");
            module_rt::evolve_psi(bands,basis,&layout,&frame_hamiltonian,profiled_current.data(),frame_previous.data(),
                chronological_h.data(),frame_s.data(),nullptr,false,profiled_energies,3,log,0,true,selected,&arriving,settings,&frame);
            timing.finish();
            settings.timing = nullptr;
            EXPECT_EQ(profiled_current, frame_current);
            for (int band = 0; band < bands; ++band)
            {
                EXPECT_DOUBLE_EQ(profiled_energies[band], frame_energies[band]);
            }
            if (writer)
            {
                EXPECT_NE(timing_output.str().find("end\thamilt2rho\tpropagation.solve\t"), std::string::npos);
                EXPECT_NE(timing_output.str().find("end\thamilt2rho\tpropagation.frame_transform\t"), std::string::npos);
                const std::vector<std::string> details = {
                    "validation.fixed_frame", "buffers", "frame_transform.setup",
                    "frame_transform.current_operators", "frame_transform.history_operators",
                    "frame_transform.endpoint_operators", "frame_transform.to_fixed",
                    "frame_transform.to_physical", "eigensystem.workspace_agreement",
                    "eigensystem.workspace", "eigensystem.decomposition", "eigensystem.checks",
                    "eigensystem.inverse_half"};
                for (const auto& detail : details)
                {
                    const std::string label = "end\thamilt2rho\tpropagation." + detail + "\t";
                    EXPECT_NE(timing_output.str().find(label), std::string::npos);
                }
            }
            auto fixed_expected = dense_c;
            module_rt::occupied_lowdin(basis,bands,dense_s,selected,1e-12,fixed_expected);
            for (int col = 0; col < wfc.ncol; ++col)
            {
                for (int row = 0; row < wfc.nrow; ++row)
                {
                    const int i = wfc.local2global_row(row);
                    const int j = wfc.local2global_col(col);
                    const int index = row+col*wfc.nrow;
                    if (j == 1) { EXPECT_EQ(frame_current[index],saved_previous[index]); }
                    else
                    { const Complex expected_value = frame.endpoint_phases[i]*fixed_expected[i+j*basis];
                      EXPECT_LT(std::abs(frame_current[index]-expected_value),5e-13); }
                }
            }
            EXPECT_NEAR(frame_energies[0],2.0,5e-13);
            EXPECT_EQ(frame_energies[1],8.0);
            EXPECT_NEAR(frame_energies[2],2.0,5e-13);
            EXPECT_EQ(frame_previous,saved_previous);
            EXPECT_EQ(frame_s,saved_s);
            EXPECT_EQ(frame_h,saved_h);
            EXPECT_EQ(arriving_s,saved_arriving_s);
            EXPECT_EQ(arriving_h,saved_arriving_h);
            // The same fixed-frame CN endpoint must also match with unequal
            // occupations and a warm workspace, not just in the equal branch.
            settings.weights = {1.0, 1e-6};
            settings.workspace = nullptr;
            auto weighted_current = frame_previous;
            double weighted_energies[] = {7.0, 8.0, 9.0};
            module_rt::evolve_psi(bands, basis, &layout, &frame_hamiltonian,
                weighted_current.data(), frame_previous.data(), chronological_h.data(), frame_s.data(),
                nullptr, false, weighted_energies, 3, log, 0, true, selected, &arriving, settings, &frame);
            settings.workspace = &workspace;
            for (int replay = 0; replay < 2; ++replay)
            {
                auto reused_current = frame_previous;
                double reused_energies[] = {7.0, 8.0, 9.0};
                module_rt::evolve_psi(bands, basis, &layout, &frame_hamiltonian,
                    reused_current.data(), frame_previous.data(), chronological_h.data(), frame_s.data(),
                    nullptr, false, reused_energies, 3, log, 0, true, selected, &arriving, settings, &frame);
                EXPECT_EQ(reused_current, weighted_current);
                for (int band = 0; band < bands; ++band)
                {
                    EXPECT_DOUBLE_EQ(reused_energies[band], weighted_energies[band]);
                }
            }
            EXPECT_EQ(workspace.svd_workspace_queries(), 1U);
            const auto saved_current = frame_current;
            auto bad_frame = frame;
            if (rank == 0) { bad_frame.initial_phases[0] = std::numeric_limits<double>::quiet_NaN(); }
            EXPECT_THROW(module_rt::evolve_psi(bands,basis,&layout,&frame_hamiltonian,frame_current.data(),frame_previous.data(),
                frame_h.data(),frame_s.data(),nullptr,false,frame_energies,3,log,0,true,selected,&arriving,settings,&bad_frame),std::invalid_argument);
            EXPECT_EQ(frame_current,saved_current);
            if (size > 1)
            {
                bad_frame = frame;
                if (rank == 0) { bad_frame.endpoint_phases[0] = std::polar(1.0,0.1); }
                EXPECT_THROW(module_rt::evolve_psi(bands,basis,&layout,&frame_hamiltonian,frame_current.data(),frame_previous.data(),
                    frame_h.data(),frame_s.data(),nullptr,false,frame_energies,3,log,0,true,selected,&arriving,settings,&bad_frame),std::invalid_argument);
                EXPECT_EQ(frame_current,saved_current);
            }
        }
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
        if (size == 1)
        {
            previous = dense_c;
            const auto& arrival_overlap = use_endpoint ? endpoint_dense_s : dense_s;
            const auto diagonal_expected = diagonal_normalized(basis, arrival_overlap, dense_c);
            module_rt::evolve_psi(bands, basis, &layout, &hamilt, c.data(), previous.data(),
                h.data(), old_s.data(), nullptr, false, energies, 3, log, 0, false, {}, pair);
            for (std::size_t i = 0; i < c.size(); ++i)
            {
                EXPECT_NEAR(std::abs(c[i] - diagonal_expected[i]), 0.0, 5e-13);
            }
            for (const auto energy : energies) { EXPECT_NEAR(energy, expected_energy, 5e-13); }
        }
    }
    Cblacs_gridexit(context);
}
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
        {
            std::copy(initial.begin(), initial.end(), previous.data<Complex>());
            const auto& arrival_overlap = use_endpoint ? endpoint_s : s;
            const auto diagonal_expected = diagonal_normalized(4, arrival_overlap, initial);
            module_rt::evolve_psi_tensor<base_device::DEVICE_CPU>(3, 4, &layout, &hamilt,
                current, previous, old_h, old_s, energies, 0, log, 0, true, resources, false, {}, pair);
            for (int i = 0; rank == 0 && i < 12; ++i)
            {
                EXPECT_NEAR(std::abs(current.data<Complex>()[i] - diagonal_expected[i]), 0.0, 5e-13);
            }
            for (int i = 0; rank == 0 && i < 3; ++i) { EXPECT_NEAR(energies.data<double>()[i], expected_energy, 5e-13); }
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
