#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_lcao/module_rt/endpoint_overlap.h"
#include <cmath>
#include "source_lcao/module_rt/real_space_hs_history.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cstdlib>
#include <limits>
#include <string>

namespace
{
using Complex = std::complex<double>;

template <typename TR>
void fill_diagonal(hamilt::HContainer<TR>& matrix, const Parallel_Orbitals& pv,
                   const double onsite0, const double onsite1, const double hopping0, const double hopping1)
{
    for (int r = -1; r <= 1; ++r)
    {
        auto* block = matrix.find_matrix(0, 0, r, 0, 0);
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                const int global_row = pv.local2global_row(row);
                const int global_col = pv.local2global_col(col);
                double value = 0.0;
                if (global_row == global_col)
                {
                    value = r == 0 ? (global_row == 0 ? onsite0 : onsite1)
                                   : (global_row == 0 ? hopping0 : hopping1);
                }
                block->get_value(row, col) = value;
            }
        }
    }
}

#ifdef __MPI
void check_endpoint_overlap(ModuleRT::UnitaryEndpointHamilt& endpoint, const ModuleRT::UnitaryFullState& state,
                            Parallel_Orbitals& layout, const K_Vectors& points, UnitCell& cell)
{
    layout.nbands = 2;
    layout.ncol_bands = layout.ncol;
    layout.nrow_bands = layout.nrow;
    layout.nloc_wfc = layout.nloc;
    layout.nloc_Eij = layout.nloc;
    layout.set_desc_wfc_Eij(2, 2, layout.nrow);
    cell.nat = 1;
    cell.set_iat2iwt_for_test({0}, 1);
    const auto wave = ModuleRT::make_unitary_psi(state, layout, layout);
    wave->fix_k(1);
    const auto bias = wave->get_psi_bias();
    module_rt::EndpointForceView view(endpoint, *wave, state.weights());
    const double gradient[] = {.31, -.17};
    hamilt::HContainer<double> bank(&layout);
    hamilt::AtomPair<double> pair(0, 0, 1, 0, 0, &layout);
    pair.allocate(nullptr, true);
    for (int i = 0; i < layout.nrow; ++i)
    {
        const int row = layout.local2global_row(i);
        for (int j = 0; j < layout.ncol; ++j)
        {
            if (row == layout.local2global_col(j))
            {
                pair.get_pointer(0)[i * layout.ncol + j] = gradient[row];
            }
        }
    }
    bank.insert_pair(pair);
    const std::vector<hamilt::HContainer<double>*> axes(3, &bank);
    const ModuleBase::Vector3<double> electric(.13, 0., 0.);
    ModuleBase::matrix force(1, 3);
    view.contract(force, points, layout, cell, axes, electric);
    EXPECT_EQ(wave->get_psi_bias(), bias);

    // The representative has unit occupations, the two physical points have half each.
    // The gradient contains only R=+1. Thus its partial-dot factor is E_Ry * lat0.
    double expected = 0.;
    for (int k = 0; k < 2; ++k)
    {
        const double angle = ModuleBase::TWO_PI * points.kvec_d[k].x + .2;
        const double c = std::cos(angle);
        const double h[] = {.8 + .4 * c, 1.6 + .6 * c};
        const double s[] = {1.1 + .04 * c, 1.4 + .08 * c};
        for (int i = 0; i < 2; ++i)
        {
            EXPECT_DOUBLE_EQ(state.weights()(k, i), .5);
            expected += .5 * c * gradient[i] * (2. * h[i] / s[i] - .26);
        }
    }
    EXPECT_GT(std::abs(expected), 1.e-4);
    for (int d = 0; d < 3; ++d)
    {
        EXPECT_NEAR(force(0,d), expected, 2.e-13);
    }
}
#endif

template <typename TR>
void check_real_space_endpoint(const int channels)
{
    Parallel_Orbitals pv;
    pv.init(2, 2, 1, MPI_COMM_WORLD);
    const int trace[] = {0};
    pv.set_atomic_trace(trace, 1, 2);
    hamilt::HContainer<TR> up(&pv);
    for (int r = -1; r <= 1; ++r)
    {
        const ModuleBase::Vector3<int> vector(r, 0, 0);
        hamilt::AtomPair<TR> pair(0, 0, vector, &pv);
        up.insert_pair(pair);
    }
    up.allocate(nullptr, true);
    hamilt::HContainer<TR> down(up);
    hamilt::HContainer<TR> overlap(up);
    fill_diagonal(up, pv, 0.8, 1.6, 0.2, 0.3);
    fill_diagonal(down, pv, 1.6, 3.2, 0.4, 0.6);
    fill_diagonal(overlap, pv, 1.1, 1.4, 0.02, 0.04);
    std::vector<hamilt::HContainer<TR>*> hr = {&up};
    if (channels == 2) { hr.push_back(&down); }
    std::vector<Complex> identity(pv.get_local_size(), 0.0);
    for (int row = 0; row < pv.get_row_size(); ++row)
    {
        for (int col = 0; col < pv.get_col_size(); ++col)
        {
            if (pv.local2global_row(row) == pv.local2global_col(col))
            {
                identity[row + col * pv.get_row_size()] = 1.0;
            }
        }
    }
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, identity}, {1, identity}}}, {{0}}, 2, channels);
    K_Vectors representatives;
    representatives.para_k.kpar = 1;
    representatives.set_nks(channels);
    representatives.set_nkstot(channels);
    for (int spin = 0; spin < channels; ++spin) { representatives.ik2iktot.push_back(spin); }
    representatives.kstars = {{{0, {0.125, 0, 0}}, {1, {-0.125, 0, 0}}}};
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-0.125, 0, 0}, {0.125, 0, 0}};
    map.full_weights = {0.5, 0.5};
    map.representative_points = {{0.125, 0, 0}};
    map.representative_indices = {0, 0};
    map.member_operations = {1, 0};
    map.restoration_indices = {1, 0};
    map.star_sizes = {2};
    map.permitted_operations = {0, 1};
    K_Vectors full_grid;
    full_grid.para_k.kpar = 1;
    full_grid.set_nks(2 * channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        for (const auto& point : map.full_points)
        {
            full_grid.kvec_d.push_back(point);
            full_grid.isk.push_back(spin);
        }
    }
    ModuleBase::matrix weights(channels, 2);
    for (int spin = 0; spin < channels; ++spin)
    {
        weights(spin, 0) = 1.0;
        weights(spin, 1) = 1.0;
    }
    const std::vector<std::vector<Complex>> blocks(channels, identity);
    ModuleRT::UnitaryStateIdentity source;
    source.layer = ModuleRT::UnitaryStateLayer::Accepted;
    source.electronic_step = 3;
    source.source_version = 11;
    source.a_ha.x = 0.1;
    source.sewing_generation = sewing.get_sewing_generation();
    const auto state = ModuleRT::restore_static_unitary_state(
        sewing, representatives, map, weights, blocks, blocks, source, pv, pv);
    UnitCell cell;
    cell.lat0 = 2.0;
    cell.a1 = {1, 0, 0};
    cell.a2 = {0, 1, 0};
    cell.a3 = {0, 0, 1};
    module_rt::RealSpaceHSHistory<TR> history;
    EXPECT_THROW(history.lattice_field_ry(), std::logic_error);
    const ModuleBase::Vector3<double> field;
    history.capture(hr, overlap, 3, field, 11);
    EXPECT_DOUBLE_EQ(history.lattice_field_ry().x,field.x);
    EXPECT_DOUBLE_EQ(history.lattice_field_ry().y,field.y);
    EXPECT_DOUBLE_EQ(history.lattice_field_ry().z,field.z);
    const auto captured_key = history.source_layout_key();
    const int original_column = pv.desc[4];
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { ++pv.desc[4]; }
    EXPECT_EQ(history.source_layout_key(), captured_key);
    EXPECT_THROW(ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
    EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
    pv.desc[4] = original_column;
    EXPECT_EQ(channels == 1, ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history));
    if (channels == 1)
    {
        const double original = full_grid.kvec_d[0].x;
        if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { full_grid.kvec_d[0].x += 0.25; }
        EXPECT_FALSE(ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history));
        EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
        full_grid.kvec_d[0].x = original;
        const double extreme = 1.e200;
        fill_diagonal(up, pv, extreme, 1.6, 0.2, 0.3);
        history.capture(hr, overlap, 3, field, 11);
        EXPECT_FALSE(ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history));
        EXPECT_NO_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history));
        const double bad = std::numeric_limits<double>::quiet_NaN();
        fill_diagonal(up, pv, bad, 1.6, 0.2, 0.3);
        history.capture(hr, overlap, 3, field, 11);
        EXPECT_FALSE(ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history));
        EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
        fill_diagonal(up, pv, 0.8, 1.6, 0.2, 0.3);
        history.capture(hr, overlap, 3, field, 11);
    }
    const char* key = "ABACUS_RT_ENDPOINT_FOLD";
    const char* previous = std::getenv(key);
    const bool present = previous != nullptr;
    const std::string saved = present ? previous : "";
    const auto select = [key](const char* value)
    {
#ifdef _WIN32
        const char* setting = value ? value : "";
        EXPECT_EQ(0, _putenv_s(key, setting));
#else
        if (value)
        {
            EXPECT_EQ(0, setenv(key, value, 1));
        }
        else
        {
            EXPECT_EQ(0, unsetenv(key));
        }
#endif
    };
    std::unique_ptr<ModuleRT::UnitaryEndpointHamilt> reference;
    std::unique_ptr<ModuleRT::UnitaryEndpointHamilt> endpoint;
    select(nullptr);
    EXPECT_NO_THROW(reference = ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history));
    select("k");
    EXPECT_NO_THROW(endpoint = ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history));
    const char* restore = present ? saved.c_str() : nullptr;
    select(restore);
    ASSERT_TRUE(reference && endpoint);
    for (int k = 0; k < 2 * channels; ++k)
    {
        EXPECT_EQ(reference->local_h(k), endpoint->local_h(k));
        EXPECT_EQ(reference->local_s(k), endpoint->local_s(k));
    }
    const double phase = 0.125 * ModuleBase::TWO_PI;
    const double energy_up = 2.4 + 0.5 * (std::cos(phase + 0.2) + std::cos(-phase + 0.2));
    const double expected_band_energy = channels == 1 ? energy_up : 3.0 * energy_up;
    EXPECT_NEAR(endpoint->band_energy(state), expected_band_energy, 1e-12);
    const auto verify = [&](ModuleRT::UnitaryEndpointHamilt& view) {
        for (int k = 0; k < 2 * channels; ++k)
        {
            view.updateHk(k);
            hamilt::MatrixBlock<Complex> h;
            hamilt::MatrixBlock<Complex> s;
            view.matrix(h, s);
            const double angle = full_grid.kvec_d[k].x * ModuleBase::TWO_PI + 0.2;
            const double cosine = std::cos(angle);
            const double spin_factor = k / 2 + 1;
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                for (int row = 0; row < pv.get_row_size(); ++row)
                {
                    const int index = row + col * pv.get_row_size();
                    const int global_row = pv.local2global_row(row);
                    const int global_col = pv.local2global_col(col);
                    double expected_h = 0.0;
                    double expected_s = 0.0;
                    if (global_row == global_col)
                    {
                        expected_h = spin_factor * (global_row == 0 ? 0.8 + 0.4 * cosine : 1.6 + 0.6 * cosine);
                        expected_s = global_row == 0 ? 1.1 + 0.04 * cosine : 1.4 + 0.08 * cosine;
                    }
                    EXPECT_NEAR(std::abs(h.p[index] - expected_h), 0.0, 1e-12);
                    EXPECT_NEAR(std::abs(s.p[index] - expected_s), 0.0, 1e-12);
                }
            }
        }
    };
    verify(*endpoint);
#ifdef __MPI
    if (channels == 1)
    {
        check_endpoint_overlap(*endpoint, state, pv, full_grid, cell);
    }
#endif
    fill_diagonal(up, pv, 9.0, 9.0, 0.0, 0.0);
    verify(*endpoint); // independent owned endpoint matrices
    history.capture(hr, overlap, 3, field, 12);
    EXPECT_THROW(ModuleRT::can_defer_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
    EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
    history.capture(hr, overlap, 3, field); // legacy untagged history is not eligible
    EXPECT_EQ(history.source_version(), 0U);
    EXPECT_THROW(history.lattice_field_ry(), std::logic_error);
    EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
    history.capture(hr, overlap, 3, field, 11);
    const int processes = pv.get_dim0() * pv.get_dim1();
    if (processes > 1)
    {
        if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { cell.lat0 = 3.0; }
        EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
        cell.lat0 = 2.0;
    }
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0)
    {
        cell.lat0 = std::numeric_limits<double>::quiet_NaN();
    }
    EXPECT_THROW(ModuleRT::fold_unitary_endpoint(state, full_grid, pv, cell, history), std::invalid_argument);
}
}
TEST(UnitaryEndpointHamilt, ChronologicalRealSpaceFoldAndVersionGate) { check_real_space_endpoint<double>(1); }
TEST(UnitaryEndpointHamilt, ChronologicalRealSpaceSpinAndOnceOnlyPhase) { check_real_space_endpoint<double>(2); }
TEST(UnitaryEndpointHamilt, ComplexRealSpaceHistoryUsesSameFold) { check_real_space_endpoint<Complex>(2); }
