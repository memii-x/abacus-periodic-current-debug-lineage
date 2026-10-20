#include "source_io/module_current/accepted_current_density.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/unitcell.h"
#include <gtest/gtest.h>
#include <cmath>
#include <stdexcept>

namespace
{
using C = std::complex<double>;

struct CurrentCase
{
    Parallel_Orbitals layout;
    Parallel_2D coefficients;
    UnitCell cell;
    K_Vectors grid;
    K_Vectors::UnitaryStarMap mapping;
    ModuleBase::matrix weights;
    ModuleRT::UnitaryStateIdentity identity;
    std::unique_ptr<psi::Psi<C>> psi;
    std::unique_ptr<module_dm::DensityMatrix<C, C>> reference;
    std::vector<std::unique_ptr<hamilt::HContainer<C>>> operators;
    std::vector<const hamilt::HContainer<C>*> views;
    std::map<ModuleBase::Vector3<int>, C> phase;
    std::vector<std::vector<C>> packed;
    const int trace[2] = {0, 1};
    int channels;

    explicit CurrentCase(const int spins) : channels(spins)
    {
        const int n = 3;
        const int bands = 2;
        layout.init(n, n, 1, MPI_COMM_WORLD);
        layout.set_atomic_trace(trace, 2, n);
        coefficients.set(n, bands, 1, layout.blacs_ctxt);
        layout.nbands = bands;
        layout.ncol_bands = coefficients.get_col_size();
        layout.nrow_bands = coefficients.get_row_size();
        layout.nloc_wfc = coefficients.get_local_size();
        const int local_rows = coefficients.get_row_size();
        layout.set_desc_wfc_Eij(n, bands, local_rows);
        cell.lat0 = 2.3;
        cell.a1 = {1, 0, 0};
        cell.a2 = {0, 1, 0};
        cell.a3 = {0, 0, 1};
        cell.latvec = ModuleBase::Matrix3();
        cell.omega = 17.0;
        const ModuleBase::Vector3<double> first(0.125, 0, 0);
        const ModuleBase::Vector3<double> second(-0.25, 0, 0);
        grid.kstars = {{{0, first}}, {{0, second}}};
        mapping.full_points = {first, second};
        mapping.representative_points = mapping.full_points;
        mapping.full_weights = {0.5, 0.5};
        mapping.representative_indices = {0, 1};
        mapping.member_operations = {0, 0};
        mapping.restoration_indices = {0, 1};
        mapping.star_sizes = {1, 1};
        mapping.permitted_operations = {0};
        const int nks = 2 * channels;
        grid.set_nks(nks);
        grid.set_nkstot(nks);
        weights.create(nks, bands);
        psi.reset(new psi::Psi<C>(nks, coefficients.get_col_size(), local_rows, local_rows, true));
        for (int k = 0; k < nks; ++k)
        {
            grid.kvec_d.push_back(mapping.full_points[k % 2]);
            grid.isk.push_back(k / 2);
            weights(k, 0) = 0.2 + 0.03 * k;
            weights(k, 1) = 0.08 + 0.01 * k;
            psi->fix_k(k);
            for (int col = 0; col < coefficients.get_col_size(); ++col)
            {
                for (int row = 0; row < local_rows; ++row)
                {
                    const int orbital = coefficients.local2global_row(row);
                    const int band = coefficients.local2global_col(col);
                    const C value(0.2 + 0.13 * orbital + 0.07 * band + 0.03 * k,
                                  -0.31 + 0.11 * orbital - 0.09 * band + 0.04 * k);
                    psi->get_pointer()[row + col * local_rows] = value;
                }
            }
            packed.emplace_back(coefficients.get_local_size());
            if (!packed.back().empty())
            {
                std::copy(psi->get_pointer(), psi->get_pointer() + packed.back().size(), packed.back().begin());
            }
        }
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.electronic_step = 3;
        identity.scf_iteration = 2;
        identity.source_version = 17;
        identity.sewing_generation = 9;
        identity.time = 0.3;
        identity.a_ha = {0.21, 0.03, -0.07};
        for (int direction = 0; direction < 3; ++direction)
        {
            operators.emplace_back(new hamilt::HContainer<C>(&layout));
            for (int r = -1; r <= 1; ++r)
            {
                const ModuleBase::Vector3<int> vector(r, 0, 0);
                for (int i = 0; i < 2; ++i)
                {
                    for (int j = 0; j < 2; ++j)
                    {
                        if (layout.get_nrow_atom(i) == 0 || layout.get_ncol_atom(j) == 0) { continue; }
                        hamilt::AtomPair<C> pair(i, j, vector, &layout);
                        operators.back()->insert_pair(pair);
                    }
                }
                phase[vector] = std::polar(1.0, identity.a_ha.x * cell.lat0 * r);
            }
            operators.back()->allocate(nullptr, true);
            for (int r = -1; r <= 1; ++r)
            {
                for (int atom_i = 0; atom_i < 2; ++atom_i)
                {
                    for (int atom_j = 0; atom_j < 2; ++atom_j)
                    {
                        auto* block = operators.back()->find_matrix(atom_i, atom_j, r, 0, 0);
                        if (block == nullptr) { continue; }
                        for (int row = 0; row < block->get_row_size(); ++row)
                        {
                            for (int col = 0; col < block->get_col_size(); ++col)
                            {
                                const int i = layout.local2global_row(layout.atom_begin_row[atom_i] + row);
                                const int j = layout.local2global_col(layout.atom_begin_col[atom_j] + col);
                                block->get_value(row, col) = C(0.2 + 0.09 * i - 0.04 * j + 0.12 * direction,
                                                              0.13 + 0.08 * r + 0.07 * j - 0.02 * direction);
                            }
                        }
                    }
                }
            }
            views.push_back(operators.back().get());
        }
        reference.reset(new module_dm::DensityMatrix<C, C>(&layout, channels, grid.kvec_d, 2, channels));
        module_dm::dm_from_psi(&layout, weights, *psi, *reference);
        reference->init_dmr(*operators[0]);
        const int all_k = -1;
        reference->cal_dmr_td(phase, identity.a_ha, all_k);
    }

    ModuleRT::UnitaryFullState state(const ModuleRT::UnitaryStateIdentity& source) const
    {
        return ModuleRT::restore_identity_full_state(grid, mapping, weights, packed,
            reference->get_dmk_vec(), source, layout, coefficients);
    }
};
}

TEST(AcceptedCurrentDensity, ComplexPhaseAndBothSpinChannelsMatchNativeWavefunctionRoute)
{
    for (const int channels : {1, 2})
    {
        CurrentCase run(channels);
        int communicator_size = 0;
        int rank = 0;
        Parallel_Reduce::communicator_info(run.layout.comm(), communicator_size, rank);
        int empty_ranks = run.layout.get_local_size() == 0 ? 1 : 0;
        Parallel_Reduce::reduce_all(empty_ranks);
        // Three AOs on an eight-rank BLACS grid necessarily leave empty AO
        // blocks. They still participate in every production collective.
        if (communicator_size >= 8) { EXPECT_GT(empty_ranks, 0); }
        const auto state = run.state(run.identity);
        const auto original_q = state.dmk();
        ModuleIO::AcceptedCurrentDensity cache;
        const auto density = cache.prepare(state, run.identity, run.weights, run.grid, channels,
            run.layout, *run.operators[0], run.cell, run.phase);
        EXPECT_EQ(cache.fold_generation(), 1U);
        std::vector<const hamilt::HContainer<C>*> old_density;
        double imaginary = 0.0;
        for (int spin = 1; spin <= channels; ++spin)
        {
            old_density.push_back(run.reference->get_dmr_ptr(spin));
            ASSERT_EQ(density[spin - 1]->get_nnr(), old_density.back()->get_nnr());
            const auto* actual = density[spin - 1]->get_wrapper();
            const auto* expected = old_density.back()->get_wrapper();
            for (int i = 0; i < density[spin - 1]->get_nnr(); ++i)
            {
                EXPECT_NEAR(std::abs(actual[i] - expected[i]), 0.0, 1e-13);
                imaginary += std::abs(actual[i].imag());
            }
        }
        Parallel_Reduce::reduce_all(imaginary);
        EXPECT_GT(imaginary, 1e-6);
        const auto actual = ModuleIO::contract_standard_current_density(density, run.views, channels, run.layout);
        // Independent historical consumer contraction over row/column values,
        // rather than calling the new trace implementation twice.
        ModuleBase::Vector3<double> expected;
        for (const auto* channel : old_density)
        {
            for (int pair = 0; pair < channel->size_atom_pairs(); ++pair)
            {
                const auto& block = channel->get_atom_pair(pair);
                for (int r = -1; r <= 1; ++r)
                {
                    const auto* q = channel->find_matrix(block.get_atom_i(), block.get_atom_j(), r, 0, 0);
                    for (int row = 0; row < block.get_row_size(); ++row)
                    {
                        for (int col = 0; col < block.get_col_size(); ++col)
                        {
                            for (int direction = 0; direction < 3; ++direction)
                            {
                                const auto* v = run.views[direction]->find_matrix(block.get_atom_i(), block.get_atom_j(), r, 0, 0);
                                const auto x = q->get_value(row, col);
                                const auto y = v->get_value(row, col);
                                expected[direction] -= x.real() * y.real() - x.imag() * y.imag();
                            }
                        }
                    }
                }
            }
        }
        for (int direction = 0; direction < 3; ++direction)
        { EXPECT_NEAR(actual[direction], expected[direction], 1e-13); }
        const auto reused = cache.prepare(state, run.identity, run.weights, run.grid, channels,
            run.layout, *run.operators[0], run.cell, run.phase);
        EXPECT_EQ(cache.fold_generation(), 1U);
        EXPECT_EQ(reused[0], density[0]);
        EXPECT_EQ(state.dmk(), original_q);
        EXPECT_EQ(run.reference->get_dmr_vec().size(), static_cast<std::size_t>(channels));
    }
}

TEST(AcceptedCurrentDensity, RejectsStaleTrialTimePhaseWeightsSpinAndGridBeforeCacheUse)
{
    CurrentCase run(2);
    const auto state = run.state(run.identity);
    ModuleIO::AcceptedCurrentDensity cache;
    const auto prepare = [&](const ModuleRT::UnitaryFullState& source, const ModuleRT::UnitaryStateIdentity& expected) {
        return cache.prepare(source, expected, run.weights, run.grid, run.channels,
            run.layout, *run.operators[0], run.cell, run.phase);
    };
    prepare(state, run.identity);
    for (int field = 0; field < 7; ++field)
    {
        auto stale = run.identity;
        if (field == 0) { ++stale.source_version; }
        if (field == 1) { ++stale.electronic_step; }
        if (field == 2) { ++stale.scf_iteration; }
        if (field == 3) { ++stale.sewing_generation; }
        if (field == 4) { stale.time += 0.01; }
        if (field == 5) { stale.a_ha.x += 0.01; }
        if (field == 6) { stale.layer = ModuleRT::UnitaryStateLayer::Trial; }
        EXPECT_THROW(prepare(state, stale), std::invalid_argument);
    }
    auto trial_identity = run.identity;
    trial_identity.layer = ModuleRT::UnitaryStateLayer::Trial;
    const auto trial = run.state(trial_identity);
    EXPECT_THROW(prepare(trial, run.identity), std::invalid_argument);
    run.weights(0, 0) += 0.01;
    EXPECT_THROW(prepare(state, run.identity), std::invalid_argument);
    run.weights(0, 0) = state.weights()(0, 0);
    run.grid.isk[0] = 1;
    EXPECT_THROW(prepare(state, run.identity), std::invalid_argument);
    run.grid.isk[0] = 0;
    run.grid.kvec_d[0].x += 0.01;
    EXPECT_THROW(prepare(state, run.identity), std::invalid_argument);
    run.grid.kvec_d[0] = state.full_points()[0];
    EXPECT_THROW(cache.prepare(state, run.identity, run.weights, run.grid, 1,
        run.layout, *run.operators[0], run.cell, run.phase), std::invalid_argument);
    const ModuleBase::Vector3<int> one(1, 0, 0);
    const auto good_phase = run.phase[one];
    run.phase[one] *= C(0, 1);
    EXPECT_THROW(prepare(state, run.identity), std::invalid_argument);
    run.phase[one] = good_phase;
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(run.layout.comm(), size, rank);
    if (rank == 0) { run.phase.erase(one); }
    EXPECT_THROW(prepare(state, run.identity), std::invalid_argument);
    run.phase[one] = good_phase;
    EXPECT_EQ(cache.fold_generation(), 1U);
    EXPECT_NO_THROW(prepare(state, run.identity));
    auto next_identity = run.identity;
    ++next_identity.source_version;
    const auto next = run.state(next_identity);
    EXPECT_NO_THROW(prepare(next, next_identity));
    EXPECT_EQ(cache.fold_generation(), 2U);
    // Even locally self-consistent snapshots must carry the same source on all
    // ranks. Identity restoration itself permits different local endpoint A.
    if (size > 1)
    {
        auto rank_identity = run.identity;
        rank_identity.time += 0.01 * rank;
        const auto rank_state = run.state(rank_identity);
        EXPECT_THROW(prepare(rank_state, rank_identity), std::invalid_argument);
    }
}

TEST(AcceptedCurrentDensity, RejectsNullChannelsAndMismatchedOperatorBlockBeforeTrace)
{
    CurrentCase run(1);
    const auto state = run.state(run.identity);
    ModuleIO::AcceptedCurrentDensity cache;
    const auto density = cache.prepare(state, run.identity, run.weights, run.grid, 1,
        run.layout, *run.operators[0], run.cell, run.phase);
    auto bad_density = density;
    bad_density[0] = nullptr;
    EXPECT_THROW(ModuleIO::contract_standard_current_density(bad_density, run.views, 1, run.layout),
        std::invalid_argument);
    auto bad_operators = run.views;
    bad_operators[1] = nullptr;
    EXPECT_THROW(ModuleIO::contract_standard_current_density(density, bad_operators, 1, run.layout),
        std::invalid_argument);
    hamilt::HContainer<C> malformed(*run.operators[1]);
    // Empty AO ranks legitimately own no atom pair. Poison only existing
    // blocks; all ranks must nevertheless enter both collective rejections.
    if (malformed.size_atom_pairs() > 0)
    {
        auto& pair = malformed.get_atom_pair(0);
        const int cols = pair.get_col_size() + 1;
        const int rows = pair.get_row_size();
        pair.set_size(cols, rows);
        malformed.allocate(nullptr, true);
    }
    bad_operators = run.views;
    bad_operators[1] = &malformed;
    EXPECT_THROW(ModuleIO::contract_standard_current_density(density, bad_operators, 1, run.layout),
        std::invalid_argument);
    EXPECT_THROW(cache.prepare(state, run.identity, run.weights, run.grid, 1,
        run.layout, malformed, run.cell, run.phase), std::invalid_argument);
}
