#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/parallel_reduce.h"
#include "source_io/module_parameter/input_parameter.h"
#include <gtest/gtest.h>
#include <cmath>
#include <algorithm>
#include <limits>
#include <chrono>
#include <cstdlib>

namespace
{
using Complex = std::complex<double>;

template <typename TR> Complex as_complex(const TR value) { return Complex(value); }
template <typename TR> TR expected_value(const Complex value);
template <> double expected_value<double>(const Complex value) { return value.real(); }
template <> Complex expected_value<Complex>(const Complex value) { return value; }

template <typename TR>
void check_workspace(const int channels)
{
    Parallel_Orbitals pv;
    pv.init(2,2,1,MPI_COMM_WORLD);
    const int trace[1] = {0};
    const int atoms = 1;
    const int basis = 2;
    pv.set_atomic_trace(trace, atoms, basis);
    Parallel_2D coefficient_layout;
    coefficient_layout.set(2,2,1,pv.blacs_ctxt);
    const auto local = [&pv](const std::vector<Complex>& dense) {
        std::vector<Complex> result(pv.get_local_size());
        for (int col = 0; col < 2; ++col)
        {
            for (int row = 0; row < 2; ++row)
            {
                if (pv.in_this_processor(row,col))
                {
                    const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                    result[index] = dense[row + 2 * col];
                }
            }
        }
        return result;
    };
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const std::vector<Complex> identity = {1.0,0.0,0.0,1.0};
    sewing.set_density_rotations_for_testing({{{0,local(identity)}, {1,local(identity)}}}, {{0}}, 2, channels);
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(channels);
    kv.set_nkstot(channels);
    for (int spin = 0; spin < channels; ++spin) { kv.ik2iktot.push_back(spin); }
    kv.kstars = {{{0,{0.125,0,0}}, {1,{-0.125,0,0}}}};
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-0.125,0,0}, {0.125,0,0}};
    map.full_weights = {0.5,0.5};
    map.representative_points = {{0.125,0,0}};
    map.representative_indices = {0,0};
    map.member_operations = {1,0};
    map.restoration_indices = {1,0};
    map.star_sizes = {2};
    map.permitted_operations = {0,1};
    ModuleBase::matrix weights(channels,2);
    const std::vector<Complex> dense = {2.0, Complex(0.3,0.2), Complex(0.3,-0.2), 1.0};
    std::vector<std::vector<Complex>> dmk;
    for (int spin = 0; spin < channels; ++spin)
    {
        auto weighted = local(dense);
        const double occupation = 0.25 * (spin + 1);
        for (auto& value : weighted) { value *= occupation; }
        dmk.push_back(weighted);
        for (int band = 0; band < 2; ++band) { weights(spin,band) = occupation; }
    }
    const std::vector<std::vector<Complex>> no_coefficients;
    ModuleRT::UnitaryStateIdentity source;
    source.layer = ModuleRT::UnitaryStateLayer::Trial;
    source.sewing_generation = sewing.get_sewing_generation();
    source.source_version = 1;
    source.a_ha = {0,0.2,0};
    const auto state = ModuleRT::restore_static_unitary_state(
        sewing, kv, map, weights, no_coefficients, dmk, source, pv, coefficient_layout);
    hamilt::HContainer<TR> shape(&pv);
    const ModuleBase::Vector3<int> r0(0,0,0);
    const ModuleBase::Vector3<int> r1(1,1,0);
    hamilt::AtomPair<TR> pair0(0,0,r0,&pv);
    hamilt::AtomPair<TR> pair1(0,0,r1,&pv);
    shape.insert_pair(pair0);
    shape.insert_pair(pair1);
    const bool zero_initialize = true;
    shape.allocate(nullptr, zero_initialize);
    const Complex phase1 = std::polar(1.0,0.2);
    const std::map<ModuleBase::Vector3<int>,Complex> phase = {{r0,1.0}, {r1,phase1}};
    // Exercise borrowed DMK against the owning fold for every k/spin,
    // with and without finite-A phases. The source remains unchanged.
    using Density = module_dm::DensityMatrix<Complex, TR>;
    Density borrowed(&pv, channels, map.full_points, 2, channels, module_dm::DmkAllocation::None);
    Density owning(&pv, channels, map.full_points, 2);
    borrowed.init_dmr(shape);
    owning.init_dmr(shape);
    owning.get_dmk_vec() = state.dmk();
    const auto saved_dmk = state.dmk();
    const std::map<ModuleBase::Vector3<int>, Complex> empty_phase;
    for (int hybrid = 0; hybrid < 2; ++hybrid)
    {
        const auto& selected_phase = hybrid ? phase : empty_phase;
        for (int ik = 0; ik < 2; ++ik)
        {
            borrowed.cal_dmr_from_blocks(state.dmk(), selected_phase, ik);
            owning.cal_dmr_td(selected_phase, source.a_ha, ik);
            for (int spin = 1; spin <= channels; ++spin)
            {
                for (int ir = 0; ir < 2; ++ir)
                {
                    const auto* actual = borrowed.get_dmr_ptr(spin)->find_matrix(0, 0, ir, ir, 0);
                    const auto* expected = owning.get_dmr_ptr(spin)->find_matrix(0, 0, ir, ir, 0);
                    for (int row = 0; row < pv.get_row_size(); ++row)
                    {
                        for (int col = 0; col < pv.get_col_size(); ++col)
                        {
                            EXPECT_NEAR(std::abs(actual->get_value(row, col) - expected->get_value(row, col)), 0.0, 1e-14);
                        }
                    }
                }
            }
        }
    }
    EXPECT_TRUE(borrowed.get_dmk_vec().empty());
    EXPECT_EQ(state.dmk(), saved_dmk);
    ModuleRT::UnitaryDmrWorkspace<TR> workspace(ModuleRT::UnitaryStateLayer::Trial, channels);
    const auto& first = workspace.refresh(state, pv, shape, phase);
    ASSERT_TRUE(first.is_dmr_ready());
    const std::size_t generation = workspace.allocation_generation();
    const auto verify = [&pv,&dense,channels](const module_dm::DensityMatrix<Complex,TR>& result,
                                            const double factor, const Complex r_phase) {
        for (int spin = 1; spin <= channels; ++spin)
        {
            for (int r = 0; r < 2; ++r)
            {
                const auto* matrix = result.get_dmr_ptr(spin)->find_matrix(0,0,r,r,0);
                ASSERT_NE(matrix, nullptr);
                const Complex multiplier = r == 0 ? Complex(1.0) : std::cos(ModuleBase::PI / 4.0) * r_phase;
                for (int row = 0; row < pv.get_row_size(); ++row)
                {
                    for (int col = 0; col < pv.get_col_size(); ++col)
                    {
                        const int global_row = pv.local2global_row(row);
                        const int global_col = pv.local2global_col(col);
                        const Complex value = factor * 0.25 * spin * multiplier * dense[global_row + 2 * global_col];
                        const TR expected = expected_value<TR>(value);
                        EXPECT_NEAR(std::abs(as_complex(matrix->get_value(row,col)) - as_complex(expected)), 0.0, 1e-12);
                    }
                }
            }
        }
    };
    verify(first, 1.0, phase1);
    ModuleRT::UnitaryDmrWorkspace<TR> streamed(ModuleRT::UnitaryStateLayer::Trial, channels);
    ModuleSymmetry::RestorationWorkCounts streamed_work;
    const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberProducer produce =
        [&](const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberConsumer& consume) {
            sewing.visit_unitary_dm_blocks(kv, map, dmk, pv, consume, streamed_work);
        };
    EXPECT_NO_THROW(ModuleRT::validate_unitary_density_source(weights, source, 1, channels, 2,
        sewing.get_sewing_generation(), pv));
    ModuleRT::UnitaryDensitySourceValidator validator;
    EXPECT_NO_THROW(validator.validate(weights, source, 1, channels, 2, source.sewing_generation, pv));
    EXPECT_NO_THROW(validator.validate(weights, source, 1, channels, 2, source.sewing_generation, pv));
    auto changed_weights = weights;
    changed_weights(0, 0) += 0.1;
    EXPECT_NO_THROW(validator.validate(changed_weights, source, 1, channels, 2, source.sewing_generation, pv));
    EXPECT_NO_THROW(validator.validate(weights, source, 1, channels, 2, source.sewing_generation, pv));
    auto invalid_source = source;
    invalid_source.layer = ModuleRT::UnitaryStateLayer::Accepted;
    EXPECT_THROW(validator.validate(weights, invalid_source, 1, channels, 2, source.sewing_generation, pv), std::invalid_argument);
    auto bad_weights = weights;
    bad_weights(0, 0) = -1.0;
    EXPECT_THROW(ModuleRT::validate_unitary_density_source(bad_weights, source, 1, channels, 2,
        sewing.get_sewing_generation(), pv), std::invalid_argument);
    int comm_size = 0;
    int comm_rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), comm_size, comm_rank);
    if (comm_size > 1)
    {
        bad_weights = weights;
        if (comm_rank == 0) { bad_weights(0, 0) += 0.1; }
        EXPECT_THROW(ModuleRT::validate_unitary_density_source(bad_weights, source, 1, channels, 2,
            sewing.get_sewing_generation(), pv), std::invalid_argument);
        EXPECT_THROW(validator.validate(bad_weights, source, 1, channels, 2,
            source.sewing_generation, pv), std::invalid_argument);
        EXPECT_NO_THROW(validator.validate(weights, source, 1, channels, 2,
            source.sewing_generation, pv));
        const int inconsistent_channels = comm_rank == 0 ? 3 - channels : channels;
        EXPECT_THROW(streamed.refresh_stream(source, map.full_points, inconsistent_channels,
            pv, shape, phase, produce), std::invalid_argument);
        auto inconsistent_points = map.full_points;
        if (comm_rank == 0) { inconsistent_points.push_back({0.3, 0, 0}); }
        EXPECT_THROW(streamed.refresh_stream(source, inconsistent_points, channels,
            pv, shape, phase, produce), std::invalid_argument);
    }
    const auto& streamed_view = streamed.refresh_stream(source, map.full_points, channels, pv, shape, phase, produce);
    EXPECT_TRUE(streamed_view.get_dmk_vec().empty());
    verify(streamed_view, 1.0, phase1);
    {
        auto accepted_source = source;
        accepted_source.layer = ModuleRT::UnitaryStateLayer::Accepted;
        accepted_source.source_version = 10;
        const std::vector<std::vector<Complex>> coefficients(channels, local(identity));
        const auto accepted_state = ModuleRT::restore_static_unitary_state(
            sewing, kv, map, weights, coefficients, dmk, accepted_source, pv, coefficient_layout);
        ModuleRT::UnitaryDmrWorkspace<TR> accepted(ModuleRT::UnitaryStateLayer::Accepted, channels);
        const auto inconsistent_version = comm_rank == 0 ? 2UL : 1UL;
        EXPECT_FALSE(accepted.try_accept_trial(streamed, inconsistent_version, accepted_state, pv, shape, phase));
        auto wrong_phase = phase;
        wrong_phase[r1] = std::conj(phase1);
        EXPECT_FALSE(accepted.try_accept_trial(streamed, source.source_version, accepted_state, pv, shape, wrong_phase));
        EXPECT_THROW(accepted.accepted_values(accepted_source), std::logic_error);
        EXPECT_TRUE(accepted.try_accept_trial(streamed, source.source_version, accepted_state, pv, shape, phase));
        EXPECT_EQ(&accepted.accepted_values(accepted_source), &streamed_view);
        verify(accepted.accepted_values(accepted_source), 1.0, phase1);
        EXPECT_FALSE(accepted.try_accept_trial(streamed, source.source_version, accepted_state, pv, shape, phase));
        ++accepted_source.scf_iteration;
        EXPECT_THROW(accepted.accepted_values(accepted_source), std::logic_error);
    }
    const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberProducer incomplete =
        [&](const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberConsumer& consume) { consume(0, local(dense)); };
    EXPECT_THROW(streamed.refresh_stream(source, map.full_points, channels, pv, shape, phase, incomplete), std::invalid_argument);
    EXPECT_THROW(streamed.identity(), std::logic_error);
    auto invalid_points = map.full_points;
    invalid_points[0].x = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(streamed.refresh_stream(source, invalid_points, channels, pv, shape, phase, produce), std::invalid_argument);
    const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberProducer duplicate =
        [&](const typename ModuleRT::UnitaryDmrWorkspace<TR>::MemberConsumer& consume) {
            consume(0, local(dense)); consume(0, local(dense));
        };
    EXPECT_THROW(streamed.refresh_stream(source, map.full_points, channels, pv, shape, phase, duplicate), std::invalid_argument);
    if (channels == 1)
    {
        using Workspace = ModuleRT::UnitaryDmrWorkspace<TR>;
        Workspace accepted(ModuleRT::UnitaryStateLayer::Accepted, channels);
        auto endpoint = source;
        endpoint.layer = ModuleRT::UnitaryStateLayer::Accepted;
        endpoint.source_version = 10;
        const typename Workspace::Source live{map, weights, dmk};
        const auto record = [&]() {
            streamed.refresh_retained(source, 9, live, pv, shape, phase, produce);
        };
        const auto take = [&]() {
            return accepted.try_accept_retained(streamed, source.source_version, endpoint,
                live, pv, coefficient_layout, shape, phase);
        };
        record();
        EXPECT_THROW(streamed.refresh_retained(source, 9, live, pv, shape, phase, incomplete), std::invalid_argument);
        EXPECT_FALSE(take());
        record();
        if (comm_rank == 0) { std::swap(map.restoration_indices[0], map.restoration_indices[1]); }
        EXPECT_FALSE(take());
        if (comm_rank == 0) { std::swap(map.restoration_indices[0], map.restoration_indices[1]); }
        record();
        if (comm_rank == 0) { weights(0, 0) += 0.25; }
        EXPECT_FALSE(take());
        if (comm_rank == 0) { weights(0, 0) -= 0.25; }
        record();
        const auto original = dmk;
        if (!dmk[0].empty()) { dmk[0][0] += 1.0; }
        EXPECT_FALSE(take());
        dmk = original;
        record();
        endpoint.a_ha.x += 0.125;
        EXPECT_FALSE(take());
        endpoint.a_ha.x -= 0.125;
        record();
        ++endpoint.source_version;
        EXPECT_FALSE(take());
        --endpoint.source_version;
        record();
        auto restored = take();
        ASSERT_TRUE(restored);
        EXPECT_FALSE(take());
        EXPECT_EQ(restored->dmk(), state.dmk());
        EXPECT_EQ(restored->weights()(0, 0), weights(0, 0) / 2);
        EXPECT_TRUE(restored->coefficients().empty());
        EXPECT_EQ(restored->restored_dm_gemm_calls(), 0U);
        verify(accepted.accepted_values(endpoint), 1.0, phase1);
        const typename Workspace::MemberProducer reversed =
            [&](const typename Workspace::MemberConsumer& consume) {
                auto scratch = original[0];
                consume(1, scratch);
                for (auto& x : scratch) { x = -x; }
                consume(0, scratch);
            };
        streamed.refresh_retained(source, 9, live, pv, shape, phase, reversed);
        Workspace other(ModuleRT::UnitaryStateLayer::Accepted, channels);
        auto ordered = other.try_accept_retained(streamed, source.source_version, endpoint,
            live, pv, coefficient_layout, shape, phase);
        ASSERT_TRUE(ordered);
        EXPECT_EQ(ordered->dmk().at(1), original[0]);
        auto opposite = original[0];
        for (auto& x : opposite) { x = -x; }
        EXPECT_EQ(ordered->dmk().at(0), opposite);
        EXPECT_EQ(restored->dmk(), state.dmk());
        verify(accepted.accepted_values(endpoint), 1.0, phase1);
    }

    for (auto& block : dmk) { for (auto& value : block) { value *= 3.0; } }
    source.source_version = 2;
    const auto changed = ModuleRT::restore_static_unitary_state(
        sewing, kv, map, weights, no_coefficients, dmk, source, pv, coefficient_layout);
    const auto& updated = workspace.refresh(changed, pv, shape, phase);
    EXPECT_EQ(workspace.allocation_generation(), generation);
    EXPECT_EQ(workspace.identity().source_version, 2U);
    verify(updated, 3.0, phase1); // no history accumulation on allocation hit
    source.source_version = 3;
    source.a_ha.y = 0.4;
    const auto phase_changed_state = ModuleRT::restore_static_unitary_state(
        sewing, kv, map, weights, no_coefficients, dmk, source, pv, coefficient_layout);
    const Complex phase2 = std::polar(1.0,0.4);
    const std::map<ModuleBase::Vector3<int>,Complex> new_phase = {{r0,1.0}, {r1,phase2}};
    const auto& phase_updated = workspace.refresh(phase_changed_state, pv, shape, new_phase);
    EXPECT_EQ(workspace.allocation_generation(), generation);
    verify(phase_updated, 3.0, phase2);
    const std::map<ModuleBase::Vector3<int>,Complex> missing = {{r0,1.0}};
    EXPECT_THROW(workspace.refresh(changed, pv, shape, missing), std::invalid_argument);
    const ModuleBase::Vector3<int> r2(2,2,0);
    hamilt::AtomPair<TR> pair2(0,0,r2,&pv);
    hamilt::HContainer<TR> same_size_other_ijr(&pv);
    same_size_other_ijr.insert_pair(pair0);
    same_size_other_ijr.insert_pair(pair2);
    same_size_other_ijr.allocate(nullptr, zero_initialize);
    EXPECT_EQ(same_size_other_ijr.get_nnr(), shape.get_nnr());
    const std::map<ModuleBase::Vector3<int>,Complex> other_phase = {{r0,1.0}, {r2,1.0}};
    workspace.refresh(changed, pv, same_size_other_ijr, other_phase);
    EXPECT_GT(workspace.allocation_generation(), generation);
    shape.insert_pair(pair2);
    shape.allocate(nullptr, zero_initialize);
    auto expanded_phase = phase;
    expanded_phase[r2] = 1.0;
    workspace.refresh(changed, pv, shape, expanded_phase);
    EXPECT_GT(workspace.allocation_generation(), generation);
    ModuleRT::UnitaryDmrWorkspace<TR> accepted(ModuleRT::UnitaryStateLayer::Accepted, channels);
    EXPECT_THROW(accepted.refresh(changed, pv, shape, expanded_phase), std::invalid_argument);
    // A consistent two-band Cholesky factor of the original dense DMK.
    const double root2 = std::sqrt(2.0);
    const Complex lower = Complex(0.3,-0.2) / root2; // conj-first DMK convention
    const std::vector<Complex> coefficients = {root2, lower, 0.0, std::sqrt(1.0 - std::norm(lower))};
    const std::vector<std::vector<Complex>> accepted_coefficients(channels, local(coefficients));
    auto original_dmk = dmk;
    for (auto& block : original_dmk) { for (auto& value : block) { value /= 3.0; } }
    auto accepted_source = source;
    accepted_source.layer = ModuleRT::UnitaryStateLayer::Accepted;
    accepted_source.source_version = 4;
    accepted_source.a_ha.y = 0.2;
    const auto accepted_state = ModuleRT::restore_static_unitary_state(
        sewing, kv, map, weights, accepted_coefficients, original_dmk, accepted_source, pv, coefficient_layout);
    auto accepted_phase = expanded_phase;
    accepted_phase[r2] = std::polar(1.0,0.4);
    const auto& accepted_view = accepted.refresh(accepted_state, pv, shape, accepted_phase);
    verify(accepted_view, 1.0, phase1);
    workspace.refresh(changed, pv, shape, expanded_phase);
    verify(accepted_view, 1.0, phase1); // separate owner remains unchanged
    EXPECT_EQ(accepted.identity().source_version, 4U);
    const int representative_count = 1;
    module_dm::DensityMatrix<Complex,TR> target(&pv, channels, map.representative_points,
                                               representative_count, channels);
    target.init_dmr(shape);
    if (channels == 1)
    {
        module_dm::DensityMatrix<Complex,TR> spinor(&pv, 1, map.representative_points, representative_count, 4);
        spinor.init_dmr(shape);
        const auto& graph = *spinor.get_dmr_ptr(1);
        std::vector<TR> packed(graph.get_nnr(), TR(0.125));
        EXPECT_FALSE(spinor.is_dmr_ready());
        EXPECT_THROW(spinor.import_zone_dmr(packed, *target.get_dmr_ptr(1), pv), std::invalid_argument);
        EXPECT_FALSE(spinor.is_dmr_ready());
        spinor.import_zone_dmr(packed, graph, pv);
        EXPECT_TRUE(spinor.is_dmr_ready());
        for (std::size_t i = 0; i < packed.size(); ++i)
        {
            EXPECT_EQ(graph.get_wrapper()[i], TR(0.125));
        }
        packed.push_back(TR(0.5));
        EXPECT_THROW(spinor.import_zone_dmr(packed, graph, pv), std::invalid_argument);
    }
    target.get_dmk_vec() = original_dmk;
    const auto preserved_dmk = target.get_dmk_vec();
    EXPECT_FALSE(target.is_dmr_ready());
    target.import_dmr_values(accepted_view, pv);
    EXPECT_TRUE(target.is_dmr_ready());
    EXPECT_EQ(target.get_dmk_vec(), preserved_dmk);
    EXPECT_EQ(target.get_dmk_nks(), channels);
    verify(target, 1.0, phase1);
    module_dm::DensityMatrix<Complex,TR> unready(&pv, channels, map.representative_points,
                                                representative_count, channels);
    unready.init_dmr(shape);
    EXPECT_THROW(target.import_dmr_values(unready, pv), std::invalid_argument);
    verify(target, 1.0, phase1); // rejected imports do not partly replace values
    hamilt::HContainer<TR> shifted_shape(1);
    shifted_shape.set_paraV(&pv);
    const int shifted_rows[] = {1, 1 + pv.get_row_size()};
    const int original_columns[] = {0, pv.get_col_size()};
    const auto& original_pair = shape.get_atom_pair(0);
    for (std::size_t ir = 0; ir < original_pair.get_R_size(); ++ir)
    {
        const int r_index = ir;
        const auto r = original_pair.get_R_index(r_index);
        hamilt::AtomPair<TR> shifted(0, 0, r.x, r.y, r.z, shifted_rows, original_columns, 1);
        shifted.set_paraV(&pv);
        shifted_shape.insert_pair(shifted);
    }
    shifted_shape.allocate(nullptr, true);
    EXPECT_EQ(shifted_shape.get_nnr(), shape.get_nnr());
    EXPECT_EQ(shifted_shape.get_ijr_info(), shape.get_ijr_info());
    module_dm::DensityMatrix<Complex,TR> shifted_target(&pv, channels, map.representative_points,
                                                      representative_count, channels);
    shifted_target.init_dmr(shifted_shape);
    EXPECT_THROW(shifted_target.import_dmr_values(accepted_view, pv), std::invalid_argument);
    EXPECT_THROW(workspace.refresh(changed, pv, shifted_shape, expanded_phase), std::invalid_argument);
    auto* source_values = accepted_view.get_dmr_ptr(1)->get_wrapper();
    const TR original_value = source_values[0];
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0)
    {
        source_values[0] = std::numeric_limits<double>::quiet_NaN();
    }
    EXPECT_THROW(target.import_dmr_values(accepted_view, pv), std::invalid_argument);
    source_values[0] = original_value;
    verify(target, 1.0, phase1);
    if (channels == 2)
    {
        const auto count = target.get_dmr_ptr(1)->get_nnr();
        const auto* up_pointer = target.get_dmr_ptr(1)->get_wrapper();
        const auto* down_pointer = target.get_dmr_ptr(2)->get_wrapper();
        const std::vector<TR> up(up_pointer, up_pointer + count);
        const std::vector<TR> down(down_pointer, down_pointer + count);
        target.switch_dmr(1);
        const auto* total = target.get_dmr_ptr(1)->get_wrapper();
        for (std::size_t i = 0; i < count; ++i)
        {
            EXPECT_NEAR(std::abs(as_complex(total[i]) - as_complex(up[i] + down[i])), 0.0, 1e-12);
        }
        EXPECT_THROW(target.import_dmr_values(accepted_view, pv), std::invalid_argument);
        target.switch_dmr(0);
        verify(target, 1.0, phase1);
    }
    workspace.invalidate();
    EXPECT_THROW(workspace.identity(), std::logic_error);
}
}

TEST(UnitaryDmrWorkspace, ComplexOnceOnlyPhaseAndAllocationReuse) { check_workspace<Complex>(1); }
TEST(UnitaryDmrWorkspace, RealDensityUsesSameFoldAndNoHistory) { check_workspace<double>(1); }
TEST(UnitaryDmrWorkspace, IndependentSpinChannels) { check_workspace<Complex>(2); }

namespace
{
void check_production_dm_reconstruction(const int channels, const bool invalid_sources)
{
    Parallel_Orbitals pv;
    pv.init(2,2,1,MPI_COMM_WORLD);
    const int basis = 2;
    const int bands = 2;
    const int local_rows = pv.get_row_size();
    pv.set_desc_wfc_Eij(basis, bands, local_rows);
    Parallel_2D coefficient_layout;
    coefficient_layout.set(basis,bands,1,pv.blacs_ctxt);
    const auto local = [&pv](const std::vector<Complex>& dense) {
        std::vector<Complex> result(pv.get_local_size());
        for (int col = 0; col < 2; ++col)
        {
            for (int row = 0; row < 2; ++row)
            {
                if (pv.in_this_processor(row,col))
                {
                    const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                    result[index] = dense[row + 2 * col];
                }
            }
        }
        return result;
    };
    const double q = 1.0 / std::sqrt(2.0);
    const std::vector<Complex> c = {q, Complex(0,q), Complex(0,q), q};
    const std::vector<Complex> m = {0.0, Complex(0,1), 1.0, 0.0};
    const std::vector<Complex> identity = {1.0,0.0,0.0,1.0};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0,local(identity)}, {1,local(m)}}}, {{0}}, 2, channels);
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(channels);
    kv.set_nkstot(channels);
    for (int spin = 0; spin < channels; ++spin) { kv.ik2iktot.push_back(spin); }
    kv.kstars = {{{0,{0.125,0,0.25}}, {1,{-0.125,0,0.25}}}};
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-0.125,0,0.25}, {0.125,0,0.25}};
    map.full_weights = {0.5,0.5};
    map.representative_points = {{0.125,0,0.25}};
    map.representative_indices = {0,0};
    map.member_operations = {1,0};
    map.restoration_indices = {1,0};
    map.star_sizes = {2};
    map.permitted_operations = {0,1};
    const bool k_first = true;
    const int local_bands = coefficient_layout.get_col_size();
    psi::Psi<Complex> source_psi(channels,local_bands,local_rows,local_rows,k_first);
    const auto local_c = local(c);
    for (int spin = 0; spin < channels; ++spin)
    {
        source_psi.fix_k(spin);
        std::copy(local_c.begin(), local_c.end(), source_psi.get_pointer());
    }
    ModuleBase::matrix weights(channels,bands);
    for (int spin = 0; spin < channels; ++spin)
    {
        weights(spin,0) = 0.7 - 0.1 * spin;
        weights(spin,1) = 0.2 + 0.1 * spin;
    }
    const int nk_rep = 1;
    module_dm::DensityMatrix<Complex,double> rep_dm(&pv,channels,map.representative_points,nk_rep,channels);
    module_dm::dm_from_psi(&pv,weights,source_psi,rep_dm);
    const std::vector<std::vector<Complex>> rep_coefficients(channels,local_c);
    ModuleRT::UnitaryStateIdentity source;
    source.layer = ModuleRT::UnitaryStateLayer::Accepted;
    source.sewing_generation = sewing.get_sewing_generation();
    const auto state = ModuleRT::restore_static_unitary_state(
        sewing,kv,map,weights,rep_coefficients,rep_dm.get_dmk_vec(),source,pv,coefficient_layout);
    const auto full_psi = ModuleRT::make_unitary_psi(state,pv,coefficient_layout);
    const int nk_full = 2;
    module_dm::DensityMatrix<Complex,double> actual_full_dm(&pv,channels,map.full_points,nk_full,channels);
    module_dm::dm_from_psi(&pv,state.weights(),*full_psi,actual_full_dm);
    const auto& actual = actual_full_dm.get_dmk_vec();
    ASSERT_EQ(actual.size(), state.dmk().size());
    for (std::size_t k = 0; k < actual.size(); ++k)
    {
        for (std::size_t i = 0; i < actual[k].size(); ++i)
        {
            EXPECT_NEAR(std::abs(actual[k][i] - state.dmk()[k][i]), 0.0, 1e-12);
        }
    }
    if (!invalid_sources) { return; }
    const bool injecting_rank = pv.get_coord_row() == 0 && pv.get_coord_col() == 0;
    auto invalid_dm = rep_dm.get_dmk_vec();
    if (injecting_rank) { invalid_dm[0][0] = Complex(std::numeric_limits<double>::quiet_NaN(),0.0); }
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(
        sewing,kv,map,weights,rep_coefficients,invalid_dm,source,pv,coefficient_layout), std::invalid_argument);
    auto invalid_coefficients = rep_coefficients;
    if (injecting_rank) { invalid_coefficients[0][0] = Complex(0.0,std::numeric_limits<double>::infinity()); }
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(
        sewing,kv,map,weights,invalid_coefficients,rep_dm.get_dmk_vec(),source,pv,coefficient_layout), std::invalid_argument);
    auto stale_source = source;
    if (injecting_rank) { ++stale_source.sewing_generation; }
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(
        sewing,kv,map,weights,rep_coefficients,rep_dm.get_dmk_vec(),stale_source,pv,coefficient_layout), std::invalid_argument);
    auto invalid_weights = weights;
    if (injecting_rank) { invalid_weights(0,0) = -0.1; }
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(
        sewing,kv,map,invalid_weights,rep_coefficients,rep_dm.get_dmk_vec(),source,pv,coefficient_layout), std::invalid_argument);
}
}
TEST(UnitaryStoredDm, ActualProducerMatchesRestoredWavefunctions) { check_production_dm_reconstruction(1,false); }
TEST(UnitaryStoredDm, ActualProducerWithFractionalSpinWeights) { check_production_dm_reconstruction(2,false); }
TEST(UnitaryStoredDm, NonfiniteSourcesRejectedCollectively) { check_production_dm_reconstruction(2,true); }

TEST(UnitaryStoredDm, InsulatingBerryChecksActualOccupationsNotBandCount)
{
    ModuleBase::matrix weights(4,3);
    const std::vector<double> wk = {.2,.8,.2,.8};
    for (int point = 0; point < 4; ++point) { weights(point,0) = wk[point]; }
    const auto valid = [&](const int spin) {
        return ModuleRT::valid_insulating_berry_weights(weights,wk,2.0,spin,1e-12);
    };
    EXPECT_TRUE(valid(1));
    EXPECT_TRUE(valid(2));
    weights(2,0) *= .9;
    EXPECT_FALSE(valid(2)); // one spin channel fractional
    weights(2,0) = wk[2];
    weights(1,0) = 0;
    weights(1,2) = wk[1];
    EXPECT_FALSE(valid(1)); // excited non-prefix occupation
    weights(1,0) = wk[1];
    weights(1,2) = 1e-300;
    EXPECT_FALSE(valid(1)); // even positive tiny tails are not insulating input
    weights(1,2) = 0;
    EXPECT_FALSE(ModuleRT::valid_insulating_berry_weights(weights,wk,1.5,1,1e-12));
    EXPECT_FALSE(ModuleRT::valid_insulating_berry_weights(weights,wk,8,1,1e-12));
    const std::vector<double> short_wk = {.2};
    EXPECT_FALSE(ModuleRT::valid_insulating_berry_weights(weights,short_wk,2,1,1e-12));
    weights(0,0) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(valid(1));
}

TEST(UnitaryStoredDm, UnacceptedScfCannotAdvanceChronologicalEndpoint)
{
    Parallel_2D layout;
    layout.init(2,2,1,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(),size,rank);
    EXPECT_NO_THROW(ModuleRT::require_unitary_scf_progress(false,false,1,3,layout));
    EXPECT_NO_THROW(ModuleRT::require_unitary_scf_progress(false,false,2,3,layout));
    EXPECT_NO_THROW(ModuleRT::require_unitary_scf_progress(true,false,3,3,layout));
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,false,3,3,layout), std::runtime_error);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,false,4,3,layout), std::runtime_error);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,true,1,3,layout), std::runtime_error);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,false,1,1,layout), std::runtime_error);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,false,0,3,layout), std::invalid_argument);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(true,false,1,0,layout), std::invalid_argument);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(false,rank==0,1,3,layout), std::runtime_error);
    EXPECT_THROW(ModuleRT::require_unitary_scf_progress(true,false,rank==0 ? 0 : 1,3,layout), std::invalid_argument);
    if (size > 1)
    { EXPECT_THROW(ModuleRT::require_unitary_scf_progress(rank==0,false,1,3,layout), std::logic_error); }
}

TEST(UnitaryStoredDm, ExxOuterLoopRestartsWithoutAcceptingAnEndpoint)
{
    Parallel_2D layout;
    layout.init(2, 2, 1, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    EXPECT_FALSE(ModuleRT::unitary_exx_outer_restart(true, 1, 1, false, 3, layout));
    EXPECT_FALSE(ModuleRT::unitary_exx_outer_restart(true, 3, 3, true, 3, layout));
    EXPECT_TRUE(ModuleRT::unitary_exx_outer_restart(true, 2, 0, false, 3, layout));
    EXPECT_TRUE(ModuleRT::unitary_exx_outer_restart(true, 3, 0, false, 3, layout));
    EXPECT_THROW(ModuleRT::unitary_exx_outer_restart(false, 2, 0, false, 3, layout), std::invalid_argument);
    EXPECT_THROW(ModuleRT::unitary_exx_outer_restart(true, 2, 0, true, 3, layout), std::invalid_argument);
    EXPECT_THROW(ModuleRT::unitary_exx_outer_restart(true, 0, 0, false, 3, layout), std::invalid_argument);
    EXPECT_THROW(ModuleRT::unitary_exx_outer_restart(true, 4, 0, false, 3, layout), std::invalid_argument);
    if (size > 1)
    {
        const int next = rank == 0 ? 0 : 1;
        EXPECT_THROW(ModuleRT::unitary_exx_outer_restart(true, 2, next, false, 3, layout), std::logic_error);
    }
}

TEST(UnitaryStoredDm, RestrictedBasicConsumersDoNotAdmitUnadaptedBackends)
{
    Input_para input;
    input.td_kpoint_symmetry = true;
    input.cal_force = true;
    input.berry_phase = true;
    input.out_current = 2;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,true), nullptr);
    input.dft_plus_u = 2;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.dft_plus_u = 0;
    input.deepks_scf = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.deepks_scf = false;
    input.rdmft = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.rdmft = false;
    input.sc_mag_switch = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.sc_mag_switch = false;
    input.cal_stress = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.cal_stress = false;
    input.mdp.md_restart = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.mdp.md_restart = false;
    input.init_wfc = "file";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.init_wfc = "atomic";
    input.out_freq_td = 1;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.out_freq_td = 0;
    input.out_dipole = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.out_dipole = false;
    input.out_current = 1;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.out_current = 3;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    input.td_kpoint_symmetry = false;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input,true), nullptr); // legacy choices untouched
    input.td_fixed_sewing_frame = true;
    input.out_current = 1;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,true), nullptr);
    input.cal_stress = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input,false), nullptr);
}


TEST(UnitaryDmrWorkspace, DISABLED_SyntheticBlockStreamDmrBenchmark)
{
    const auto setting = [](const char* name, const int fallback) {
        const char* value = std::getenv(name);
        return value ? std::atoi(value) : fallback;
    };
    const int n = setting("ABACUS_RESTORE_BENCH_BASIS", 436);
    const int reps = setting("ABACUS_RESTORE_BENCH_REPS", 84);
    const int extra = setting("ABACUS_RESTORE_BENCH_EXTRA", 56);
    const int repeats = setting("ABACUS_RESTORE_BENCH_REPEATS", 2);
    ASSERT_GT(n, 0);
    ASSERT_GT(reps, 0);
    ASSERT_GE(extra, 0);
    ASSERT_LE(extra, reps);
    ASSERT_GT(repeats, 0);
    const int full_nk = reps + extra;
    Parallel_Orbitals layout;
    layout.init(n, n, 1, MPI_COMM_WORLD);
    const int atoms = std::min(n, 28);
    std::vector<int> trace(atoms);
    for (int atom = 0; atom < atoms; ++atom) { trace[atom] = atom * n / atoms; }
    layout.set_atomic_trace(trace.data(), atoms, n);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    const auto local_matrix = [&](const std::vector<Complex>& dense) {
        std::vector<Complex> result(layout.get_local_size());
        for (int col = 0; col < layout.get_col_size(); ++col)
        {
            for (int row = 0; row < layout.get_row_size(); ++row)
            {
                result[row + col * layout.get_row_size()]
                    = dense[layout.local2global_row(row) + n * layout.local2global_col(col)];
            }
        }
        return result;
    };
    std::vector<Complex> identity(n * n, 0.0);
    std::vector<Complex> rotation(n * n, 0.0);
    std::vector<Complex> q(n * n);
    for (int col = 0; col < n; ++col)
    {
        identity[col + n * col] = 1.0;
        for (int row = 0; row < n; ++row)
        {
            const int difference = row - col;
            q[row + n * col] = std::polar(std::exp(-std::abs(difference) / 20.0), 0.01 * difference);
        }
    }
    for (int begin = 0, shell = 0; begin < n; ++shell)
    {
        const int width = std::min(shell % 2 == 0 ? 3 : 5, n - begin);
        const double normalization = 1.0 / std::sqrt(static_cast<double>(width));
        for (int col = 0; col < width; ++col)
        {
            for (int row = 0; row < width; ++row)
            {
                const double angle = 2.0 * ModuleBase::PI * row * col / width + 0.17 * row;
                rotation[begin + row + n * (begin + col)] = std::polar(normalization, angle);
            }
        }
        begin += width;
    }
    const auto local_q = local_matrix(q);
    const auto local_i = local_matrix(identity);
    const auto local_m = local_matrix(rotation);
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(reps);
    kv.set_nkstot(reps);
    K_Vectors::UnitaryStarMap map;
    map.permitted_operations = {0, 1};
    ModuleSymmetry::SewingMatrices matrices(reps);
    std::vector<std::vector<Complex>> representative_q;
    for (int rep = 0; rep < reps; ++rep)
    {
        const ModuleBase::Vector3<double> point((rep + 1.0) / (2 * reps + 1.0), 0.13, 0.07);
        const int star_size = rep < extra ? 2 : 1;
        kv.ik2iktot.push_back(rep);
        kv.kstars.push_back({{0, point}});
        if (star_size == 2) { kv.kstars.back()[1] = point * -1.0; }
        map.representative_points.push_back(point);
        map.star_sizes.push_back(star_size);
        matrices[rep][0] = local_i;
        if (star_size == 2) { matrices[rep][1] = local_m; }
        representative_q.push_back(local_q);
        for (auto& value : representative_q.back()) { value *= static_cast<double>(star_size) / full_nk; }
        for (int operation = 0; operation < star_size; ++operation)
        {
            map.full_points.push_back(operation == 0 ? point : point * -1.0);
            map.full_weights.push_back(1.0 / full_nk);
            map.representative_indices.push_back(rep);
            map.member_operations.push_back(operation);
            map.restoration_indices.push_back(map.restoration_indices.size());
        }
    }
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing(matrices, {}, 2, 1);
    hamilt::HContainer<Complex> shape(&layout);
    const ModuleBase::Vector3<int> translations[] = {{0, 0, 0}, {1, 1, 0}, {-1, -1, 0}};
    for (int first = 0; first < atoms; ++first)
    {
        for (int second = 0; second < atoms; ++second)
        {
            if (layout.is_invalid_atom_pair(first, second)) { continue; }
            for (const auto& r : translations)
            {
                hamilt::AtomPair<Complex> pair(first, second, r, &layout);
                shape.insert_pair(pair);
            }
        }
    }
    shape.allocate(nullptr, true);
    std::map<ModuleBase::Vector3<int>, Complex> phase;
    for (const auto& r : translations) { phase[r] = std::polar(1.0, 0.07 * r.x + 0.03 * r.y); }
    module_dm::DensityMatrix<Complex, Complex> dense_owner(&layout, 1, map.full_points, full_nk, 1);
    dense_owner.init_dmr(shape);
    ModuleRT::UnitaryDmrWorkspace<Complex> streamed(ModuleRT::UnitaryStateLayer::Trial, 1);
    ModuleRT::UnitaryStateIdentity identity_source;
    identity_source.source_version = 1;
    identity_source.sewing_generation = sewing.get_sewing_generation();
    identity_source.a_ha = {0.07, 0.03, 0};
    ModuleSymmetry::RestorationWorkCounts work;
    const ModuleRT::UnitaryDmrWorkspace<Complex>::MemberProducer producer =
        [&](const ModuleRT::UnitaryDmrWorkspace<Complex>::MemberConsumer& consume) {
            sewing.visit_unitary_dm_blocks(kv, map, representative_q, layout, consume, work);
        };
    dense_owner.get_dmk_vec() = sewing.restore_unitary_dm_full_order(kv, map, representative_q, layout);
    dense_owner.cal_dmr_td(phase, identity_source.a_ha, -1);
    const auto& stream_view = streamed.refresh_stream(identity_source, map.full_points, 1, layout, shape, phase, producer);
    ASSERT_TRUE(stream_view.get_dmk_vec().empty());
    double max_abs_error = 0.0;
    double max_reference = 0.0;
    const auto* reference = dense_owner.get_dmr_ptr(1);
    const auto* actual = stream_view.get_dmr_ptr(1);
    ASSERT_EQ(actual->get_nnr(), reference->get_nnr());
    for (int element = 0; element < reference->get_nnr(); ++element)
    {
        max_abs_error = std::max(max_abs_error,
            std::abs(actual->get_wrapper()[element] - reference->get_wrapper()[element]));
        max_reference = std::max(max_reference, std::abs(reference->get_wrapper()[element]));
    }
    Parallel_Reduce::reduce_max(max_abs_error);
    Parallel_Reduce::reduce_max(max_reference);
    const double relative_error = max_abs_error / std::max(max_reference, 1e-300);
    ASSERT_LT(max_abs_error, 1e-12);
    ASSERT_LT(relative_error, 1e-12);
    const auto measure = [&](const bool use_stream) {
        double total = 0.0;
        for (int repeat = 0; repeat < repeats; ++repeat)
        {
            const auto start = std::chrono::steady_clock::now();
            if (use_stream)
            {
                streamed.refresh_stream(identity_source, map.full_points, 1, layout, shape, phase, producer);
            }
            else
            {
                dense_owner.get_dmk_vec() = sewing.restore_unitary_dm_full_order(kv, map, representative_q, layout);
                dense_owner.cal_dmr_td(phase, identity_source.a_ha, -1);
            }
            const auto end = std::chrono::steady_clock::now();
            double elapsed = std::chrono::duration<double>(end - start).count();
            Parallel_Reduce::reduce_max(elapsed);
            total += elapsed;
        }
        return total / repeats;
    };
    const double dense_seconds = measure(false);
    const double stream_seconds = measure(true);
    if (rank == 0)
    {
        std::cout << "SyntheticBlockStreamDmrBenchmark basis=" << n << " ranks=" << size
                  << " representatives=" << reps << " full_members=" << full_nk
                  << " translations=3 repeats=" << repeats << " max_abs_error=" << max_abs_error
                  << " relative_error=" << relative_error << " dense_seconds=" << dense_seconds
                  << " stream_seconds=" << stream_seconds << " ratio=" << dense_seconds / stream_seconds
                  << " q_gathers=" << work.representative_gathers
                  << " nonzeros=" << work.sewing_nonzeros
                  << " density_scratch_complex=" << work.peak_density_elements << std::endl;
    }
}
