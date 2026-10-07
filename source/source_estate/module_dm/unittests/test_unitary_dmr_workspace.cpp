#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <gtest/gtest.h>
#include <cmath>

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
    ModuleRT::UnitaryDmrWorkspace<TR> workspace(ModuleRT::UnitaryStateLayer::Trial);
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
    ModuleRT::UnitaryDmrWorkspace<TR> accepted(ModuleRT::UnitaryStateLayer::Accepted);
    EXPECT_THROW(accepted.refresh(changed, pv, shape, expanded_phase), std::invalid_argument);
    // A consistent two-band Cholesky factor of the original dense DMK.
    const double root2 = std::sqrt(2.0);
    const Complex lower = Complex(0.3,0.2) / root2;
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
    workspace.invalidate();
    EXPECT_THROW(workspace.identity(), std::logic_error);
}
}

TEST(UnitaryDmrWorkspace, ComplexOnceOnlyPhaseAndAllocationReuse) { check_workspace<Complex>(1); }
TEST(UnitaryDmrWorkspace, RealDensityUsesSameFoldAndNoHistory) { check_workspace<double>(1); }
TEST(UnitaryDmrWorkspace, IndependentSpinChannels) { check_workspace<Complex>(2); }
