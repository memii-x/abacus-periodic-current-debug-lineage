#include "../symm_rotation_k.h"
#include "../field_symmetry.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "gtest/gtest.h"
#include <limits>
#include <iterator>

namespace ModuleSymmetry
{
// Narrow friend seam: drive the existing atom-map builder without changing
// access specifiers or injecting an AO sewing matrix.
class SymmetrySewingGeometryTestAccess
{
public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms)
    {
        symmetry.set_atom_map(atoms);
    }
};
}

// K-point generation is outside this test: use explicit stars, but provide
// the virtual symbols needed by the existing lightweight rotation test target.
void ModuleCell::ReciprocalGrid::renew(const int&)
{
    ADD_FAILURE() << "Unexpected k-point generation";
}
void K_Vectors::renew(const int&)
{
    ADD_FAILURE() << "Unexpected k-point generation";
}
void K_Vectors::reduce_by_symmetry(const UnitCell&, const ModuleSymmetry::Symmetry&,
                                  bool, std::string&, bool&, const int, std::ofstream&)
{
    ADD_FAILURE() << "Unexpected k-point reduction";
}

namespace
{
using Complex = std::complex<double>;

// Independent dense product in the stored (transposed density) convention.
std::vector<Complex> rotate_reference(const std::vector<Complex>& density,
                                      const std::vector<Complex>& rotation,
                                      const int n)
{
    std::vector<Complex> result(n * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            for (int a = 0; a < n; ++a)
            {
                for (int b = 0; b < n; ++b)
                {
                    result[i + j * n] += rotation[a + i * n] * density[a + b * n]
                                         * std::conj(rotation[b + j * n]);
                }
            }
        }
    }
    return result;
}

// Conj-first DMK under the Fourier-validated C_full=M^dagger C convention.
std::vector<Complex> rotate_stored_reference(const std::vector<Complex>& density,
    const std::vector<Complex>& rotation, const int n)
{
    std::vector<Complex> result(n*n,0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            for (int a = 0; a < n; ++a)
            {
                for (int b = 0; b < n; ++b)
                {
                    result[i+j*n] += rotation[a+i*n] * density[a+b*n] * std::conj(rotation[b+j*n]);
                }
            }
        }
    }
    return result;
}

void check_little_group_restoration(const int nspin, const bool subgroup_only)
{
    const int channels = nspin == 2 ? 2 : 1;
    const int n = 4;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    ModuleSymmetry::Symmetry_rotation_k rotation;
    std::vector<Complex> identity(n * n, 0.0);
    std::vector<Complex> little(n * n, 0.0);
    std::vector<Complex> representative(n * n, 0.0);
    std::vector<Complex> alternate(n * n, 0.0);
    const int sign[n] = {1, 1, -1, -1};
    for (int i = 0; i < n; ++i)
    {
        identity[i + i * n] = 1.0;
        little[i + i * n] = sign[i];
        const int row = (i + 1) % n;
        representative[row + i * n] = std::polar(1.0, 0.3 * i);
        alternate[row + i * n] = double(sign[row]) * representative[row + i * n];
    }
    auto local = [&pv, n](const std::vector<Complex>& dense) {
        std::vector<Complex> result(pv.get_local_size());
        for (int i = 0; i < n; ++i)
        {
            for (int j = 0; j < n; ++j)
            {
                if (pv.in_this_processor(i, j))
                {
                    result[pv.global2local_row(i) + pv.global2local_col(j) * pv.get_row_size()]
                        = dense[i + j * n];
                }
            }
        }
        return result;
    };
    rotation.set_density_rotations_for_testing(
        {{{0, local(identity)}, {1, local(little)}, {2, local(representative)}, {3, local(alternate)}}},
        {subgroup_only ? std::vector<int>{0} : std::vector<int>{0, 1}}, 4, nspin);
    K_Vectors kv;
    kv.set_nkstot(channels);
    kv.set_nkstot_nospin(2);
    // Single-pool (KPAR=1) scenario: kv.get_nks() (local) equals kv.get_nkstot() (global),
    // and ik2iktot is the identity map. With only one global ibz-k here, any value mod
    // kv.kstars.size()==1 is 0, so the exact ik2iktot values don't matter, only its size.
    kv.set_nks(channels);
    kv.ik2iktot.assign(channels, 0);
    kv.kstars = {{{0, {0.25, 0.0, 0.0}}, {2, {0.0, 0.25, 0.0}}}};
    std::vector<std::vector<Complex>> inputs;
    std::vector<std::vector<Complex>> expected;
    for (int spin = 0; spin < channels; ++spin)
    {
        std::vector<Complex> density(n * n);
        std::vector<Complex> projected(n * n);
        for (int i = 0; i < n; ++i)
        {
            for (int j = 0; j < n; ++j)
            {
                const Complex value((spin + 1) * (2.0 + i + j), 0.2 * (i - j));
                density[i + j * n] = value;
                // For this C2 little group, averaging removes exactly the odd blocks.
                projected[i + j * n] = subgroup_only || sign[i] == sign[j] ? 0.5 * value : Complex(0.0);
            }
        }
        inputs.push_back(local(density));
        expected.push_back(local(projected));
        expected.push_back(local(rotate_reference(projected, representative, n)));
    }
    const auto restored = rotation.restore_dm(kv, inputs, pv);
    ASSERT_EQ(restored.size(), expected.size());
    for (size_t k = 0; k < expected.size(); ++k)
    {
        for (size_t i = 0; i < expected[k].size(); ++i)
        {
            EXPECT_NEAR(std::abs(restored[k][i] - expected[k][i]), 0.0, 1e-12);
        }
    }
    if (subgroup_only)
    {
        return;
    }
    // A different representative of the same star must give the same density.
    kv.kstars = {{{0, {0.25, 0.0, 0.0}}, {3, {0.0, 0.25, 0.0}}}};
    const auto changed_representative = rotation.restore_dm(kv, inputs, pv);
    for (size_t k = 0; k < expected.size(); ++k)
    {
        for (size_t i = 0; i < expected[k].size(); ++i)
        {
            EXPECT_NEAR(std::abs(changed_representative[k][i] - restored[k][i]), 0.0, 1e-12);
        }
    }
}
} // namespace

TEST(SymmetryDensityRestoration, LittleGroupAndStarWeight)
{
    check_little_group_restoration(1, false);
}

TEST(SymmetryDensityRestoration, IndependentSpinChannels)
{
    check_little_group_restoration(2, false);
}

TEST(SymmetryDensityRestoration, SpinorDensity)
{
    check_little_group_restoration(4, false);
}


TEST(SymmetryDensityRestoration, RestrictedLittleGroupRetainsFieldResponse)
{
    check_little_group_restoration(1, true);
}

TEST(SymmetryDensityRestoration, RestrictedLittleGroupIndependentSpinChannels)
{
    check_little_group_restoration(2, true);
}

TEST(SymmetryDensityRestoration, RestrictedEntryRejectsBeforeChangingCachedRotations)
{
    ModuleSymmetry::Symmetry_rotation_k rotation;
    const std::vector<std::map<int, std::vector<Complex>>> cached = {{{0, {Complex(2.0)}}}};
    rotation.set_density_rotations_for_testing(cached, {{0}}, 2, 1);
    UnitCell cell;
    cell.symm.nrotk = 2;
    K_Vectors kv;
    kv.kstars = {{{2, {0.0, 0.0, 0.0}}}}; // excluded antiunitary member
    Parallel_2D uninitialized_layout;
    const std::vector<int> permitted = {0};
    EXPECT_THROW(rotation.cal_Ms_for_operations(kv, cell, uninitialized_layout, 1, permitted),
                 std::invalid_argument);
    EXPECT_EQ(rotation.get_Ms(), cached);
    EXPECT_EQ(rotation.get_little_groups(), (std::vector<std::vector<int>>{{0}}));
    kv.kstars = {{{0, {0.0, 0.0, 0.0}}}};
    EXPECT_THROW(rotation.cal_Ms_for_operations(kv, cell, uninitialized_layout, 4, permitted),
                 std::invalid_argument);
    EXPECT_EQ(rotation.get_Ms(), cached);
}

// Link-only mocks match the existing symmetry test fixture. No real cell or
namespace
{
void check_full_order(const int nspin, const int rank_local_corruption)
{
    const int n = 2;
    const int channels = nspin == 2 ? 2 : 1;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const std::vector<Complex> identity = {1.0, 0.0, 0.0, 1.0};
    const std::vector<Complex> rotation_matrix = {0.0, Complex(0.0, 1.0), 1.0, 0.0};
    const auto local = [&pv, n](const std::vector<Complex>& dense) {
        std::vector<Complex> result(pv.get_local_size());
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                if (pv.in_this_processor(row, col))
                {
                    const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                    result[index] = dense[row + n * col];
                }
            }
        }
        return result;
    };
    ModuleSymmetry::Symmetry_rotation_k rotation;
    rotation.set_density_rotations_for_testing(
        {{{0, local(identity)}, {1, local(rotation_matrix)}}}, {{0,1}}, 2, nspin);
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(channels);
    kv.set_nkstot(channels);
    kv.ik2iktot.resize(channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        kv.ik2iktot[spin] = spin;
    }
    kv.kstars = {{{0, {0.25,0,0}}, {1, {-0.25,0,0}}}};
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {{-0.25,0,0}, {0.25,0,0}};
    mapping.representative_points = {{0.25,0,0}};
    mapping.full_weights = {0.5, 0.5};
    mapping.representative_indices = {0,0};
    mapping.member_operations = {1,0};
    mapping.restoration_indices = {1,0};
    mapping.star_sizes = {2};
    mapping.permitted_operations = {0,1};
    const std::vector<Complex> density = {2.0, Complex(0.3,0.2), Complex(0.3,-0.2), 1.0};
    std::vector<std::vector<Complex>> inputs(channels, local(density));
    if (rank_local_corruption)
    {
        int size = 0;
        int rank = 0;
        Parallel_Reduce::communicator_info(pv.comm(), size, rank);
        if (rank == 0)
        {
            if (rank_local_corruption == 1)
            {
                inputs[0].push_back(0.0);
            }
            else
            {
                // Locally valid, but different member routing on one rank:
                // without a collective metadata gate GEMMs mix two problems.
                std::swap(mapping.full_points[0], mapping.full_points[1]);
                std::swap(mapping.member_operations[0], mapping.member_operations[1]);
                std::swap(mapping.restoration_indices[0], mapping.restoration_indices[1]);
            }
        }
        if (rank_local_corruption == 1 || size > 1)
        {
            EXPECT_THROW(rotation.restore_unitary_dm_full_order(kv, mapping, inputs, pv), std::invalid_argument);
        }
        return;
    }
    const auto dense_rotated = rotate_stored_reference(density, rotation_matrix, n);
    auto expected_rotated = local(dense_rotated);
    auto expected_identity = local(density);
    for (auto& value : expected_rotated) { value *= 0.5; }
    for (auto& value : expected_identity) { value *= 0.5; }
    const auto restored = rotation.restore_unitary_dm_full_order(kv, mapping, inputs, pv);
    ASSERT_EQ(restored.size(), 2 * channels);
    for (int spin = 0; spin < channels; ++spin)
    {
        for (std::size_t i = 0; i < expected_identity.size(); ++i)
        {
            EXPECT_NEAR(std::abs(restored[2 * spin][i] - expected_rotated[i]), 0.0, 1e-12);
            EXPECT_NEAR(std::abs(restored[2 * spin + 1][i] - expected_identity[i]), 0.0, 1e-12);
        }
    }
    // A changed SCF trial must not reuse the preceding physical density.
    for (auto& block : inputs)
    {
        for (auto& value : block) { value *= 3.0; }
    }
    const auto updated = rotation.restore_unitary_dm_full_order(kv, mapping, inputs, pv);
    for (std::size_t k = 0; k < restored.size(); ++k)
    {
        for (std::size_t i = 0; i < restored[k].size(); ++i)
        {
            EXPECT_NEAR(std::abs(updated[k][i] - 3.0 * restored[k][i]), 0.0, 1e-12);
        }
    }

    // Rectangular WFC with one band exercises zero local columns at np4.
    Parallel_2D coefficient_layout;
    coefficient_layout.set(n, 1, 1, pv.blacs_ctxt);
    const Complex c[n] = {Complex(1.0,0.2), Complex(0.3,-0.4)};
    std::vector<Complex> local_c(coefficient_layout.get_local_size());
    for (int row = 0; row < n; ++row)
    {
        if (coefficient_layout.in_this_processor(row, 0))
        {
            local_c[coefficient_layout.global2local_row(row)] = c[row];
        }
    }
    const std::vector<std::vector<Complex>> wfc_input(channels, local_c);
    const auto wfc = rotation.restore_unitary_wfc_full_order(kv, mapping, wfc_input, pv, coefficient_layout);
    std::vector<Complex> weighted_density(n * n);
    const double occupation = 0.7;
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            weighted_density[row + n * col] = occupation * std::conj(c[row]) * c[col];
        }
    }
    const std::vector<std::vector<Complex>> dm_input(channels, local(weighted_density));
    const auto dm_from_representative = rotation.restore_unitary_dm_full_order(kv, mapping, dm_input, pv);
    ModuleBase::matrix frozen_weights(channels,1);
    for (int spin = 0; spin < channels; ++spin) { frozen_weights(spin,0) = occupation; }
    ModuleRT::UnitaryStateIdentity state_identity;
    state_identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    state_identity.electronic_step = 7;
    state_identity.scf_iteration = 3;
    state_identity.source_version = 17;
    state_identity.time = 0.7;
    state_identity.a_ha = {0.0,0.01,0.0};
    state_identity.sewing_generation = rotation.get_sewing_generation();
    const auto snapshot = ModuleRT::restore_static_unitary_state(
        rotation, kv, mapping, frozen_weights, wfc_input, dm_input, state_identity, pv, coefficient_layout);
    EXPECT_NO_THROW(snapshot.require_accepted());
    EXPECT_EQ(snapshot.coefficients(), wfc);
    EXPECT_EQ(snapshot.dmk(), dm_from_representative);
    const auto full_psi = ModuleRT::make_unitary_psi(snapshot, pv, coefficient_layout);
    EXPECT_EQ(full_psi->get_nk(), snapshot.coefficients().size());
    EXPECT_EQ(full_psi->get_nbands(), coefficient_layout.get_col_size());
    EXPECT_EQ(full_psi->get_nbasis(), coefficient_layout.get_row_size());
    Parallel_2D changed_layout;
    changed_layout.set(n, 1, 1, pv.blacs_ctxt);
    ++changed_layout.desc[5]; // unchanged buffer shape, but incompatible block descriptor
    EXPECT_THROW(ModuleRT::make_unitary_psi(snapshot, pv, changed_layout), std::invalid_argument);
    if (coefficient_layout.get_local_size() > 0)
    {
        for (int ik = 0; ik < full_psi->get_nk(); ++ik)
        {
            full_psi->fix_k(ik);
            for (std::size_t i = 0; i < snapshot.coefficients()[ik].size(); ++i)
            {
                EXPECT_EQ(full_psi->get_pointer()[i], snapshot.coefficients()[ik][i]);
            }
        }
    }
    EXPECT_EQ(snapshot.identity().source_version, 17U);
    EXPECT_DOUBLE_EQ(snapshot.identity().a_ha.y, 0.01);
    for (int row = 0; row < snapshot.weights().nr; ++row)
    {
        EXPECT_DOUBLE_EQ(snapshot.weights()(row,0), 0.5 * occupation);
    }
    state_identity.layer = ModuleRT::UnitaryStateLayer::Trial;
    state_identity.source_version = 18;
    const auto trial = ModuleRT::restore_static_unitary_state(
        rotation, kv, mapping, frozen_weights, wfc_input, dm_input, state_identity, pv, coefficient_layout);
    EXPECT_TRUE(trial.coefficients().empty());
    EXPECT_THROW(trial.require_accepted(), std::logic_error);
    EXPECT_THROW(ModuleRT::make_unitary_psi(trial, pv, coefficient_layout), std::invalid_argument);
    EXPECT_EQ(snapshot.identity().source_version, 17U); // independent owning snapshot
    auto stale_identity = state_identity;
    ++stale_identity.sewing_generation;
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(rotation, kv, mapping, frozen_weights,
        wfc_input, dm_input, stale_identity, pv, coefficient_layout), std::invalid_argument);
    int snapshot_processes = 0;
    int snapshot_rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), snapshot_processes, snapshot_rank);
    if (snapshot_processes > 1)
    {
        auto mixed_identity = state_identity;
        if (snapshot_rank == 0) { ++mixed_identity.source_version; }
        EXPECT_THROW(ModuleRT::restore_static_unitary_state(rotation, kv, mapping, frozen_weights,
            wfc_input, dm_input, mixed_identity, pv, coefficient_layout), std::invalid_argument);
    }
    auto bad_weights = frozen_weights;
    if (snapshot_rank == 0) { bad_weights(0,0) = -1.0; }
    EXPECT_THROW(ModuleRT::restore_static_unitary_state(rotation, kv, mapping, bad_weights,
        wfc_input, dm_input, state_identity, pv, coefficient_layout), std::invalid_argument);
    ASSERT_EQ(wfc.size(), dm_from_representative.size());
    for (std::size_t member = 0; member < wfc.size(); ++member)
    {
        Complex send[n] = {};
        Complex gathered[n] = {};
        for (int row = 0; row < n; ++row)
        {
            if (coefficient_layout.in_this_processor(row, 0))
            {
                send[row] = wfc[member][coefficient_layout.global2local_row(row)];
            }
        }
        Parallel_Reduce::reduce_comm(send, gathered, n, MPI_SUM, pv.comm());
        const bool rotated_member = member % 2 == 0;
        const Complex expected0 = rotated_member ? Complex(0.0,-1.0) * c[1] : c[0];
        const Complex expected1 = rotated_member ? c[0] : c[1];
        EXPECT_NEAR(std::abs(gathered[0] - expected0), 0.0, 1e-12);
        EXPECT_NEAR(std::abs(gathered[1] - expected1), 0.0, 1e-12);
        // Only weights are halved. Scaling C itself would fail this identity.
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                if (pv.in_this_processor(row, col))
                {
                    const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                    const Complex expected = 0.5 * occupation * std::conj(gathered[row]) * gathered[col];
                    EXPECT_NEAR(std::abs(dm_from_representative[member][index] - expected), 0.0, 1e-12);
                }
            }
        }
    }
    auto bad_coefficients = wfc_input;
    int process_count = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), process_count, rank);
    if (rank == 0) { bad_coefficients[0].push_back(0.0); }
    EXPECT_THROW(rotation.restore_unitary_wfc_full_order(kv, mapping, bad_coefficients, pv, coefficient_layout),
                 std::invalid_argument);
}
}

TEST(SymmetryDensityRestoration, FullOrderWithoutLittleGroupProjection)
{
    check_full_order(1, 0);
}

TEST(SymmetryDensityRestoration, FullOrderSeparateSpinChannels)
{
    check_full_order(2, 0);
}

TEST(SymmetryDensityRestoration, FullOrderRejectsRankLocalBadMatrixCollectively)
{
    check_full_order(1, 1);
}

TEST(SymmetryDensityRestoration, FullOrderRejectsDifferentValidRoutingCollectively)
{
    check_full_order(1, 2);
}

// Link-only mocks match the existing symmetry test fixture. No real cell or
// k-grid is generated; synthetic rotations exercise production restore_dm.
TEST(SymmetryDensityRestoration, ConstructsAndRefreshesGeometryReturnPhase)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.latvec = ModuleBase::Matrix3();
    cell.nat = 1;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[1]{0};
    cell.st.iat2ia = new int[1]{0}; // Statistics owns these buffers
    atom.na = 1;
    atom.nw = 2; // two s-zeta functions at the same center
    atom.stapos_wf = 0;
    atom.iw2l = {0,0};
    atom.taud = {{0.5,0.0,0.0}};
    int atom_counts[1] = {1};
    int atom_starts[1] = {0};
    double positions[3] = {};
    double rotated_positions[3] = {};
    auto& symm = cell.symm;
    symm.nat = 1;
    symm.ntype = 1;
    symm.na = atom_counts;
    symm.istart = atom_starts;
    symm.newpos = positions;
    symm.rotpos = rotated_positions;
    symm.nrotk = 2;
    symm.nrotk_anti = 0;
    symm.gmatrix[0] = ModuleBase::Matrix3();
    symm.gmatrix[1] = ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1);
    symm.kgmatrix[0] = symm.gmatrix[0];
    symm.kgmatrix[1] = symm.gmatrix[1];
    symm.gtrans[0] = {0.0,0.0,0.0};
    symm.gtrans[1] = {0.0,0.0,0.0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symm, &atom);
    ASSERT_EQ(symm.get_rotated_atom(1,0), 0);
    Parallel_2D pv;
    pv.init(2,2,1,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), size, rank);
    K_Vectors kv;
    kv.set_nkstot(1);
    kv.set_nks(1);
    kv.kvec_d = {{0.25,0.0,0.0}};
    kv.kstars = {{{0,{0.25,0.0,0.0}}, {1,{-0.25,0.0,0.0}}}};
    const int pools = 1;
    const int pool = 0;
    const int nspin = 1;
    kv.para_k.kinfo(kv.nkstot, pools, pool, rank, size, nspin);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const std::vector<int> permitted = {0,1};
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted);
    const std::size_t first_generation = sewing.get_sewing_generation();
    const auto first_matrices = sewing.get_Ms();
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted);
    EXPECT_EQ(sewing.get_sewing_generation(), first_generation);
    EXPECT_EQ(sewing.get_Ms(), first_matrices);
    if (rank == 0) { sewing.invalidate_unitary_sewing_cache(); }
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted);
    EXPECT_GT(sewing.get_sewing_generation(), first_generation);
    EXPECT_EQ(sewing.get_sewing_generation(), first_generation + 2);
    EXPECT_EQ(sewing.get_Ms(), first_matrices);
    if (size > 1)
    {
        const double original_cutoff = atom.Rcut;
        if (rank == 0) { atom.Rcut = 1.0; }
        EXPECT_THROW(sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted), std::invalid_argument);
        atom.Rcut = original_cutoff;
        EXPECT_EQ(sewing.get_Ms(), first_matrices);
    }
    const auto displacement = sewing.get_return_lattice(0,1);
    EXPECT_DOUBLE_EQ(displacement.x, -1.0);
    EXPECT_EQ(sewing.get_little_groups()[0], (std::vector<int>{0}));
    const Complex phase(0.0,1.0); // exp(-i*2*pi*k*O), k=.25 and O=-1
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            if (pv.in_this_processor(row,col))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                const Complex expected = row == col ? phase : Complex(0.0);
                EXPECT_NEAR(std::abs(sewing.get_Ms()[0].at(1)[index] - expected), 0.0, 1e-12);
            }
        }
    }
    atom.taud[0].x = 0.0; // map still fixes this atom, but return lattice changes
    const std::size_t before_move = sewing.get_sewing_generation();
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted);
    EXPECT_GT(sewing.get_sewing_generation(), before_move);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0,1).x, 0.0);
    for (int diagonal = 0; diagonal < 2; ++diagonal)
    {
        if (pv.in_this_processor(diagonal,diagonal))
        {
            const int index = pv.global2local_row(diagonal) + pv.global2local_col(diagonal) * pv.get_row_size();
            EXPECT_NEAR(std::abs(sewing.get_Ms()[0].at(1)[index] - Complex(1.0)), 0.0, 1e-12);
        }
    }
    symm.nrotk = 1;
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symm, &atom);
    kv.kstars = {{{0,{0.25,0.0,0.0}}}};
    const std::vector<int> identity_only = {0};
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, identity_only);
    EXPECT_EQ(sewing.get_Ms()[0].count(1), 0U);
    EXPECT_THROW(sewing.get_return_lattice(0,1), std::out_of_range);
    const std::size_t before_basis = sewing.get_sewing_generation();
    atom.Rcut = 8.0;
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, identity_only);
    EXPECT_GT(sewing.get_sewing_generation(), before_basis);
    const auto probe = sewing.get_Ms()[0].at(0);
    const auto probe_result = sewing.measure_unitary_stabilizer_residual(probe, 0, 0, 1, pv);
    EXPECT_NEAR(probe_result.frobenius, 0.0, 1e-12);
    sewing.set_abfs_Lmax(1);
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(probe, 0, 0, 1, pv), std::invalid_argument);
    sewing.set_abfs_Lmax(0);
    sewing.cal_rotmat_Slm(symm.gmatrix, 0, 1);
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(probe, 0, 0, 1, pv), std::invalid_argument);
    sewing.invalidate_unitary_sewing_cache();
    EXPECT_TRUE(sewing.get_Ms().empty());
    EXPECT_TRUE(sewing.get_little_groups().empty());
    EXPECT_THROW(sewing.get_return_lattice(0,0), std::out_of_range);
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, identity_only);
    EXPECT_EQ(sewing.get_Ms()[0].size(), 1U);
}

TEST(SymmetryDensityRestoration, GeometrySewingPreservesActualFourierEigenproblem)
{
    // Distinct return phases, unlike a common phase on two co-centred zetas.
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.latvec = ModuleBase::Matrix3();
    cell.nat = 2;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[2]{0,0};
    cell.st.iat2ia = new int[2]{0,1};
    atom.na = 2;
    atom.nw = 1;
    atom.stapos_wf = 0;
    atom.iw2l = {0};
    atom.taud = {{0,0,0}, {0.5,0,0}};
    int atom_counts[1] = {2};
    int atom_starts[1] = {0};
    double positions[6] = {};
    double rotated_positions[6] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 2;
    symmetry.ntype = 1;
    symmetry.na = atom_counts;
    symmetry.istart = atom_starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated_positions;
    symmetry.nrotk = 2;
    symmetry.nrotk_anti = 0;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,1);
    symmetry.kgmatrix[0] = symmetry.gmatrix[0];
    symmetry.kgmatrix[1] = symmetry.gmatrix[1];
    symmetry.gtrans[0] = {0,0,0};
    symmetry.gtrans[1] = {0,0,0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    ASSERT_EQ(symmetry.get_rotated_atom(1,0), 0);
    ASSERT_EQ(symmetry.get_rotated_atom(1,1), 1);
    Parallel_2D pv;
    pv.init(2,2,1,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), size, rank);
    K_Vectors kv;
    const double k = 0.23;
    kv.set_nkstot(1);
    kv.set_nks(1);
    kv.kvec_d = {{k,0,0}};
    kv.kstars = {{{0,{k,0,0}}, {1,{-k,0,0}}}};
    kv.ik2iktot = {0};
    const int pools = 1;
    const int pool = 0;
    const int spin = 1;
    kv.para_k.kinfo(kv.nkstot, pools, pool, rank, size, spin);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const std::vector<int> operations = {0,1};
    sewing.cal_Ms_for_operations(kv, cell, pv, spin, operations);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0,1).x, 0);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(1,1).x, -1);

    // Independent reflection-invariant hopping, then production Fourier fold.
    // H01(0)=H01(-1)=1 and Hermitian reverse pairs; S=I+.15H.
    const int begins[3] = {0,1,2};
    hamilt::HContainer<double> hr(2);
    hamilt::HContainer<double> sr(2);
    for (int row = 0; row < 2; ++row)
    {
        for (int col = 0; col < 2; ++col)
        {
            const int last = row == col ? 0 : 1;
            for (int shift = 0; shift <= last; ++shift)
            {
                const int r = row < col ? -shift : shift;
                hamilt::AtomPair<double> hp(row,col,r,0,0,begins,begins,2,nullptr);
                hamilt::AtomPair<double> sp(row,col,r,0,0,begins,begins,2,nullptr);
                hp.allocate(nullptr,true);
                sp.allocate(nullptr,true);
                hp.get_pointer(0)[0] = row == col ? 0.0 : 1.0;
                sp.get_pointer(0)[0] = row == col ? 1.0 : 0.15;
                hr.insert_pair(hp);
                sr.insert_pair(sp);
            }
        }
    }
    Complex hplus[4] = {};
    Complex hminus[4] = {};
    Complex sminus[4] = {};
    const ModuleBase::Vector3<double> plus(k,0,0);
    const ModuleBase::Vector3<double> minus(-k,0,0);
    const int column_major = 1;
    hamilt::folding_HR(hr,hplus,plus,2,column_major);
    hamilt::folding_HR(hr,hminus,minus,2,column_major);
    hamilt::folding_HR(sr,sminus,minus,2,column_major);
    const double hopping = std::abs(hplus[2]);
    const double energy = -hopping / (1.0 - 0.15 * hopping);
    const double normalization = std::sqrt(2.0 * (1.0 - 0.15 * hopping));
    const Complex c[2] = {-hplus[2] / hopping / normalization, 1.0 / normalization};
    Parallel_2D coefficients;
    coefficients.set(2,1,1,pv.blacs_ctxt);
    std::vector<Complex> local_c(coefficients.get_local_size());
    for (int row = 0; row < 2; ++row)
    {
        if (coefficients.in_this_processor(row,0))
        { local_c[coefficients.global2local_row(row)] = c[row]; }
    }
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-k,0,0}, {k,0,0}};
    map.full_weights = {0.5,0.5};
    map.representative_points = {{k,0,0}};
    map.representative_indices = {0,0};
    map.member_operations = {1,0};
    map.restoration_indices = {1,0};
    map.star_sizes = {2};
    map.permitted_operations = operations;
    const std::vector<std::vector<Complex>> input = {local_c};
    const auto restored = sewing.restore_unitary_wfc_full_order(kv,map,input,pv,coefficients);
    Complex send[2] = {};
    Complex full[2] = {};
    for (int row = 0; row < 2; ++row)
    {
        if (coefficients.in_this_processor(row,0))
        { send[row] = restored[0][coefficients.global2local_row(row)]; }
    }
    Parallel_Reduce::reduce_comm(send,full,2,MPI_SUM,pv.comm());
    for (int row = 0; row < 2; ++row)
    {
        Complex residual = 0;
        for (int col = 0; col < 2; ++col)
        { residual += (hminus[row+2*col] - energy*sminus[row+2*col]) * full[col]; }
        EXPECT_NEAR(std::abs(residual), 0.0, 1e-12);
    }
    // Independent target-k eigenstate from folded H, not from restored C.
    const Complex target_c[2] = {-hminus[2] / hopping / normalization, 1.0 / normalization};
    std::vector<Complex> local_q(pv.get_local_size());
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            if (pv.in_this_processor(row,col))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                local_q[index] = std::conj(c[row]) * c[col];
            }
        }
    }
    const std::vector<std::vector<Complex>> q_input = {local_q};
    const auto q_full = sewing.restore_unitary_dm_full_order(kv,map,q_input,pv);
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            if (pv.in_this_processor(row,col))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(col) * pv.get_row_size();
                const Complex expected = 0.5 * std::conj(target_c[row]) * target_c[col];
                EXPECT_NEAR(std::abs(q_full[0][index] - expected), 0.0, 1e-12);
            }
        }
    }
}

void check_cartesian_pd_covariance(const bool quarter_turn)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.latvec = ModuleBase::Matrix3();
    cell.nat = quarter_turn ? 4 : 2;
    cell.ntype = 1;
    cell.lmax = 2;
    cell.st.iat2it = new int[cell.nat]{};
    cell.st.iat2ia = new int[cell.nat];
    for (int i = 0; i < cell.nat; ++i) { cell.st.iat2ia[i] = i; }
    atom.na = cell.nat;
    atom.nw = 8;
    atom.stapos_wf = 0;
    atom.iw2l = {1,1,1,2,2,2,2,2};
    atom.taud = {{0,0.25,0.75}, {0,0.75,0.25}};
    if (quarter_turn) { atom.taud = {{0,0.25,0.25},{0,0.75,0.25},{0,0.75,0.75},{0,0.25,0.75}}; }
    int counts[1] = {cell.nat};
    int starts[1] = {0};
    double positions[12] = {};
    double rotated_positions[12] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = cell.nat;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated_positions;
    symmetry.nrotk = quarter_turn ? 4 : 2;
    symmetry.nrotk_anti = 0;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(1,0,0,0,0,1,0,1,0); // y/z exchange, preserves x field
    symmetry.kgmatrix[0] = symmetry.gmatrix[0];
    symmetry.kgmatrix[1] = symmetry.gmatrix[1];
    symmetry.gtrans[0] = {0,0,0};
    symmetry.gtrans[1] = {0,0,0};
    if (quarter_turn)
    {
        symmetry.gmatrix[1] = ModuleBase::Matrix3(1,0,0,0,0,1,0,-1,0);
        symmetry.gmatrix[2] = symmetry.gmatrix[1]*symmetry.gmatrix[1];
        symmetry.gmatrix[3] = symmetry.gmatrix[2]*symmetry.gmatrix[1];
        for (int op = 1; op < 4; ++op)
        {
            symmetry.kgmatrix[op] = symmetry.gmatrix[op];
            symmetry.gtrans[op] = {0,0,0};
        }
    }
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    ASSERT_EQ(symmetry.get_rotated_atom(1,0), 1);
    if (!quarter_turn) { ASSERT_EQ(symmetry.get_rotated_atom(1,1), 0); }
    Parallel_2D pv;
    const int n = cell.nat*8;
    pv.init(n,n,2,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(),size,rank);
    const ModuleBase::Vector3<double> plus(0.11,0.13,0.27);
    const ModuleBase::Vector3<double> target = plus*symmetry.kgmatrix[1];
    K_Vectors kv;
    kv.set_nks(1);
    kv.set_nkstot(1);
    kv.kvec_d = {plus};
    kv.ik2iktot = {0};
    const int pools = 1;
    const int pool = 0;
    const int spin = 1;
    kv.para_k.kinfo(kv.nkstot,pools,pool,rank,size,spin);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    std::vector<int> operations = {0,1};
    if (quarter_turn) { operations = {0,1,2,3}; }
    // Production star IDs map member -> representative. In a quarter-turn
    // star, target=plus*g1 is restored with the generator's inverse ID g3.
    const std::vector<ModuleBase::Matrix3> reciprocal(
        symmetry.kgmatrix,symmetry.kgmatrix+symmetry.nrotk);
    std::vector<ModuleBase::Vector3<double>> members = {target,plus};
    if (quarter_turn)
    {
        members.push_back(plus*symmetry.kgmatrix[2]);
        members.push_back(plus*symmetry.kgmatrix[3]);
    }
    const std::vector<ModuleBase::Vector3<double>> representatives = {plus};
    const std::vector<int> representative_indices(members.size(),0);
    std::vector<int> member_operations;
    std::vector<int> star_sizes;
    ASSERT_TRUE(ModuleSymmetry::FieldSymmetry::build_static_star_map(members,representatives,
        reciprocal,operations,representative_indices,symmetry.epsilon,member_operations,star_sizes));
    const int target_operation = member_operations[0];
    const int expected_operation = quarter_turn ? 3 : 1;
    ASSERT_EQ(target_operation,expected_operation);
    kv.kstars.resize(1);
    for (std::size_t member = 0; member < members.size(); ++member)
    { kv.kstars[0][member_operations[member]] = members[member]; }
    sewing.cal_Ms_for_operations(kv,cell,pv,spin,operations);
    std::vector<Complex> local_m(n*n,0.0);
    std::vector<Complex> m(n*n,0.0);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            if (pv.in_this_processor(row,col))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(col)*pv.get_row_size();
                local_m[row+n*col] = sewing.get_Ms()[0].at(target_operation)[index];
            }
        }
    }
    const int dense_size = n*n;
    Parallel_Reduce::reduce_comm(local_m.data(),m.data(),dense_size,MPI_SUM,pv.comm());
    // Independent Cartesian real harmonics in [0,+1,-1,+2,-2] order.
    // Common l-dependent radial factors do not affect the angular covariance.
    const auto angular = [](const ModuleBase::Vector3<double>& d) {
        const double root3 = std::sqrt(3.0);
        return std::vector<double>{d.z,-d.x,-d.y,
            0.5*(2*d.z*d.z-d.x*d.x-d.y*d.y), -root3*d.x*d.z,
            -root3*d.y*d.z, 0.5*root3*(d.x*d.x-d.y*d.y), root3*d.x*d.y};
    };
    const int atoms = cell.nat;
    hamilt::HContainer<double> hr(atoms);
    const int begins[5] = {0,8,16,24,32};
    for (int i = 0; i < atoms; ++i)
    {
        for (int j = 0; j < atoms; ++j)
        {
            for (int rx = -2; rx <= 2; ++rx)
            {
                for (int ry = -2; ry <= 2; ++ry)
                {
                    for (int rz = -2; rz <= 2; ++rz)
                    {
                        const ModuleBase::Vector3<double> r(rx,ry,rz);
                        const auto d = r + atom.taud[j] - atom.taud[i];
                        if (d.norm2() > 0.81) { continue; } // complete geometric shell, not R-cube truncation
                        const ModuleBase::Vector3<double> negative(-d.x,-d.y,-d.z);
                        const auto left = angular(d);
                        const auto right = angular(negative);
                        const double radial = 0.08*std::exp(-d.norm2());
                        hamilt::AtomPair<double> pair(i,j,rx,ry,rz,begins,begins,atoms,nullptr);
                        pair.allocate(nullptr,true);
                        double* values = pair.get_pointer(0);
                        for (int a = 0; a < 8; ++a)
                        {
                            for (int b = 0; b < 8; ++b)
                            { values[8*a+b] = radial*left[a]*right[b]; }
                        }
                        if (i == j && rx == 0 && ry == 0 && rz == 0)
                        {
                            for (int a = 0; a < 8; ++a) { values[9*a] += a < 3 ? 0.5 : 0.8; }
                        }
                        hr.insert_pair(pair);
                    }
                }
            }
        }
    }
    std::vector<Complex> hplus(n*n,0.0);
    std::vector<Complex> htarget(n*n,0.0);
    const int column_major = 1;
    hamilt::folding_HR(hr,hplus.data(),plus,n,column_major);
    hamilt::folding_HR(hr,htarget.data(),target,n,column_major);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            Complex expected = 0;
            for (int a = 0; a < n; ++a)
            {
                for (int b = 0; b < n; ++b)
                {
                    expected += std::conj(m[a+n*row])*hplus[a+n*b]*m[b+n*col];
                }
            }
            EXPECT_NEAR(std::abs(htarget[row+n*col]-expected),0.0,1e-12);
        }
    }
}

TEST(SymmetryDensityRestoration, CartesianPDHoppingChecksGeometryAndAtomPermutation)
{ check_cartesian_pd_covariance(false); }
TEST(SymmetryDensityRestoration, CartesianPDQuarterTurnChecksProductionStarRouting)
{ check_cartesian_pd_covariance(true); }

pseudo::pseudo() {}
pseudo::~pseudo() {}
Atom::Atom() {}
Atom::~Atom() {}
Atom_pseudo::Atom_pseudo() {}
Atom_pseudo::~Atom_pseudo() {}
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

namespace
{
std::vector<Complex> covariance_local_block(const std::vector<Complex>& dense, const Parallel_2D& pv)
{
    const int n = pv.get_global_row_size();
    std::vector<Complex> local(pv.get_local_size());
    for (int column = 0; column < n; ++column)
    {
        for (int row = 0; row < n; ++row)
        {
            if (pv.in_this_processor(row, column))
            {
                const int index = pv.global2local_row(row) + pv.global2local_col(column) * pv.get_row_size();
                local[index] = dense[row + column * n];
            }
        }
    }
    return local;
}

ModuleSymmetry::Symmetry_rotation_k::UnitaryDensityResidual covariance_dense_norms(
    const std::vector<Complex>& first, const std::vector<Complex>& second,
    const std::vector<Complex>& reference, const int star_size)
{
    ModuleSymmetry::Symmetry_rotation_k::UnitaryDensityResidual result;
    double squares = 0.0;
    double reference_squares = 0.0;
    for (size_t i = 0; i < first.size(); ++i)
    {
        const double magnitude = std::abs(first[i] - second[i]) / star_size;
        result.max_abs = std::max(result.max_abs, magnitude);
        squares += magnitude * magnitude;
        const double reference_magnitude = std::abs(reference[i]) / star_size;
        reference_squares += reference_magnitude * reference_magnitude;
    }
    result.frobenius = std::sqrt(squares);
    result.reference_frobenius = std::sqrt(reference_squares);
    if (result.reference_frobenius > 0.0)
    { result.relative_frobenius = result.frobenius / result.reference_frobenius; }
    return result;
}

void expect_covariance_norms(const ModuleSymmetry::Symmetry_rotation_k::UnitaryDensityResidual& actual,
    const ModuleSymmetry::Symmetry_rotation_k::UnitaryDensityResidual& expected)
{
    EXPECT_NEAR(actual.max_abs, expected.max_abs, 1e-12);
    EXPECT_NEAR(actual.frobenius, expected.frobenius, 1e-12);
    EXPECT_NEAR(actual.reference_frobenius, expected.reference_frobenius, 1e-12);
    EXPECT_NEAR(actual.relative_frobenius, expected.relative_frobenius, 1e-12);
}

void check_covariance_norm_kernel(const int nspin)
{
    const int n = 2;
    const int star_size = 3;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const std::vector<Complex> identity = {1.0, 0.0, 0.0, 1.0};
    const std::vector<Complex> little = {1.0, 0.0, 0.0, -1.0};
    const std::vector<Complex> member = {0.0, Complex(0.0, 1.0), std::polar(1.0, 0.4), 0.0};
    // Explicit synthetic M_alt=M_h*M_g, so T_alt=T_g composed with T_h.
    // This algebraic fixture does not certify a physical same-member coset.
    std::vector<Complex> alternate = member;
    alternate[1] = -alternate[1];
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, covariance_local_block(identity, pv)},
        {1, covariance_local_block(little, pv)}, {2, covariance_local_block(member, pv)},
        {3, covariance_local_block(alternate, pv)}}}, {{0, 1}}, 4, nspin);
    const auto before_cache = sewing.get_Ms();
    const auto before_little = sewing.get_little_groups();
    const auto generation = sewing.get_sewing_generation();
    const std::vector<Complex> covariant = {2.0, 0.0, 0.0, 1.0};
    const std::vector<Complex> noncovariant = {2.0, Complex(0.3, 0.2), Complex(0.3, -0.2), 1.0};
    const auto local_covariant = covariance_local_block(covariant, pv);
    const auto local_noncovariant = covariance_local_block(noncovariant, pv);
    const auto before_input = local_noncovariant;
    const auto zero = sewing.measure_unitary_stabilizer_residual(local_covariant, 0, 1, star_size, pv);
    EXPECT_NEAR(zero.frobenius, 0.0, 1e-12);
    const auto rotated = rotate_stored_reference(noncovariant, little, n);
    const auto expected = covariance_dense_norms(rotated, noncovariant, noncovariant, star_size);
    const auto measured = sewing.measure_unitary_stabilizer_residual(local_noncovariant, 0, 1, star_size, pv);
    expect_covariance_norms(measured, expected);
    EXPECT_GT(measured.max_abs, 0.0);
    const auto covariant_alternate = sewing.measure_unitary_operation_difference(local_covariant, 0, 2, 3, star_size, pv);
    EXPECT_NEAR(covariant_alternate.frobenius, 0.0, 1e-12);
    const auto first = rotate_stored_reference(noncovariant, member, n);
    const auto second = rotate_stored_reference(noncovariant, alternate, n);
    const auto alternate_expected = covariance_dense_norms(first, second, noncovariant, star_size);
    const auto alternate_result = sewing.measure_unitary_operation_difference(local_noncovariant, 0, 2, 3, star_size, pv);
    expect_covariance_norms(alternate_result, alternate_expected);
    EXPECT_GT(alternate_result.frobenius, 0.0);
    const auto unscaled = sewing.measure_unitary_stabilizer_residual(local_noncovariant, 0, 1, 1, pv);
    EXPECT_NEAR(unscaled.frobenius, star_size * measured.frobenius, 1e-12);
    EXPECT_NEAR(unscaled.reference_frobenius, star_size * measured.reference_frobenius, 1e-12);
    EXPECT_NEAR(unscaled.relative_frobenius, measured.relative_frobenius, 1e-12);
    if (nspin == 2)
    {
        auto down = local_noncovariant;
        for (auto& value : down) { value *= 2.0; }
        const auto down_result = sewing.measure_unitary_stabilizer_residual(down, 0, 1, star_size, pv);
        EXPECT_NEAR(down_result.frobenius, 2.0 * measured.frobenius, 1e-12);
        EXPECT_NEAR(down_result.relative_frobenius, measured.relative_frobenius, 1e-12);
        EXPECT_EQ(local_noncovariant, before_input);
    }
    std::vector<Complex> empty_density(local_noncovariant.size(), 0.0);
    const auto empty_result = sewing.measure_unitary_stabilizer_residual(empty_density, 0, 1, star_size, pv);
    EXPECT_DOUBLE_EQ(empty_result.max_abs, 0.0);
    EXPECT_DOUBLE_EQ(empty_result.frobenius, 0.0);
    EXPECT_DOUBLE_EQ(empty_result.reference_frobenius, 0.0);
    EXPECT_DOUBLE_EQ(empty_result.relative_frobenius, 0.0);
    EXPECT_EQ(local_noncovariant, before_input);
    EXPECT_EQ(sewing.get_Ms(), before_cache);
    EXPECT_EQ(sewing.get_little_groups(), before_little);
    EXPECT_EQ(sewing.get_sewing_generation(), generation);
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(local_noncovariant, 0, 2, star_size, pv), std::invalid_argument);
    EXPECT_THROW(sewing.measure_unitary_operation_difference(local_noncovariant, 0, 2, 4, star_size, pv), std::invalid_argument);
}
}

TEST(SymmetryDensityCovariance, ComplexPhasesIndependentDenseReference)
{
    check_covariance_norm_kernel(1);
}

TEST(SymmetryDensityCovariance, SeparateSpinChannelsPreserveInputsAndCache)
{
    check_covariance_norm_kernel(2);
}

TEST(SymmetryDensityCovariance, RejectsRankLocalMalformedInputsBeforeGemm)
{
    const int n = 2;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const std::vector<Complex> identity = {1.0, 0.0, 0.0, 1.0};
    const auto local_identity = covariance_local_block(identity, pv);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, local_identity}, {1, local_identity}}}, {{0, 1}}, 2, 1);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), size, rank);
    auto malformed = local_identity;
    if (rank == 0) { malformed.push_back(0.0); }
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(malformed, 0, 0, 1, pv), std::invalid_argument);
    malformed = local_identity;
    if (rank == 0 && !malformed.empty()) { malformed[0] = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(malformed, 0, 0, 1, pv), std::invalid_argument);
    if (size > 1)
    {
        const int operation = rank == 0 ? 1 : 0;
        EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(local_identity, 0, operation, 1, pv), std::invalid_argument);
        if (rank == 0)
        { sewing.set_density_rotations_for_testing({{{0, local_identity}, {1, local_identity}}}, {{0, 1}}, 2, 1); }
        EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(local_identity, 0, 0, 1, pv), std::invalid_argument);
    }
    auto cache_matrix = local_identity;
    if (rank == 0 && !cache_matrix.empty()) { cache_matrix[0] = std::numeric_limits<double>::infinity(); }
    sewing.set_density_rotations_for_testing({{{0, cache_matrix}, {1, local_identity}}}, {{0, 1}}, 2, 1);
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(local_identity, 0, 0, 1, pv), std::invalid_argument);
    sewing.set_density_rotations_for_testing({{{0, local_identity}}}, {{0}}, 2, 1);
    EXPECT_THROW(sewing.measure_unitary_operation_difference(local_identity, 0, 0, 1, 1, pv), std::invalid_argument);
}

TEST(SymmetryDensityCovariance, OneByOneAllowsEmptyLocalBlocks)
{
    const int n = 1;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const std::vector<Complex> phase = {std::polar(1.0, 0.4)};
    const std::vector<Complex> density = {2.0};
    const auto local_phase = covariance_local_block(phase, pv);
    const auto local_density = covariance_local_block(density, pv);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, local_phase}}}, {{0}}, 1, 1);
    const auto result = sewing.measure_unitary_stabilizer_residual(local_density, 0, 0, 2, pv);
    EXPECT_NEAR(result.frobenius, 0.0, 1e-12);
    EXPECT_NEAR(result.reference_frobenius, 1.0, 1e-12);
}

TEST(SymmetryDensityCovariance, ComplexNonorthogonalStabilizerUsesStoredTranspose)
{
    const int n = 2;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    // An involution in a complex, nonorthogonal AO basis, not Euclidean unitary.
    const std::vector<Complex> matrix = {1.0, 0.0, Complex(0.0, 2.0), -1.0};
    const std::vector<Complex> covariant = {1.0, Complex(0.0, 1.0), Complex(0.0, -1.0), 1.0};
    const std::vector<Complex> density = {2.0, Complex(0.3, 0.2), Complex(0.3, -0.2), 1.0};
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, covariance_local_block(matrix, pv)}}}, {{0}}, 1, 1);
    const auto local_covariant = covariance_local_block(covariant, pv);
    const auto zero = sewing.measure_unitary_stabilizer_residual(local_covariant, 0, 0, 3, pv);
    EXPECT_NEAR(zero.frobenius, 0.0, 1e-12);
    const auto transformed = rotate_stored_reference(density, matrix, n);
    const auto expected = covariance_dense_norms(transformed, density, density, 3);
    const auto local_density = covariance_local_block(density, pv);
    const auto measured = sewing.measure_unitary_stabilizer_residual(local_density, 0, 0, 3, pv);
    expect_covariance_norms(measured, expected);
    EXPECT_GT(measured.frobenius, 0.0);
}

TEST(SymmetryDensityCovariance, NormReductionStaysInsideLayoutCommunicator)
{
    int world_size = 0;
    int world_rank = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, world_size, world_rank);
    if (world_size < 2 || world_size % 2 != 0) { return; }
    MPICommGroup group(MPI_COMM_WORLD);
    const int groups = 2;
    const bool even = true;
    group.divide_group_comm(groups, even);
    const int n = 2;
    Parallel_2D pv;
    pv.init(n, n, 1, group.group_comm);
    const std::vector<Complex> matrix = {1.0, 0.0, 0.0, -1.0};
    std::vector<Complex> density = {2.0, Complex(0.3, 0.2), Complex(0.3, -0.2), 1.0};
    for (auto& value : density) { value *= group.my_group + 1; }
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, covariance_local_block(matrix, pv)}}}, {{0}}, 1, 1);
    const auto transformed = rotate_stored_reference(density, matrix, n);
    const auto expected = covariance_dense_norms(transformed, density, density, 1);
    const auto local_density = covariance_local_block(density, pv);
    const auto measured = sewing.measure_unitary_stabilizer_residual(local_density, 0, 0, 1, pv);
    expect_covariance_norms(measured, expected);
}

TEST(SymmetryDensityCovariance, RejectsNormOverflowCollectively)
{
    const int n = 2;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const std::vector<Complex> identity = {1.0, 0.0, 0.0, 1.0};
    const auto local_identity = covariance_local_block(identity, pv);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, local_identity}}}, {{0}}, 1, 1);
    const double huge = std::numeric_limits<double>::max();
    const std::vector<Complex> density = {huge, 0.0, 0.0, huge};
    const auto local_density = covariance_local_block(density, pv);
    EXPECT_THROW(sewing.measure_unitary_stabilizer_residual(local_density, 0, 0, 1, pv), std::invalid_argument);
}

TEST(SymmetryDensityRestoration, PhysicalNoncommutingSameMemberCoset)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3();
    cell.nat = 1;
    cell.ntype = 1;
    cell.lmax = 1;
    cell.st.iat2it = new int[1]{0};
    cell.st.iat2ia = new int[1]{0}; // Statistics owns these buffers.
    atom.na = 1;
    atom.nw = 3;
    atom.stapos_wf = 0;
    atom.iw2l = {1, 1, 1};
    atom.iw2n = {0, 0, 0};
    atom.iw2m = {0, 1, 2};
    atom.l_nchi = {0, 1};
    atom.Rcut = 6.0;
    atom.taud = {{0, 0, 0}};
    int counts[1] = {1};
    int starts[1] = {0};
    double positions[3] = {};
    double rotated_positions[3] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 1;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated_positions;
    symmetry.nrotk = 8;
    symmetry.nrotk_anti = 0;
    symmetry.magnetic_nspin4 = false;
    symmetry.epsilon = 1e-8;
    const ModuleBase::Matrix3 rotation(0, 1, 0, -1, 0, 0, 0, 0, 1);
    const ModuleBase::Matrix3 mirror(1, 0, 0, 0, -1, 0, 0, 0, 1);
    std::vector<ModuleBase::Matrix3> operations(8);
    operations[0] = ModuleBase::Matrix3();
    for (int power = 1; power < 4; ++power) { operations[power] = operations[power - 1] * rotation; }
    for (int power = 0; power < 4; ++power) { operations[power + 4] = operations[power] * mirror; }
    for (int operation = 0; operation < 8; ++operation)
    {
        symmetry.gmatrix[operation] = operations[operation];
        symmetry.kgmatrix[operation] = operations[operation];
        symmetry.gtrans[operation] = {0, 0, 0};
    }
    const std::vector<int> allowed = {0, 1, 2, 3, 4, 5, 6, 7};
    const std::vector<int> alternate_allowed = {0, 7, 1, 2, 3, 4, 5, 6};
    ASSERT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(operations, allowed, symmetry.epsilon));
    ASSERT_TRUE(ModuleSymmetry::FieldSymmetry::valid_unitary_subgroup(operations, alternate_allowed, symmetry.epsilon));
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    for (int operation = 0; operation < 8; ++operation) { ASSERT_EQ(symmetry.get_rotated_atom(operation, 0), 0); }
    Parallel_2D pv;
    const int n = 3;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), size, rank);
    const ModuleBase::Vector3<double> representative(0.25, 0, 0);
    const std::vector<ModuleBase::Vector3<double>> members = {
        representative, {0, 0.25, 0}, {-0.25, 0, 0}, {0, -0.25, 0}};
    const auto make_mapping = [&](const std::vector<int>& ordered_operations) {
        K_Vectors::UnitaryStarMap mapping;
        mapping.full_points = members;
        mapping.full_weights = {0.25, 0.25, 0.25, 0.25};
        mapping.representative_points = {representative};
        mapping.representative_indices = {0, 0, 0, 0};
        mapping.permitted_operations = ordered_operations;
        const bool mapped = ModuleSymmetry::FieldSymmetry::build_static_star_map(members,
            mapping.representative_points, operations, ordered_operations, mapping.representative_indices,
            symmetry.epsilon, mapping.member_operations, mapping.star_sizes);
        EXPECT_TRUE(mapped);
        if (!mapped) { return mapping; }
        std::map<int, ModuleBase::Vector3<double>> star;
        for (std::size_t member = 0; member < members.size(); ++member)
        { star[mapping.member_operations[member]] = members[member]; }
        for (const int operation : mapping.member_operations)
        {
            const auto selected = star.find(operation);
            const int packed_index = std::distance(star.begin(), selected);
            mapping.restoration_indices.push_back(packed_index);
        }
        return mapping;
    };
    const auto mapping = make_mapping(allowed);
    const auto alternate_mapping = make_mapping(alternate_allowed);
    ASSERT_EQ(mapping.member_operations.size(), 4u);
    ASSERT_EQ(alternate_mapping.member_operations.size(), 4u);
    const int member = 1;
    const int base_operation = mapping.member_operations[member];
    const int alternate_operation = alternate_mapping.member_operations[member];
    const int little_operation = 4;
    ASSERT_EQ(base_operation, 3);
    ASSERT_EQ(alternate_operation, 7);
    const auto product = operations[base_operation] * operations[little_operation];
    const auto wrong_product = operations[little_operation] * operations[base_operation];
    EXPECT_TRUE(product == operations[alternate_operation]);
    EXPECT_TRUE(wrong_product == operations[5]);
    EXPECT_FALSE(product == wrong_product);
    const auto base_arrival = members[member] * operations[base_operation];
    const auto alternate_arrival = members[member] * operations[alternate_operation];
    const auto wrong_arrival = members[member] * wrong_product;
    EXPECT_NEAR((base_arrival - representative).norm(), 0.0, 1e-14);
    EXPECT_NEAR((alternate_arrival - representative).norm(), 0.0, 1e-14);
    EXPECT_GT((wrong_arrival - representative).norm(), 0.4);

    const auto prepare_star = [&](K_Vectors& vectors, const K_Vectors::UnitaryStarMap& route) {
        vectors.set_nkstot(1);
        vectors.set_nks(1);
        vectors.kvec_d = {representative};
        vectors.ik2iktot = {0};
        const int pools = 1;
        const int pool = 0;
        const int spin = 1;
        vectors.para_k.kinfo(vectors.nkstot, pools, pool, rank, size, spin);
        vectors.kstars.resize(1);
        for (std::size_t index = 0; index < members.size(); ++index)
        {
            const int operation = route.member_operations[index];
            const auto arrival = members[index] * operations[operation];
            EXPECT_NEAR((arrival - representative).norm(), 0.0, 1e-14);
            vectors.kstars[0][operation] = members[index];
        }
        EXPECT_EQ(vectors.para_k.nks_np, 1);
    };
    K_Vectors base_star;
    K_Vectors alternate_star;
    prepare_star(base_star, mapping);
    prepare_star(alternate_star, alternate_mapping);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    ModuleSymmetry::Symmetry_rotation_k alternate_sewing;
    const int spin = 1;
    sewing.cal_Ms_for_operations(base_star, cell, pv, spin, allowed);
    alternate_sewing.cal_Ms_for_operations(alternate_star, cell, pv, spin, alternate_allowed);
    EXPECT_EQ(sewing.get_little_groups()[0], (std::vector<int>{0, 4}));
    EXPECT_EQ(alternate_sewing.get_little_groups()[0], (std::vector<int>{0, 4}));
    EXPECT_EQ(sewing.get_Ms()[0].count(alternate_operation), 0u);
    EXPECT_EQ(alternate_sewing.get_Ms()[0].count(base_operation), 0u);
    const auto cache = sewing.get_Ms();
    const auto alternate_cache = alternate_sewing.get_Ms();
    const auto generation = sewing.get_sewing_generation();
    const auto alternate_generation = alternate_sewing.get_sewing_generation();

    const auto gather = [&](const std::vector<Complex>& local) {
        std::vector<Complex> sparse(n * n, 0.0);
        std::vector<Complex> dense(n * n, 0.0);
        for (int column = 0; column < pv.get_col_size(); ++column)
        {
            for (int row = 0; row < pv.get_row_size(); ++row)
            {
                const int global_row = pv.local2global_row(row);
                const int global_column = pv.local2global_col(column);
                sparse[global_row + n * global_column] = local[row + pv.get_row_size() * column];
            }
        }
        const int count = n * n;
        Parallel_Reduce::reduce_comm(sparse.data(), dense.data(), count, MPI_SUM, pv.comm());
        return dense;
    };
    // Independent Cartesian p basis: a(d)=[z,-x,-y]^T=L*d_column.
    // a(d_row*G)=L*G^T*L^T*a(d). At the origin M has no Bloch phase.
    const double l[3][3] = {{0, 0, 1}, {-1, 0, 0}, {0, -1, 0}};
    const auto cartesian_m = [&](const ModuleBase::Matrix3& operation) {
        const double g[3][3] = {{operation.e11, operation.e12, operation.e13},
            {operation.e21, operation.e22, operation.e23}, {operation.e31, operation.e32, operation.e33}};
        std::vector<Complex> result(n * n, 0.0);
        for (int row = 0; row < n; ++row)
        {
            for (int column = 0; column < n; ++column)
            {
                for (int a = 0; a < n; ++a)
                { for (int b = 0; b < n; ++b) { result[row + n * column] += l[row][a] * g[b][a] * l[column][b]; } }
            }
        }
        return result;
    };
    const auto check_geometry_m = [&](const ModuleSymmetry::Symmetry_rotation_k& owner) {
        for (const auto& entry : owner.get_Ms()[0])
        {
            const auto actual = gather(entry.second);
            const auto expected = cartesian_m(operations[entry.first]);
            for (int element = 0; element < n * n; ++element)
            { EXPECT_NEAR(std::abs(actual[element] - expected[element]), 0.0, 1e-12); }
        }
    };
    check_geometry_m(sewing);
    check_geometry_m(alternate_sewing);
    const auto multiply = [n](const std::vector<Complex>& left, const std::vector<Complex>& right) {
        std::vector<Complex> result(n * n, 0.0);
        for (int row = 0; row < n; ++row)
        { for (int column = 0; column < n; ++column)
          { for (int inner = 0; inner < n; ++inner)
            { result[row + n * column] += left[row + n * inner] * right[inner + n * column]; } } }
        return result;
    };
    const auto m_a = gather(cache[0].at(base_operation));
    const auto m_h = gather(cache[0].at(little_operation));
    const auto m_b = gather(alternate_cache[0].at(alternate_operation));
    const auto correct_order = multiply(m_h, m_a);
    const auto wrong_order = multiply(m_a, m_h);
    double wrong_matrix_difference = 0.0;
    for (int element = 0; element < n * n; ++element)
    {
        EXPECT_NEAR(std::abs(m_b[element] - correct_order[element]), 0.0, 1e-12);
        wrong_matrix_difference += std::norm(m_b[element] - wrong_order[element]);
    }
    EXPECT_GT(wrong_matrix_difference, 1.0);
    std::vector<Complex> covariant = {1, Complex(0.2, 0.15), 0,
        Complex(0.2, -0.15), 2, 0, 0, 0, 3};
    std::vector<Complex> noncovariant = covariant;
    noncovariant[1 + n * 2] = Complex(0.35, 0.21);
    noncovariant[2 + n * 1] = std::conj(noncovariant[1 + n * 2]);
    const auto invariant_check = rotate_stored_reference(covariant, m_h, n);
    for (int element = 0; element < n * n; ++element)
    { EXPECT_NEAR(std::abs(invariant_check[element] - covariant[element]), 0.0, 1e-12); }
    for (int control = 0; control < 2; ++control)
    {
        const std::vector<Complex>& q = control == 0 ? covariant : noncovariant;
        std::vector<Complex> local_q(pv.get_local_size());
        for (int column = 0; column < pv.get_col_size(); ++column)
        { for (int row = 0; row < pv.get_row_size(); ++row)
          { local_q[row + pv.get_row_size() * column] = q[pv.local2global_row(row) + n * pv.local2global_col(column)]; } }
        const std::vector<std::vector<Complex>> source = {local_q};
        const auto preserved_source = source;
        const auto base_result = sewing.restore_unitary_dm_full_order(base_star, mapping, source, pv);
        const auto alternate_result = alternate_sewing.restore_unitary_dm_full_order(alternate_star, alternate_mapping, source, pv);
        const auto actual_a = gather(base_result[member]);
        const auto actual_b = gather(alternate_result[member]);
        const auto cartesian_a = cartesian_m(operations[base_operation]);
        const auto cartesian_b = cartesian_m(operations[alternate_operation]);
        auto expected_a = rotate_stored_reference(q, cartesian_a, n);
        auto expected_b = rotate_stored_reference(q, cartesian_b, n);
        const auto wrong_density = rotate_stored_reference(q, wrong_order, n);
        double difference = 0.0;
        double wrong_difference = 0.0;
        for (int element = 0; element < n * n; ++element)
        {
            expected_a[element] /= 4.0;
            expected_b[element] /= 4.0;
            EXPECT_NEAR(std::abs(actual_a[element] - expected_a[element]), 0.0, 1e-12);
            EXPECT_NEAR(std::abs(actual_b[element] - expected_b[element]), 0.0, 1e-12);
            difference += std::norm(actual_b[element] - actual_a[element]);
            wrong_difference += std::norm(actual_b[element] - wrong_density[element] / 4.0);
        }
        if (control == 0) { EXPECT_NEAR(difference, 0.0, 1e-24); }
        else { EXPECT_GT(difference, 1e-3); }
        EXPECT_GT(wrong_difference, 1e-3);
        EXPECT_EQ(source, preserved_source);
        EXPECT_EQ(sewing.get_Ms(), cache);
        EXPECT_EQ(alternate_sewing.get_Ms(), alternate_cache);
        EXPECT_EQ(sewing.get_sewing_generation(), generation);
        EXPECT_EQ(alternate_sewing.get_sewing_generation(), alternate_generation);
    }
}

int main(int argc, char** argv)
{
    int process_count = 0;
    int threads_per_process = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, threads_per_process, rank);
#ifdef __MPI
    // This isolated test creates no production pool/grid communicators.
    // Initialize their empty ownership state before the shared finalizer.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
