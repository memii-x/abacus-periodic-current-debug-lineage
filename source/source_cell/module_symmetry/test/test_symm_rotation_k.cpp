#include "../symm_rotation_k.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "gtest/gtest.h"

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
