#include "../symm_rotation_k.h"
#include "../field_symmetry.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "gtest/gtest.h"
#include <limits>
#include <sstream>
#include <cstdint>
#include <chrono>
#include <cstdlib>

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

namespace
{
void check_exact_identity_copy(const bool perturb_identity)
{
    const int n = 2;
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    const auto local = [&pv](const std::vector<Complex>& dense) {
        std::vector<Complex> block(pv.get_local_size());
        for (int col = 0; col < pv.get_col_size(); ++col)
        {
            for (int row = 0; row < pv.get_row_size(); ++row)
            {
                block[row + col * pv.get_row_size()]
                    = dense[pv.local2global_row(row) + 2 * pv.local2global_col(col)];
            }
        }
        return block;
    };
    // Deliberately reverse operation ids: op 0 is nonidentity, op 1 is I.
    // A single globally owned off-diagonal value disqualifies all MPI ranks,
    // even when the deviation is far below any geometric epsilon.
    const std::vector<Complex> nonidentity = {0.0, Complex(0, 1), 1.0, 0.0};
    std::vector<Complex> identity = {1.0, 0.0, 0.0, 1.0};
    if (perturb_identity) { identity[1] = Complex(0.0, 1e-16); }
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing(
        {{{0, local(nonidentity)}, {1, local(identity)}}}, {{0, 1}}, 2, 2);
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(2);
    kv.set_nkstot(2);
    kv.ik2iktot = {0, 1};
    kv.kstars = {{{0, {-0.25, 0, 0}}, {1, {0.25, 0, 0}}}};
    K_Vectors::UnitaryStarMap map;
    map.full_points = {{-0.25, 0, 0}, {0.25, 0, 0}};
    map.representative_points = {{0.25, 0, 0}};
    map.full_weights = {0.5, 0.5};
    map.representative_indices = {0, 0};
    map.member_operations = {0, 1};
    map.restoration_indices = {0, 1};
    map.star_sizes = {2};
    map.permitted_operations = {0, 1};
    const std::vector<Complex> q = {1.7, Complex(0.2, 0.6), Complex(0.2, -0.6), 0.9};
    const std::vector<std::vector<Complex>> density = {local(q), local(q)};
    ModuleSymmetry::RestorationWorkCounts dm_work;
    const auto restored = sewing.restore_unitary_dm_full_order(kv, map, density, pv, dm_work);
    EXPECT_EQ(dm_work.identity_copy_members, perturb_identity ? 0U : 2U);
    EXPECT_EQ(dm_work.dense_members, perturb_identity ? 4U : 2U);
    const std::vector<std::vector<Complex>> expected = {
        local(rotate_stored_reference(q, nonidentity, n)),
        local(rotate_stored_reference(q, identity, n))};
    for (int spin = 0; spin < 2; ++spin)
    {
        for (int member = 0; member < 2; ++member)
        {
            ASSERT_EQ(restored[2 * spin + member].size(), expected[member].size());
            for (std::size_t i = 0; i < expected[member].size(); ++i)
            {
                EXPECT_NEAR(std::abs(restored[2 * spin + member][i] - 0.5 * expected[member][i]), 0, 1e-14);
            }
        }
    }
    Parallel_2D coefficient_layout;
    coefficient_layout.set(n, 1, 1, pv.blacs_ctxt);
    const Complex c[2] = {Complex(0.8, -0.1), Complex(0.2, 0.4)};
    std::vector<Complex> local_c(coefficient_layout.get_local_size());
    for (int row = 0; row < coefficient_layout.get_row_size(); ++row)
    {
        if (coefficient_layout.get_col_size() > 0)
        {
            local_c[row] = c[coefficient_layout.local2global_row(row)];
        }
    }
    const std::vector<std::vector<Complex>> coefficients(2, local_c);
    ModuleSymmetry::RestorationWorkCounts wfc_work;
    const auto wfc = sewing.restore_unitary_wfc_full_order(kv, map, coefficients, pv, coefficient_layout, wfc_work);
    EXPECT_EQ(wfc_work.identity_copy_members, dm_work.identity_copy_members);
    EXPECT_EQ(wfc_work.dense_members, dm_work.dense_members);
    for (int spin = 0; spin < 2; ++spin)
    {
        for (int member = 0; member < 2; ++member)
        {
            const auto& matrix = member == 0 ? nonidentity : identity;
            ASSERT_EQ(wfc[2 * spin + member].size(), local_c.size());
            if (coefficient_layout.get_col_size() == 0) { continue; }
            for (int row = 0; row < coefficient_layout.get_row_size(); ++row)
            {
                const int global_row = coefficient_layout.local2global_row(row);
                const Complex reference = std::conj(matrix[2 * global_row]) * c[0]
                    + std::conj(matrix[1 + 2 * global_row]) * c[1];
                EXPECT_NEAR(std::abs(wfc[2 * spin + member][row] - reference), 0, 1e-14);
            }
        }
    }
}
}

TEST(SymmetryDensityRestoration, ExactIdentityCopyUsesConsumedMatrixAndComplexStarWeight)
{
    check_exact_identity_copy(false);
}

TEST(SymmetryDensityRestoration, TinyNonidentityOnOneRankRetainsCollectiveDensePath)
{
    check_exact_identity_copy(true);
}

// Opt-in kernel comparison, never part of the normal unit suite. Example:
// OMP_NUM_THREADS=1 mpirun -np 2 ./MODULE_CELL_SYMMETRY_rotation_k
//   --gtest_also_run_disabled_tests --gtest_filter=*DISABLED_SyntheticIdentityKernelBenchmark
// ABACUS_RESTORE_BENCH_{BASIS,BANDS,REPS,EXTRA,REPEATS} override defaults below.
TEST(SymmetryDensityRestoration, DISABLED_SyntheticIdentityKernelBenchmark)
{
    const auto setting = [](const char* name, const int fallback) {
        const char* text = std::getenv(name);
        return text ? std::atoi(text) : fallback;
    };
    const int n = setting("ABACUS_RESTORE_BENCH_BASIS", 436);
    const int bands = setting("ABACUS_RESTORE_BENCH_BANDS", 112);
    const int representatives = setting("ABACUS_RESTORE_BENCH_REPS", 84);
    const int extra_members = setting("ABACUS_RESTORE_BENCH_EXTRA", 56);
    const int repeats = setting("ABACUS_RESTORE_BENCH_REPEATS", 2);
    ASSERT_GT(n, 0);
    ASSERT_GT(bands, 0);
    ASSERT_GT(representatives, 0);
    ASSERT_GE(extra_members, 0);
    ASSERT_LE(extra_members, representatives);
    ASSERT_GT(repeats, 0);
    Parallel_2D pv;
    pv.init(n, n, 1, MPI_COMM_WORLD);
    Parallel_2D coefficient_layout;
    coefficient_layout.set(n, bands, 1, pv.blacs_ctxt);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(pv.comm(), size, rank);
    std::vector<Complex> identity(pv.get_local_size(), 0.0);
    std::vector<Complex> phase_identity(pv.get_local_size(), 0.0);
    std::vector<Complex> q(pv.get_local_size());
    for (int col = 0; col < pv.get_col_size(); ++col)
    {
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            const int global_row = pv.local2global_row(row);
            const int global_col = pv.local2global_col(col);
            const int index = row + col * pv.get_row_size();
            identity[index] = global_row == global_col ? 1.0 : 0.0;
            phase_identity[index] = Complex(0.0, identity[index].real());
            q[index] = Complex(1.0 / (1.0 + std::abs(global_row - global_col)),
                0.01 * (global_row - global_col) / n);
        }
    }
    // Synthetic local p/d-sized supports: alternating 3- and 5-orbital
    // complex unitary blocks. The final partial shell retains its own width.
    for (int begin = 0, shell = 0; begin < n; ++shell)
    {
        const int width = std::min(shell % 2 == 0 ? 3 : 5, n - begin);
        const double normalization = 1.0 / std::sqrt(static_cast<double>(width));
        for (int col = 0; col < width; ++col)
        {
            for (int row = 0; row < width; ++row)
            {
                if (!pv.in_this_processor(begin + row, begin + col)) { continue; }
                const int local_row = pv.global2local_row(begin + row);
                const int local_col = pv.global2local_col(begin + col);
                const double phase = 2.0 * std::acos(-1.0) * row * col / width + 0.17 * row;
                phase_identity[local_row + local_col * pv.get_row_size()] = std::polar(normalization, phase);
            }
        }
        begin += width;
    }
    std::vector<Complex> c(coefficient_layout.get_local_size());
    for (std::size_t i = 0; i < c.size(); ++i) { c[i] = Complex(0.3 + 1e-5 * i, 0.2); }
    K_Vectors kv;
    kv.para_k.kpar = 1;
    kv.set_nks(representatives);
    kv.set_nkstot(representatives);
    K_Vectors::UnitaryStarMap map;
    map.permitted_operations = {0, 1};
    ModuleSymmetry::SewingMatrices matrices(representatives);
    for (int rep = 0; rep < representatives; ++rep)
    {
        const ModuleBase::Vector3<double> k((rep + 1.0) / (2 * representatives + 1.0), 0, 0);
        kv.ik2iktot.push_back(rep);
        kv.kstars.push_back({{0, k}});
        map.representative_points.push_back(k);
        map.star_sizes.push_back(rep < extra_members ? 2 : 1);
        matrices[rep][0] = identity;
        if (rep < extra_members)
        {
            kv.kstars.back()[1] = k * -1.0;
            matrices[rep][1] = phase_identity;
        }
        for (int operation = 0; operation < map.star_sizes.back(); ++operation)
        {
            map.full_points.push_back(operation == 0 ? k : k * -1.0);
            map.full_weights.push_back(1.0 / (representatives + extra_members));
            map.representative_indices.push_back(rep);
            map.member_operations.push_back(operation);
            map.restoration_indices.push_back(static_cast<int>(map.restoration_indices.size()));
        }
    }
    const std::vector<std::vector<Complex>> density(representatives, q);
    const std::vector<std::vector<Complex>> coefficients(representatives, c);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing(matrices, {}, 2, 1);
    ModuleSymmetry::RestorationWorkCounts dm_work;
    ModuleSymmetry::RestorationWorkCounts wfc_work;
    const auto fast_q = sewing.restore_unitary_dm_full_order(kv, map, density, pv, dm_work);
    const auto fast_c = sewing.restore_unitary_wfc_full_order(kv, map, coefficients, pv, coefficient_layout, wfc_work);
    ASSERT_EQ(dm_work.identity_copy_members, static_cast<std::size_t>(representatives));
    ASSERT_EQ(dm_work.dense_members, static_cast<std::size_t>(extra_members));
    ASSERT_EQ(wfc_work.identity_copy_members, dm_work.identity_copy_members);
    ModuleSymmetry::RestorationWorkCounts block_work;
    double maximum_q_error = 0.0;
    double maximum_q_reference = 0.0;
    const auto consume = [&](const int member, const std::vector<Complex>& block) {
        ASSERT_EQ(block.size(), fast_q[member].size());
        for (std::size_t i = 0; i < block.size(); ++i)
        {
            maximum_q_error = std::max(maximum_q_error, std::abs(block[i] - fast_q[member][i]));
            maximum_q_reference = std::max(maximum_q_reference, std::abs(fast_q[member][i]));
        }
    };
    sewing.visit_unitary_dm_blocks(kv, map, density, pv, consume, block_work);
    Parallel_Reduce::reduce_max(maximum_q_error);
    Parallel_Reduce::reduce_max(maximum_q_reference);
    const double relative_q_error = maximum_q_error / std::max(maximum_q_reference, 1e-300);
    EXPECT_LT(maximum_q_error, 1e-12);
    EXPECT_LT(relative_q_error, 1e-12);
    const auto timed_dm = [&](const bool blocks) {
        double elapsed = 0.0;
        for (int repeat = 0; repeat < repeats; ++repeat)
        {
            const auto start = std::chrono::steady_clock::now();
            if (blocks)
            {
                sewing.visit_unitary_dm_blocks(kv, map, density, pv,
                    [](int, const std::vector<Complex>&) {}, block_work);
            }
            else
            {
                const auto output = sewing.restore_unitary_dm_full_order(kv, map, density, pv, dm_work);
            }
            const auto end = std::chrono::steady_clock::now();
            double wall = std::chrono::duration<double>(end - start).count();
            Parallel_Reduce::reduce_max(wall);
            elapsed += wall;
        }
        return elapsed / repeats;
    };
    const double dense_dm_seconds = timed_dm(false);
    const double block_dm_seconds = timed_dm(true);
    if (rank == 0)
    {
        std::cout << "SyntheticBlockDensityBenchmark dense_dm_seconds=" << dense_dm_seconds
                  << " block_dm_seconds=" << block_dm_seconds
                  << " max_abs_error=" << maximum_q_error << " relative_error=" << relative_q_error
                  << " ratio=" << dense_dm_seconds / block_dm_seconds
                  << " block_members=" << block_work.block_members
                  << " identity_members=" << block_work.identity_copy_members
                  << " representative_gathers=" << block_work.representative_gathers
                  << " sewing_nonzeros=" << block_work.sewing_nonzeros
                  << " peak_density_elements=" << block_work.peak_density_elements << std::endl;
    }
    // Multiplying each representative's M by i changes only the WFC phase;
    // DMK is identical. This forces the dense route without a hidden switch.
    const auto timed = [&]() {
        double elapsed = 0.0;
        for (int repeat = 0; repeat < repeats; ++repeat)
        {
#ifdef __MPI
            const int ready = 1;
            int all_ready = 0;
            Parallel_Reduce::reduce_comm(&ready, &all_ready, 1, MPI_MIN, pv.comm());
#endif
            const auto start = std::chrono::steady_clock::now();
            const auto output_q = sewing.restore_unitary_dm_full_order(kv, map, density, pv, dm_work);
            const auto output_c = sewing.restore_unitary_wfc_full_order(kv, map, coefficients, pv,
                coefficient_layout, wfc_work);
            const auto end = std::chrono::steady_clock::now();
            double wall = std::chrono::duration<double>(end - start).count();
            Parallel_Reduce::reduce_max(wall);
            elapsed += wall;
        }
        return elapsed / repeats;
    };
    for (auto& representative : matrices)
    {
        for (auto& operation : representative)
        {
            for (auto& value : operation.second) { value *= Complex(0.0, 1.0); }
        }
    }
    sewing.set_density_rotations_for_testing(matrices, {}, 2, 1);
    const auto dense_q = sewing.restore_unitary_dm_full_order(kv, map, density, pv, dm_work);
    const auto dense_c = sewing.restore_unitary_wfc_full_order(kv, map, coefficients, pv, coefficient_layout, wfc_work);
    ASSERT_EQ(dm_work.identity_copy_members, 0U);
    ASSERT_EQ(dm_work.dense_members, map.full_points.size());
    double maximum_error = 0.0;
    for (std::size_t member = 0; member < map.full_points.size(); ++member)
    {
        for (std::size_t i = 0; i < fast_q[member].size(); ++i)
        {
            maximum_error = std::max(maximum_error, std::abs(fast_q[member][i] - dense_q[member][i]));
        }
        for (std::size_t i = 0; i < fast_c[member].size(); ++i)
        {
            maximum_error = std::max(maximum_error,
                std::abs(fast_c[member][i] - Complex(0.0, 1.0) * dense_c[member][i]));
        }
    }
    Parallel_Reduce::reduce_max(maximum_error);
    ASSERT_LT(maximum_error, 1e-12);
    const double dense_seconds = timed();
    for (auto& representative : matrices)
    {
        for (auto& operation : representative)
        {
            for (auto& value : operation.second) { value *= Complex(0.0, -1.0); }
        }
    }
    sewing.set_density_rotations_for_testing(matrices, {}, 2, 1);
    const double fast_seconds = timed();
    if (rank == 0)
    {
        std::cout << "SyntheticIdentityKernelBenchmark basis=" << n << " bands=" << bands
                  << " ranks=" << size << " representatives=" << representatives
                  << " members=" << map.full_points.size() << " repeats=" << repeats
                  << " max_error=" << maximum_error << " fast_seconds=" << fast_seconds
                  << " dense_seconds=" << dense_seconds << " speedup=" << dense_seconds / fast_seconds
                  << std::endl;
    }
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
            ModuleSymmetry::RestorationWorkCounts rejected_work;
            EXPECT_THROW(rotation.visit_unitary_dm_blocks(kv, mapping, inputs, pv,
                [](int, const std::vector<Complex>&) { ADD_FAILURE() << "Invalid source reached consumer"; },
                rejected_work), std::invalid_argument);

        }
        return;
    }
    const auto dense_rotated = rotate_stored_reference(density, rotation_matrix, n);
    auto expected_rotated = local(dense_rotated);
    auto expected_identity = local(density);
    for (auto& value : expected_rotated) { value *= 0.5; }
    for (auto& value : expected_identity) { value *= 0.5; }
    const auto restored = rotation.restore_unitary_dm_full_order(kv, mapping, inputs, pv);
    std::vector<std::vector<Complex>> streamed(restored.size());
    ModuleSymmetry::RestorationWorkCounts stream_work;
    rotation.visit_unitary_dm_blocks(kv, mapping, inputs, pv,
        [&](const int member, const std::vector<Complex>& block) { streamed[member] = block; }, stream_work);
    EXPECT_EQ(stream_work.identity_copy_members, static_cast<std::size_t>(channels));
    EXPECT_EQ(stream_work.block_members, static_cast<std::size_t>(channels));
    EXPECT_EQ(stream_work.dense_members, 0U);
    for (std::size_t member = 0; member < restored.size(); ++member)
    {
        ASSERT_EQ(streamed[member].size(), restored[member].size());
        for (std::size_t i = 0; i < streamed[member].size(); ++i)
        { EXPECT_NEAR(std::abs(streamed[member][i] - restored[member][i]), 0.0, 1e-12); }
    }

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
    const std::size_t expected_dm_calls = 2 * channels;
    const std::size_t expected_wfc_calls = channels;
    EXPECT_EQ(snapshot.restored_dm_gemm_calls(), expected_dm_calls);
    EXPECT_EQ(snapshot.restored_wfc_gemm_calls(), expected_wfc_calls);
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
    EXPECT_EQ(trial.restored_dm_gemm_calls(), expected_dm_calls);
    EXPECT_EQ(trial.restored_wfc_gemm_calls(), 0U);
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
    // A center just inside the right face has a different lattice image from x=0.
    atom.taud[0].x = 1.0 - 1.0e-9;
    sewing.cal_Ms_for_operations(kv, cell, pv, nspin, permitted);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0,1).x, -2.0);
    for (int diagonal = 0; diagonal < 2; ++diagonal)
    {
        if (pv.in_this_processor(diagonal,diagonal))
        {
            const int index = pv.global2local_row(diagonal) + pv.global2local_col(diagonal) * pv.get_row_size();
            EXPECT_NEAR(std::abs(sewing.get_Ms()[0].at(1)[index] - Complex(-1.0)), 0.0, 1e-12);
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
    // The true spatial identity must stay exact for p/d orbitals too. A
    // numerical C^dagger C basis conversion can otherwise leave a diagonal
    // 1 +/- epsilon and silently disable the exact-copy restoration route.
    const auto& identity_matrix = sewing.get_Ms()[0].at(0);
    for (int col = 0; col < pv.get_col_size(); ++col)
    {
        const int global_col = pv.local2global_col(col);
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            const int global_row = pv.local2global_row(row);
            const double diagonal = global_row == global_col ? 1.0 : 0.0;
            const Complex expected(diagonal, 0.0);
            EXPECT_EQ(identity_matrix[row + col * pv.get_row_size()], expected);
        }
    }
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
    K_Vectors::UnitaryStarMap density_map;
    density_map.full_points = members;
    density_map.representative_points = representatives;
    density_map.representative_indices = representative_indices;
    density_map.member_operations = member_operations;
    density_map.star_sizes = star_sizes;
    density_map.permitted_operations = operations;
    density_map.full_weights.assign(members.size(), 1.0 / members.size());
    std::vector<Complex> local_density(pv.get_local_size());
    for (std::size_t member = 0; member < members.size(); ++member)
    { density_map.restoration_indices.push_back(member); }
    for (int col = 0; col < pv.get_col_size(); ++col)
    {
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            const int i = pv.local2global_row(row);
            const int j = pv.local2global_col(col);
            local_density[row + col * pv.get_row_size()] = Complex(1.0 / (1 + std::abs(i-j)), 0.03*(i-j));
        }
    }
    const std::vector<std::vector<Complex>> representative_density = {local_density};
    const auto dense_density = sewing.restore_unitary_dm_full_order(kv, density_map, representative_density, pv);
    ModuleSymmetry::RestorationWorkCounts block_work;
    sewing.visit_unitary_dm_blocks(kv, density_map, representative_density, pv,
        [&](const int member, const std::vector<Complex>& block) {
            ASSERT_EQ(block.size(), dense_density[member].size());
            for (std::size_t i = 0; i < block.size(); ++i)
            { EXPECT_NEAR(std::abs(block[i] - dense_density[member][i]), 0.0, 1e-12); }
        }, block_work);
    EXPECT_EQ(block_work.block_members, members.size() - 1);
    EXPECT_EQ(block_work.identity_copy_members, 1U);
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

template <typename T>
T read_snapshot_scalar(std::istream& input)
{
    T value = T();
    input.read(reinterpret_cast<char*>(&value), sizeof(T));
    EXPECT_TRUE(input.good());
    return value;
}

void check_snapshot_identity(std::istream& input, const ModuleRT::UnitaryStateIdentity& identity,
                             const std::string& magic)
{
    char bytes[8];
    input.read(bytes, 8);
    EXPECT_EQ(std::string(bytes,8),magic);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),UINT64_C(0x0102030405060708));
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),identity.electronic_step);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),identity.scf_iteration);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),identity.source_version);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),identity.sewing_generation);
    EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),identity.time);
    EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),identity.a_ha.x);
    EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),identity.a_ha.y);
    EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),identity.a_ha.z);
}

void check_snapshot_layout(std::istream& input, const Parallel_2D& layout)
{
    const std::vector<int> expected = {layout.get_global_row_size(),layout.get_global_col_size(),
        layout.get_row_size(),layout.get_col_size(),layout.get_block_size(),
        layout.get_dim0(),layout.get_dim1(),layout.get_coord_row(),layout.get_coord_col()};
    for (const auto value : expected) { EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),value); }
    for (int row = 0; row < layout.get_row_size(); ++row)
    { EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),layout.local2global_row(row)); }
    for (int col = 0; col < layout.get_col_size(); ++col)
    { EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),layout.local2global_col(col)); }
}

void check_snapshot_blocks(std::istream& input,
                           const std::vector<std::vector<std::complex<double>>>& expected)
{
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),expected.size());
    for (const auto& block : expected)
    {
        EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(input),block.size());
        for (const auto& value : block)
        {
            EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),value.real());
            EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(input),value.imag());
        }
    }
}

void check_snapshot_roundtrip(const ModuleRT::UnitaryFullState& state,
                              const Parallel_2D& layout, const Parallel_2D& coefficients)
{
    const auto saved_c = state.coefficients();
    const auto saved_q = state.dmk();
    std::stringstream stream;
    ModuleRT::write_unitary_state_snapshot(stream,state,layout,coefficients,saved_q,saved_q);
    check_snapshot_identity(stream,state.identity(),"RTFS0001");
    check_snapshot_layout(stream,layout);
    check_snapshot_layout(stream,coefficients);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(stream),state.full_points().size());
    for (const auto& point : state.full_points())
    {
        EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(stream),point.x);
        EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(stream),point.y);
        EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(stream),point.z);
    }
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(stream),state.weights().nr);
    EXPECT_EQ(read_snapshot_scalar<std::uint64_t>(stream),state.weights().nc);
    for (int k = 0; k < state.weights().nr; ++k)
    {
        for (int band = 0; band < state.weights().nc; ++band)
        { EXPECT_DOUBLE_EQ(read_snapshot_scalar<double>(stream),state.weights()(k,band)); }
    }
    check_snapshot_blocks(stream,saved_c);
    check_snapshot_blocks(stream,saved_q);
    check_snapshot_blocks(stream,saved_q);
    check_snapshot_blocks(stream,saved_q);
    EXPECT_EQ(stream.peek(),std::char_traits<char>::eof());
    std::stringstream edm;
    std::vector<const std::complex<double>*> blocks;
    for (const auto& block : saved_q) { blocks.push_back(block.data()); }
    ModuleRT::write_unitary_edmk_snapshot(edm,state,layout,blocks);
    check_snapshot_identity(edm,state.identity(),"RTED0001");
    check_snapshot_layout(edm,layout);
    check_snapshot_blocks(edm,saved_q);
    EXPECT_EQ(edm.peek(),std::char_traits<char>::eof());
    EXPECT_EQ(state.coefficients(),saved_c);
    EXPECT_EQ(state.dmk(),saved_q);
    std::stringstream rejected;
    const std::vector<std::vector<std::complex<double>>> empty;
    EXPECT_THROW(ModuleRT::write_unitary_state_snapshot(rejected,state,layout,coefficients,empty,saved_q),std::invalid_argument);
    EXPECT_TRUE(rejected.str().empty());
    const std::vector<const std::complex<double>*> absent;
    EXPECT_THROW(ModuleRT::write_unitary_edmk_snapshot(rejected,state,layout,absent),std::invalid_argument);
    rejected.setstate(std::ios::badbit);
    EXPECT_THROW(ModuleRT::write_unitary_state_snapshot(rejected,state,layout,coefficients,saved_q,saved_q),std::runtime_error);
}

// Synthetic matrices exercise dressing independently of a particular orbital
// representation; the actual geometry/cache key still comes from production.
class SnapshotMatrixTestAccess : public ModuleSymmetry::Symmetry_rotation_k
{
public:
    void replace_cached_matrix(const std::vector<Complex>& matrix)
    {
        this->Ms_.at(0).at(1) = matrix;
    }
};

void check_finite_center_snapshot(const bool glide, const int spin)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.latvec = ModuleBase::Matrix3(2.7,0,0.4,0,2.1,0,0,0,1);
    cell.lat0 = 1.0;
    cell.nat = 2;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[2]{0,0};
    cell.st.iat2ia = new int[2]{0,1};
    atom.na = 2;
    atom.nw = 1;
    atom.stapos_wf = 0;
    atom.iw2l = {0};
    atom.taud = {{0,0,0}, {0,0.5,0}};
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
    const auto operation = glide ? ModuleBase::Matrix3(-1,0,0,0,1,0,0,0,-1) : ModuleBase::Matrix3();
    symmetry.gmatrix[1] = operation;
    symmetry.kgmatrix[0] = ModuleBase::Matrix3();
    symmetry.kgmatrix[1] = operation;
    symmetry.gtrans[0] = {0,0,0};
    symmetry.gtrans[1] = {0,0.5,0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    ASSERT_EQ(symmetry.get_rotated_atom(1,0), 1);
    ASSERT_EQ(symmetry.get_rotated_atom(1,1), 0);
    Parallel_2D layout;
    layout.init(2,2,1,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    K_Vectors kv;
    const ModuleBase::Vector3<double> k(0.21,0.34,0);
    const int channels = spin == 2 ? 2 : 1;
    kv.set_nkstot(channels);
    kv.set_nks(channels);
    kv.kvec_d.assign(channels,k);
    kv.kstars = {{{0,k}}};
    const ModuleBase::Vector3<double> target(-k.x,k.y,-k.z);
    if (glide) { kv.kstars = {{{0,k},{1,target}}}; }
    kv.ik2iktot.resize(channels);
    for (int channel = 0; channel < channels; ++channel) { kv.ik2iktot[channel] = channel; }
    const int pools = 1;
    const int pool = 0;
    int spatial_points = 1;
    kv.para_k.kinfo(spatial_points, pools, pool, rank, size, spin);
    SnapshotMatrixTestAccess sewing;
    const std::vector<int> permitted = {0,1};
    if (glide)
    {
        const int spatial_count = kv.para_k.nks_np;
        if (rank == 0) { kv.para_k.nks_np = 2; }
        EXPECT_THROW(sewing.cal_Ms_for_operations(kv,cell,layout,spin,permitted), std::invalid_argument);
        kv.para_k.nks_np = spatial_count;
    }
    sewing.cal_Ms_for_operations(kv, cell, layout, spin, permitted);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0,1).y, 0.0);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(1,1).y, 1.0);
    const auto& static_matrix = sewing.get_Ms().at(0).at(1);
    const auto frozen = static_matrix;
    const auto generation = sewing.get_sewing_generation();
    const double ax = glide ? 0.0 : 0.15;
    const ModuleBase::Vector3<double> a(ax,0.32,0);
    const double lat0 = 1.0;
    const double pi = std::acos(-1.0);
    using Layer = ModuleSymmetry::Symmetry_rotation_k::SewingTimeLayer;
    const auto snapshot = sewing.make_shg_sewing_snapshot(kv, cell, layout, spin, permitted, a, 3, Layer::Propagation);
    EXPECT_EQ(snapshot.geometry_generation, generation);
    EXPECT_EQ(snapshot.electronic_step, 3);
    EXPECT_EQ(snapshot.time_layer, Layer::Propagation);
    EXPECT_DOUBLE_EQ(snapshot.a_cartesian_ha.y, a.y);
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            if (!layout.in_this_processor(row,col)) { continue; }
            const int index = layout.global2local_row(row) + layout.global2local_col(col) * layout.get_row_size();
            const auto phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
                atom.taud[col], atom.taud[row], cell.latvec, lat0, a);
            const Complex actual = static_matrix[index] * phase;
            // Independent affine/Bloch oracle in Cartesian units. L=0 or (0,1,0).
            Complex expected = 0.0;
            if (row == 1 && col == 0) { expected = std::polar(1.0, 0.336); }
            if (row == 0 && col == 1) { expected = std::polar(1.0, -2.0*pi*0.34 - 0.336); }
            EXPECT_NEAR(std::abs(actual - expected), 0.0, 1e-12);
            const Complex from_snapshot = snapshot.matrices.at(0).at(1)[index];
            EXPECT_NEAR(std::abs(from_snapshot - expected), 0.0, 1e-12);
        }
    }
    // Identity is preserved bit-for-bit at nonzero A, rather than accumulating
    // |phase|^2 roundoff that would disable the exact copy path.
    std::vector<Complex> synthetic(layout.get_local_size());
    for (int col = 0; col < layout.get_col_size(); ++col)
    {
        const int global_col = layout.local2global_col(col);
        for (int row = 0; row < layout.get_row_size(); ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int index = row + col * layout.get_row_size();
            EXPECT_EQ(snapshot.matrices.at(0).at(0)[index],
                Complex(global_row == global_col ? 1.0 : 0.0));
            synthetic[index] = Complex(0.3 + global_row, -0.7 + global_col);
        }
    }
    sewing.replace_cached_matrix(synthetic);
    const auto dressed = sewing.make_shg_sewing_snapshot(kv, cell, layout, spin, permitted,
        a, 3, Layer::Propagation);
    for (int col = 0; col < layout.get_col_size(); ++col)
    {
        const int global_col = layout.local2global_col(col);
        for (int row = 0; row < layout.get_row_size(); ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int index = row + col * layout.get_row_size();
            const Complex actual = dressed.matrices.at(0).at(1)[index];
            if (global_row == global_col)
            {
                EXPECT_EQ(actual, synthetic[index]);
            }
            else
            {
                const Complex phase = ModuleSymmetry::FieldSymmetry::shg_center_sewing_phase(
                    atom.taud[global_col], atom.taud[global_row], cell.latvec, lat0, a);
                EXPECT_NEAR(std::abs(actual - synthetic[index] * phase), 0.0, 1e-12);
            }
        }
    }
    sewing.replace_cached_matrix(frozen);
    // A-dependent dressing must not overwrite static geometry cache/generation.
    EXPECT_EQ(static_matrix, frozen);
    EXPECT_EQ(sewing.get_sewing_generation(), generation);
    const ModuleBase::Vector3<double> endpoint_a = a * 2.0;
    const auto endpoint = sewing.make_shg_sewing_snapshot(kv, cell, layout, spin, permitted,
                                                         endpoint_a, 3, Layer::Endpoint);
    EXPECT_EQ(endpoint.time_layer, Layer::Endpoint);
    EXPECT_EQ(endpoint.geometry_generation, generation);
    double field_change = 0.0;
    for (std::size_t i = 0; i < static_matrix.size(); ++i)
    {
        field_change = std::max(field_change, std::abs(endpoint.matrices.at(0).at(1)[i]
                                                       - snapshot.matrices.at(0).at(1)[i]));
    }
    Parallel_Reduce::reduce_max(field_change);
    EXPECT_GT(field_change, 0.1);
    EXPECT_EQ(snapshot.time_layer, Layer::Propagation);
    EXPECT_DOUBLE_EQ(snapshot.a_cartesian_ha.y, a.y);
    EXPECT_EQ(static_matrix, frozen);
    auto invalid_a = a;
    if (rank == 0) { invalid_a.x = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(sewing.make_shg_sewing_snapshot(kv, cell, layout, spin, permitted,
                                                invalid_a, 3, Layer::Endpoint), std::invalid_argument);
    if (size > 1)
    {
        const int inconsistent_step = rank == 0 ? 4 : 3;
        EXPECT_THROW(sewing.make_shg_sewing_snapshot(kv, cell, layout, spin, permitted,
                                                    a, inconsistent_step, Layer::Endpoint), std::invalid_argument);
    }
    EXPECT_EQ(sewing.get_sewing_generation(), generation);
    if (glide)
    {
        // Independent full view, not the identity-only propagation star map.
        // Third point is fixed by both operations; never deduplicate its ops.
        K_Vectors full_grid;
        int full_spatial_count = 3;
        full_grid.para_k.kinfo(full_spatial_count,pools,pool,rank,size,spin);
        full_grid.set_nkstot(3*channels);
        full_grid.set_nks(3*channels);
        full_grid.nkstot_nospin = 3;
        full_grid.kstars = {{{0,target}},{{0,k}},{{0,{0,k.y,0}}}};
        for (int channel=0; channel<channels; ++channel)
        {
            full_grid.kvec_d.push_back(target);
            full_grid.kvec_d.push_back(k);
            full_grid.kvec_d.push_back({0,k.y,0});
            for (int point=0; point<3; ++point)
            {
                full_grid.isk.push_back(channel);
                full_grid.ik2iktot.push_back(3*channel+point);
            }
        }
        const auto original_stars = full_grid.kstars;
        const auto original_points = full_grid.kvec_d;
        const auto full_audit = ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
            full_grid,cell,layout,spin,permitted,a,3,Layer::Propagation);
        ASSERT_EQ(full_audit.pairs.size(),6u);
        ASSERT_EQ(full_audit.snapshot.matrices.size(),3u);
        for (const auto& pair : full_audit.pairs)
        {
            const int expected_target = pair.operation == 0 || pair.source == 2 ? pair.source : 1-pair.source;
            EXPECT_EQ(pair.target,expected_target);
            EXPECT_DOUBLE_EQ(pair.reciprocal_shift.norm2(),0.0);
            EXPECT_EQ(full_audit.snapshot.matrices[pair.source].count(pair.operation),1u);
        }
        EXPECT_EQ(full_audit.snapshot.matrices[1].at(1),snapshot.matrices[0].at(1));
        EXPECT_EQ(full_grid.kstars,original_stars);
        EXPECT_EQ(full_grid.kvec_d,original_points);
        EXPECT_EQ(sewing.get_sewing_generation(),generation);
        EXPECT_EQ(sewing.get_Ms()[0].at(1),frozen);

        K_Vectors wrapped_grid;
        wrapped_grid = full_grid;
        for (int channel=0; channel<channels; ++channel) { wrapped_grid.kvec_d[3*channel].x+=1.0; }
        const auto wrapped_audit = ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
            wrapped_grid,cell,layout,spin,permitted,a,3,Layer::Propagation);
        for (const auto& pair : wrapped_audit.pairs)
        {
            const int expected_shift = pair.operation == 1 && pair.source != 2 ? -1 : 0;
            EXPECT_EQ(pair.reciprocal_shift.x,expected_shift);
            EXPECT_EQ(pair.reciprocal_shift.y,0);
            EXPECT_EQ(pair.reciprocal_shift.z,0);
        }
        K_Vectors duplicate_grid;
        duplicate_grid = full_grid;
        for (int channel=0; channel<channels; ++channel)
        { duplicate_grid.kvec_d[3*channel+2]=duplicate_grid.kvec_d[3*channel]; }
        EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
            duplicate_grid,cell,layout,spin,permitted,a,3,Layer::Propagation),std::invalid_argument);
        K_Vectors missing_grid;
        missing_grid = full_grid;
        for (int channel=0; channel<channels; ++channel) { missing_grid.kvec_d[3*channel].x+=0.01; }
        EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
            missing_grid,cell,layout,spin,permitted,a,3,Layer::Propagation),std::invalid_argument);
        if (size > 1)
        {
            K_Vectors reordered_grid;
            reordered_grid = full_grid;
            if (rank == 0)
            {
                for (int channel=0; channel<channels; ++channel)
                { std::swap(reordered_grid.kvec_d[3*channel],reordered_grid.kvec_d[3*channel+1]); }
            }
            EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
                reordered_grid,cell,layout,spin,permitted,a,3,Layer::Propagation),std::invalid_argument);
            const std::vector<int> inconsistent_operations = rank == 0 ? std::vector<int>{0} : permitted;
            EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
                full_grid,cell,layout,spin,inconsistent_operations,a,3,Layer::Propagation),std::invalid_argument);
        }
        if (channels == 2)
        {
            K_Vectors wrong_spin_grid;
            wrong_spin_grid = full_grid;
            if (rank == 0) { std::swap(wrong_spin_grid.kvec_d[3],wrong_spin_grid.kvec_d[4]); }
            EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
                wrong_spin_grid,cell,layout,spin,permitted,a,3,Layer::Propagation),std::invalid_argument);
        }
        const std::vector<ModuleBase::Matrix3> crystal_operations = {symmetry.gmatrix[0], symmetry.gmatrix[1]};
        const std::vector<ModuleBase::Vector3<double>> translations = {symmetry.gtrans[0],symmetry.gtrans[1]};
        const std::vector<int> types = {0,0};
        const std::vector<std::vector<int>> maps = {{0,1},{1,0}};
        const std::vector<ModuleBase::Vector3<double>> directions = {{0,1,0}};
        const auto complete = ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
            crystal_operations,translations,cell.latvec,atom.taud,types,maps,directions,1e-12);
        EXPECT_EQ(complete,permitted);
        const auto conservative = ModuleSymmetry::FieldSymmetry::static_unitary_operation_indices(
            crystal_operations,cell.latvec,atom.taud,maps,directions,1e-12);
        EXPECT_EQ(conservative,(std::vector<int>{0}));
        K_Vectors::UnitaryStarMap map;
        map.full_points = {target,k};
        map.full_weights = {0.5,0.5};
        map.representative_points = {k};
        map.representative_indices = {0,0};
        map.member_operations = {1,0};
        map.restoration_indices = {1,0};
        map.star_sizes = {2};
        map.permitted_operations = permitted;
        Parallel_2D coefficients;
        coefficients.set(2,1,1,layout.blacs_ctxt);
        const Complex c[2] = {Complex(0.7,0.1), Complex(0.2,-0.3)};
        std::vector<Complex> local_c(coefficients.get_local_size());
        for (int row = 0; row < 2; ++row)
        {
            if (coefficients.in_this_processor(row,0))
            { local_c[coefficients.global2local_row(row)] = c[row]; }
        }
        std::vector<Complex> local_q(layout.get_local_size());
        for (int col = 0; col < 2; ++col)
        {
            for (int row = 0; row < 2; ++row)
            {
                if (layout.in_this_processor(row,col))
                {
                    const int index = layout.global2local_row(row) + layout.global2local_col(col)*layout.nrow;
                    local_q[index] = 1.6*std::conj(c[row])*c[col];
                }
            }
        }
        const std::vector<std::vector<Complex>> input_c(channels,local_c);
        std::vector<std::vector<Complex>> input_q(channels,local_q);
        ModuleBase::matrix weights(channels,1);
        for (int channel = 0; channel < channels; ++channel)
        {
            weights(channel,0) = 1.6*(channel+1);
            for (auto& value : input_q[channel]) { value *= channel+1; }
        }
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.electronic_step = 3;
        identity.scf_iteration = 2;
        identity.source_version = 12;
        identity.sewing_generation = generation;
        identity.time = 0.2;
        identity.a_ha = endpoint_a;
        const auto state = ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,
            input_c,input_q,identity,layout,coefficients,endpoint);
        check_snapshot_roundtrip(state,layout,coefficients);
        const Complex reference[2] = {std::polar(1.0,-0.672)*c[1],
                                      std::polar(1.0,2.0*pi*0.34+0.672)*c[0]};
        for (int channel = 0; channel < channels; ++channel)
        {
            for (int row = 0; row < 2; ++row)
            {
                if (coefficients.in_this_processor(row,0))
                {
                    const int index = coefficients.global2local_row(row);
                    EXPECT_NEAR(std::abs(state.coefficients()[2*channel][index]-reference[row]),0.0,1e-12);
                    EXPECT_NEAR(std::abs(state.coefficients()[2*channel+1][index]-c[row]),0.0,1e-12);
                }
            }
            for (int col = 0; col < 2; ++col)
            {
                for (int row = 0; row < 2; ++row)
                {
                    if (layout.in_this_processor(row,col))
                    {
                        const int index = layout.global2local_row(row) + layout.global2local_col(col)*layout.nrow;
                        const Complex reference_q = 0.8*(channel+1)*std::conj(reference[row])*reference[col];
                        EXPECT_NEAR(std::abs(state.dmk()[2*channel][index]-reference_q),0.0,1e-12);
                    }
                }
            }
            EXPECT_DOUBLE_EQ(state.weights()(2*channel,0),0.8*(channel+1));
            EXPECT_DOUBLE_EQ(state.weights()(2*channel+1,0),0.8*(channel+1));
        }
        EXPECT_DOUBLE_EQ(state.weights()(0,0),0.8);
        EXPECT_DOUBLE_EQ(state.weights()(1,0),0.8);
        const auto full_psi = ModuleRT::make_unitary_psi(state,layout,coefficients);
        EXPECT_EQ(full_psi->get_nk(),2*channels);
        auto trial_identity = identity;
        trial_identity.layer = ModuleRT::UnitaryStateLayer::Trial;
        const std::vector<std::vector<Complex>> no_coefficients;
        const auto trial = ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,
            no_coefficients,input_q,trial_identity,layout,coefficients,endpoint);
        EXPECT_EQ(trial.dmk(),state.dmk());
        EXPECT_TRUE(trial.coefficients().empty());
        std::stringstream rejected_snapshot;
        EXPECT_THROW(ModuleRT::write_unitary_state_snapshot(rejected_snapshot,trial,layout,coefficients,input_q,input_q),std::logic_error);
        EXPECT_THROW(ModuleRT::make_unitary_psi(trial,layout,coefficients), std::invalid_argument);
        auto wrong_field = identity;
        wrong_field.a_ha = a;
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            wrong_field,layout,coefficients,endpoint), std::invalid_argument);
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            wrong_field,layout,coefficients,snapshot), std::invalid_argument);
        auto bad = endpoint;
        if (rank == 0) { ++bad.layout_descriptor[4]; }
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            identity,layout,coefficients,bad), std::invalid_argument);
        bad = endpoint;
        if (rank == 0) { bad.matrices[0][1][0] = Complex(std::numeric_limits<double>::quiet_NaN(),0); }
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            identity,layout,coefficients,bad), std::invalid_argument);
        bad = endpoint;
        if (rank == 0) { ++bad.geometry_integers[0]; }
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            identity,layout,coefficients,bad), std::invalid_argument);
        const auto saved_point = kv.kvec_d[0];
        kv.kvec_d[0].x += 0.01;
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            identity,layout,coefficients,endpoint), std::invalid_argument);
        kv.kvec_d[0] = saved_point;
        sewing.invalidate_unitary_sewing_cache();
        identity.sewing_generation = sewing.get_sewing_generation();
        EXPECT_THROW(ModuleRT::restore_shg_unitary_state(sewing,kv,map,weights,input_c,input_q,
            identity,layout,coefficients,endpoint), std::invalid_argument);
        EXPECT_DOUBLE_EQ(state.weights()(0,0),0.8);
    }
}

TEST(SymmetryDensityRestoration, FiniteACenterPhaseMatchesProductionFractionalTranslation)
{ check_finite_center_snapshot(false,1); }

TEST(SymmetryDensityRestoration, FiniteAGlideRestoresOwningWavefunctionsAndDensity)
{ check_finite_center_snapshot(true,1); }

TEST(SymmetryDensityRestoration, FiniteAGlideRestoresBothCollinearSpinChannels)
{ check_finite_center_snapshot(true,2); }

static void check_c3_sewing(const int spin)
{
    const int centers = spin == 4 ? 3 : 1;
    const int basis = spin == 4 ? 6 : 1;
    UnitCell cell;
    Atom atom;
    cell.atoms=&atom;
    cell.ntype=1;
    cell.nat=centers;
    cell.lmax=0;
    cell.lat0=1.0;
    cell.latvec=ModuleBase::Matrix3();
    cell.st.iat2it=new int[centers]{};
    cell.st.iat2ia=new int[centers]{};
    atom.na=centers;
    atom.nw=1;
    atom.stapos_wf=0;
    atom.iw2l={0};
    for (int atom_index = 0; atom_index < centers; ++atom_index)
    {
        cell.st.iat2ia[atom_index] = atom_index;
        const double x = atom_index / 3.0;
        atom.taud.emplace_back(x, x, x);
    }
    int counts[1]={centers};
    int starts[1]={0};
    double positions[9]={};
    double rotated[9]={};
    auto& symmetry=cell.symm;
    symmetry.nat=centers;
    symmetry.ntype=1;
    symmetry.na=counts;
    symmetry.istart=starts;
    symmetry.newpos=positions;
    symmetry.rotpos=rotated;
    symmetry.nrotk=3;
    symmetry.nrotk_anti=0;
    symmetry.gmatrix[0]=ModuleBase::Matrix3();
    symmetry.gmatrix[1]=ModuleBase::Matrix3(0,1,0,0,0,1,1,0,0);
    symmetry.gmatrix[2]=symmetry.gmatrix[1]*symmetry.gmatrix[1];
    for (int op=0; op<3; ++op)
    {
        symmetry.kgmatrix[op]=symmetry.gmatrix[op];
        const double shift = spin == 4 ? op / 3.0 : 0.0;
        symmetry.gtrans[op]={shift,shift,shift};
    }
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    Parallel_2D layout;
    layout.init(basis,basis,1,MPI_COMM_WORLD);
    int ranks=0;
    int rank=0;
    Parallel_Reduce::communicator_info(layout.comm(),ranks,rank);
    K_Vectors full;
    int spatial=3;
    const int pools=1;
    const int pool=0;
    full.para_k.kinfo(spatial,pools,pool,rank,ranks,spin);
    full.set_nks(3);
    full.set_nkstot(3);
    full.nkstot_nospin=3;
    full.kvec_d={{0.13,0.27,0.41},{1.41,0.13,0.27},{0.27,0.41,0.13}};
    full.isk={0,0,0};
    full.ik2iktot={0,1,2};
    const std::vector<int> permitted={0,1,2};
    const ModuleBase::Vector3<double> a(0.12,0.12,0.12);
    const auto layer=ModuleSymmetry::SewingTimeLayer::Endpoint;
    const auto audit=ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        full,cell,layout,spin,permitted,a,1,layer);
    ASSERT_EQ(audit.pairs.size(),9u);
    for (const auto& pair : audit.pairs)
    {
        // Independent coordinate permutation oracle, without matrix inverse.
        const int expected=(pair.source+3-pair.operation)%3;
        EXPECT_EQ(pair.target,expected);
        const auto source=full.kvec_d[pair.source];
        const auto target=full.kvec_d[pair.target];
        const auto member_to_rep=target*symmetry.kgmatrix[pair.operation]-source;
        EXPECT_NEAR(member_to_rep.x,std::round(member_to_rep.x),1e-14);
        EXPECT_NEAR(member_to_rep.y,std::round(member_to_rep.y),1e-14);
        EXPECT_NEAR(member_to_rep.z,std::round(member_to_rep.z),1e-14);
        if (pair.source==0 && pair.operation==2)
        { EXPECT_EQ(pair.reciprocal_shift.x,-1); }
        if (pair.source==0 && pair.operation==1)
        { EXPECT_EQ(pair.target,2); } // Forward rotation would incorrectly pick 1.
    }

    if (spin != 4) { return; }
    const auto static_audit=ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        full,cell,layout,spin,permitted,ModuleBase::Vector3<double>(),1,layer);
    std::vector<ModuleBase::Vector3<double>> requests;
    std::vector<int> request_operations;
    for (int frame=0;frame<3;++frame)
    {
        for (int op=0;op<3;++op) { requests.push_back(full.kvec_d[frame]); request_operations.push_back(op); }
    }
    int visited=0;
    ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(cell,layout,requests,request_operations,
        [&](const int request,const std::vector<Complex>& matrix) {
            const auto& reference=static_audit.snapshot.matrices[request/3].at(request%3);
            ASSERT_EQ(matrix.size(),reference.size());
            for (std::size_t i=0;i<matrix.size();++i) { EXPECT_LT(std::abs(matrix[i]-reference[i]),1e-13); }
            ++visited;
        });
    EXPECT_EQ(visited,9);
    atom.taud[1].x+=0.01;
    EXPECT_THROW(ModuleSymmetry::Symmetry_rotation_k::visit_static_spinor_matrices(
        cell,layout,requests,request_operations,[](int,const std::vector<Complex>&) {}),std::invalid_argument);
    atom.taud[1].x-=0.01;
    // Analytic lift of the 120-degree rotation about (1,1,1).
    const Complex u[2][2] = {{Complex(.5,-.5), Complex(-.5,-.5)},
                             {Complex(.5,-.5), Complex(.5,.5)}};
    for (int frame = 0; frame < 3; ++frame)
    {
        for (int op = 1; op <= 2; ++op)
        {
            const auto& matrix = audit.snapshot.matrices[frame].at(op);
            for (int col = 0; col < layout.ncol; ++col)
            {
                const int input = layout.local2global_col(col);
                const int initial_atom = input / 2;
                const int final_atom = (initial_atom + op) % 3;
                const int image = (initial_atom + op) / 3;
                const double angle = .12 * (final_atom-initial_atom)
                                     - 2.0 * ModuleBase::PI * .81 * image;
                const Complex phase = std::polar(1.0,angle);
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int output = layout.local2global_row(row);
                    Complex expected = 0.0;
                    if (output / 2 == final_atom)
                    {
                        // Principal lift of g^2 is U^dagger = -U^2.
                        const Complex lift = op == 1 ? u[output%2][input%2]
                                                     : std::conj(u[input%2][output%2]);
                        expected = phase * lift;
                    }
                    EXPECT_NEAR(std::abs(matrix[row+layout.nrow*col]-expected),0.0,1e-12);
                }
            }
        }
    }
}

TEST(SymmetryDensityRestoration, FullAuditC3RoutingUsesProductionMemberToRepresentativeConvention)
{
    check_c3_sewing(1);
}

TEST(SymmetryDensityRestoration, SpinorScrewC3LiftWithWrappedMember)
{
    check_c3_sewing(4);
}

TEST(SymmetryDensityRestoration, FiniteANoncommutingAffineCompositionWithReciprocalWraps)
{
    // D4 rotations/reflections in xy, times a half-z translation. This is
    // noncommuting, field-preserving, and has a nontrivial affine Bloch cocycle.
    // Explicit operator frames are not a production irreducible k mesh.
    const int n = 8;
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(2.4,0,0,0,2.4,0,0,0,3.1);
    cell.nat = n;
    cell.ntype = 1;
    cell.lmax = 0;
    cell.st.iat2it = new int[n]{};
    cell.st.iat2ia = new int[n];
    atom.na = n;
    atom.nw = 1;
    atom.stapos_wf = 0;
    atom.iw2l = {0};
    const ModuleBase::Vector3<double> plane[] = {{0.25,0.25,0},{0.75,0.25,0},
                                               {0.75,0.75,0},{0.25,0.75,0}};
    for (int i = 0; i < n; ++i)
    {
        cell.st.iat2ia[i] = i;
        auto center = plane[i%4];
        center.z = i/4*0.5;
        atom.taud.push_back(center);
    }
    auto& symmetry = cell.symm;
    int counts[1] = {n};
    int starts[1] = {0};
    double positions[3*n] = {};
    double rotated[3*n] = {};
    symmetry.nat = n;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated;
    symmetry.nrotk = 16;
    symmetry.nrotk_anti = 0;
    const ModuleBase::Matrix3 quarter(0,1,0,-1,0,0,0,0,1);
    const ModuleBase::Matrix3 reflection(1,0,0,0,-1,0,0,0,1);
    ModuleBase::Matrix3 power;
    std::vector<int> permitted;
    for (int turn = 0; turn < 4; ++turn)
    {
        symmetry.gmatrix[turn] = power;
        symmetry.gmatrix[turn+4] = power*reflection;
        power = power*quarter;
    }
    for (int op = 0; op < 16; ++op)
    {
        if (op >= 8) { symmetry.gmatrix[op] = symmetry.gmatrix[op-8]; }
        symmetry.kgmatrix[op] = symmetry.gmatrix[op];
        symmetry.gtrans[op] = {0,0,op/8*0.5};
        permitted.push_back(op);
    }
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry,&atom);
    std::vector<std::vector<int>> atom_maps(16,std::vector<int>(n));
    for (int op = 0; op < 16; ++op)
    { for (int i = 0; i < n; ++i) { atom_maps[op][i] = symmetry.get_rotated_atom(op,i); } }
    const std::vector<ModuleBase::Matrix3> operations(symmetry.gmatrix,symmetry.gmatrix+16);
    const std::vector<ModuleBase::Vector3<double>> translations(symmetry.gtrans,symmetry.gtrans+16);
    const std::vector<int> types(n,0);
    const std::vector<ModuleBase::Vector3<double>> directions = {{0,0,1}};
    const auto selected = ModuleSymmetry::FieldSymmetry::complete_unitary_operation_indices(
        operations,translations,cell.latvec,atom.taud,types,atom_maps,directions,1e-12);
    ASSERT_EQ(selected,permitted);
    Parallel_2D layout;
    layout.init(n,n,2,MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(),size,rank);
    K_Vectors kv;
    const ModuleBase::Vector3<double> k(0.37,0.41,0.23);
    kv.set_nks(8);
    kv.set_nkstot(8);
    const auto wrap = [](ModuleBase::Vector3<double> point) {
        point.x -= std::floor(point.x);
        point.y -= std::floor(point.y);
        point.z -= std::floor(point.z);
        return point;
    };
    kv.kstars.resize(8);
    for (int frame = 0; frame < 8; ++frame)
    {
        const auto q = wrap(k*operations[frame]);
        kv.kvec_d.push_back(q);
        kv.ik2iktot.push_back(frame);
        for (int op = 0; op < 16; ++op)
        {
            const auto inverse = operations[op].Inverse();
            kv.kstars[frame][op] = wrap(q*inverse);
        }
    }
    kv.para_k.kinfo(kv.nkstot,1,0,rank,size,1);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const ModuleBase::Vector3<double> a(0,0,0.29);
    const auto snapshot = sewing.make_shg_sewing_snapshot(kv,cell,layout,1,permitted,
        a,7,ModuleSymmetry::SewingTimeLayer::Endpoint);
    std::vector<std::vector<std::vector<Complex>>> matrices(8,std::vector<std::vector<Complex>>(16));
    for (int frame = 0; frame < 8; ++frame)
    {
        for (int op = 0; op < 16; ++op)
        {
            std::vector<Complex> send(n*n,0.0);
            matrices[frame][op].resize(n*n);
            const auto& local = snapshot.matrices[frame].at(op);
            for (int col = 0; col < layout.get_col_size(); ++col)
            {
                for (int row = 0; row < layout.get_row_size(); ++row)
                {
                    const int i = layout.local2global_row(row);
                    const int j = layout.local2global_col(col);
                    send[i+n*j] = local[row+col*layout.get_row_size()];
                }
            }
            Parallel_Reduce::reduce_comm(send.data(),matrices[frame][op].data(),n*n,MPI_SUM,layout.comm());
            // Independent affine action including return-lattice and center
            // phases, for every k frame. It detects a sign or lost global phase.
            for (int j = 0; j < n; ++j)
            {
                const int mapped = atom_maps[op][j];
                const auto lattice_return = atom.taud[j]*operations[op]+translations[op]-atom.taud[mapped];
                const double phase = -2.0*ModuleBase::PI*(kv.kvec_d[frame]*lattice_return)
                    +3.1*a.z*(atom.taud[mapped].z-atom.taud[j].z);
                for (int i = 0; i < n; ++i)
                {
                    const Complex expected = i == mapped ? std::polar(1.0,phase) : Complex(0);
                    EXPECT_NEAR(std::abs(matrices[frame][op][i+n*j]-expected),0.0,1e-12);
                }
            }
        }
    }
    // A mirror in y followed by half a z translation squares to one full
    // z translation. The spin lift of its axial pi rotation contributes -I.
    Parallel_2D spin_layout;
    const int spin_basis = 2 * n;
    spin_layout.init(spin_basis, spin_basis, 2, layout.comm());
    ModuleSymmetry::Symmetry_rotation_k spin_sewing;
    const auto spin_snapshot = spin_sewing.make_shg_sewing_snapshot(
        kv, cell, spin_layout, 4, permitted, a, 7, ModuleSymmetry::SewingTimeLayer::Endpoint);
    std::vector<std::vector<Complex>> glide(2);
    const int frames[2] = {4, 0};
    for (int step = 0; step < 2; ++step)
    {
        const auto& local = spin_snapshot.matrices[frames[step]].at(12);
        std::vector<Complex> tile(spin_basis * spin_basis);
        for (int col = 0; col < spin_layout.ncol; ++col)
        {
            for (int row = 0; row < spin_layout.nrow; ++row)
            {
                const int global = spin_layout.local2global_row(row) + spin_basis * spin_layout.local2global_col(col);
                tile[global] = local[row + spin_layout.nrow * col];
            }
        }
        glide[step].resize(tile.size());
        Parallel_Reduce::reduce_comm(tile.data(), glide[step].data(), tile.size(), MPI_SUM, layout.comm());
    }
    const Complex glide_phase = -std::polar(1.0, -2.0 * ModuleBase::PI * k.z);
    for (int row = 0; row < spin_basis; ++row)
    {
        for (int col = 0; col < spin_basis; ++col)
        {
            Complex twice = 0.0;
            for (int mid = 0; mid < spin_basis; ++mid)
            {
                twice += glide[1][row + mid * spin_basis] * glide[0][mid + col * spin_basis];
            }
            const Complex expected = row == col ? glide_phase : Complex(0.0);
            EXPECT_NEAR(std::abs(twice - expected), 0.0, 1e-12);
        }
    }
    int noncommuting_pairs = 0;
    int nontrivial_cocycles = 0;
    double maximum_residual = 0.0;
    double missing_cocycle_error = 0.0;
    double wrong_frame_error = 0.0;
    double reversed_order_error = 0.0;
    for (int left = 0; left < 16; ++left)
    {
        for (int right = 0; right < 16; ++right)
        {
            // Apply left then right in row-vector convention. Product AO
            // matrices act in reverse order and at DIFFERENT output k frames.
            const auto product_rotation = operations[left]*operations[right];
            const auto product_translation = translations[left]*operations[right]+translations[right];
            int composed = -1;
            for (int candidate = 0; candidate < 16; ++candidate)
            {
                bool equal = true;
                for (int axis = 0; axis < 3; ++axis)
                {
                    ModuleBase::Vector3<double> unit;
                    unit[axis] = 1.0;
                    equal &= (unit*product_rotation-unit*operations[candidate]).norm() < 1e-12;
                }
                const auto delta = product_translation-translations[candidate];
                equal &= std::abs(delta.z-std::round(delta.z)) < 1e-12;
                if (equal) { ASSERT_EQ(composed,-1); composed = candidate; }
            }
            ASSERT_GE(composed,0);
            const auto extra_translation = product_translation-translations[composed];
            const auto q_final = kv.kvec_d[composed%8];
            const Complex cocycle = std::polar(1.0,-2.0*ModuleBase::PI*(q_final*extra_translation));
            if (std::abs(cocycle-Complex(1)) > 0.1) { ++nontrivial_cocycles; }
            if ((k*product_rotation-k*operations[right]*operations[left]).norm() > 0.1) { ++noncommuting_pairs; }
            for (int col = 0; col < n; ++col)
            {
                for (int row = 0; row < n; ++row)
                {
                    Complex actual = 0;
                    Complex wrong_frame = 0;
                    Complex reversed_order = 0;
                    for (int mid = 0; mid < n; ++mid)
                    {
                        actual += matrices[composed%8][right][row+n*mid]
                            *matrices[left%8][left][mid+n*col];
                        wrong_frame += matrices[0][right][row+n*mid]*matrices[0][left][mid+n*col];
                        reversed_order += matrices[left%8][left][row+n*mid]
                            *matrices[composed%8][right][mid+n*col];
                    }
                    const Complex expected = cocycle*matrices[composed%8][composed][row+n*col];
                    maximum_residual = std::max(maximum_residual,std::abs(actual-expected));
                    missing_cocycle_error = std::max(missing_cocycle_error,
                        std::abs(actual-matrices[composed%8][composed][row+n*col]));
                    wrong_frame_error = std::max(wrong_frame_error,std::abs(wrong_frame-expected));
                    reversed_order_error = std::max(reversed_order_error,std::abs(reversed_order-expected));
                }
            }
        }
    }
    EXPECT_GT(noncommuting_pairs,0);
    EXPECT_GT(nontrivial_cocycles,0);
    EXPECT_LT(maximum_residual,1e-12);
    EXPECT_GT(missing_cocycle_error,0.1);
    EXPECT_GT(wrong_frame_error,0.1);
    EXPECT_GT(reversed_order_error,0.1);
    std::cout << "FiniteAComposition max_residual=" << maximum_residual
              << " missing_cocycle=" << missing_cocycle_error
              << " wrong_frame=" << wrong_frame_error
              << " reversed_order=" << reversed_order_error << std::endl;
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


TEST(SymmetryDensityRestoration, RealSpaceSectorUsesOnlyThePermittedUnitarySubgroup)
{
    UnitCell cell;
    Atom atom;
    cell.atoms = &atom;
    cell.nat = 1;
    cell.ntype = 1;
    cell.st.iat2it = new int[1]{0};
    cell.st.iat2ia = new int[1]{0};
    atom.na = 1;
    atom.taud = {{0, 0, 0}};
    int counts[1] = {1};
    int starts[1] = {0};
    double positions[3] = {};
    double rotated[3] = {};
    auto& symmetry = cell.symm;
    symmetry.nat = 1;
    symmetry.ntype = 1;
    symmetry.na = counts;
    symmetry.istart = starts;
    symmetry.newpos = positions;
    symmetry.rotpos = rotated;
    symmetry.nrotk = 3;
    symmetry.gmatrix[0] = ModuleBase::Matrix3();
    symmetry.gmatrix[1] = ModuleBase::Matrix3(0, 1, 0, 0, 0, 1, 1, 0, 0);
    symmetry.gmatrix[2] = symmetry.gmatrix[1] * symmetry.gmatrix[1];
    for (int i = 0; i < 3; ++i) { symmetry.gtrans[i] = {0, 0, 0}; }
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    std::vector<ModuleSymmetry::TC> cells;
    for (int x = -1; x <= 1; ++x)
    {
        for (int y = -1; y <= 1; ++y)
        {
            for (int z = -1; z <= 1; ++z) { cells.push_back({{x, y, z}}); }
        }
    }
    ModuleSymmetry::Symmetry_rotation_k rotation;
    const std::vector<int> identity = {0};
    const std::vector<int> cyclic = {0, 1, 2};
    const ModuleSymmetry::Tap pair(0, 0);
    rotation.find_unitary_sector(symmetry, &atom, cell.st, cells, cyclic);
    EXPECT_EQ(rotation.get_irreducible_sector().at(pair).size(), 11U);
    rotation.find_unitary_sector(symmetry, &atom, cell.st, cells, identity);
    EXPECT_EQ(rotation.get_irreducible_sector().at(pair).size(), 27U);
    const std::vector<int> not_closed = {0, 1};
    const std::vector<int> antiunitary = {0, 3};
    EXPECT_THROW(rotation.find_unitary_sector(symmetry, &atom, cell.st, cells, not_closed), std::invalid_argument);
    EXPECT_THROW(rotation.find_unitary_sector(symmetry, &atom, cell.st, cells, antiunitary), std::invalid_argument);
    // Operations retain their original indices; they are not repacked to 0/1.
    symmetry.nrotk = 4;
    symmetry.gmatrix[1] = ModuleBase::Matrix3(-1, 0, 0, 0, -1, 0, 0, 0, -1);
    symmetry.gmatrix[2] = ModuleBase::Matrix3(-1, 0, 0, 0, 1, 0, 0, 0, 1);
    symmetry.gmatrix[3] = ModuleBase::Matrix3(1, 0, 0, 0, -1, 0, 0, 0, -1);
    symmetry.gtrans[3] = {0, 0, 0};
    ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, &atom);
    const std::vector<int> sparse_indices = {0, 3};
    rotation.find_unitary_sector(symmetry, &atom, cell.st, cells, sparse_indices);
    EXPECT_EQ(rotation.get_irreducible_sector().at(pair).size(), 15U);
    cell.atoms = nullptr;
}
