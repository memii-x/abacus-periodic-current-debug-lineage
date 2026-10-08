#include "../unitary_covariance_diagnostics.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "gtest/gtest.h"
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

// No mesh generation in this synthetic geometry fixture. These virtual
// symbols are the same lightweight link seams as the rotation-k tests.
void ModuleCell::ReciprocalGrid::renew(const int&) { ADD_FAILURE(); }
void K_Vectors::renew(const int&) { ADD_FAILURE(); }
void K_Vectors::reduce_by_symmetry(const UnitCell&, const ModuleSymmetry::Symmetry&,
    bool, std::string&, bool&, const int, std::ofstream&) { ADD_FAILURE(); }

namespace
{
int test_rank = 0;
using Complex = std::complex<double>;

K_Vectors::UnitaryStarMap gamma_map()
{
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {{0, 0, 0}};
    mapping.representative_points = {{0, 0, 0}};
    mapping.representative_indices = {0};
    mapping.member_operations = {0};
    mapping.star_sizes = {1};
    mapping.permitted_operations = {0, 1, 2};
    return mapping;
}

void initialize_layout(Parallel_2D& layout, const int n)
{
#ifdef __MPI
    layout.init(n, n, 1, MPI_COMM_WORLD);
#else
    layout.set_serial(n, n);
#endif
}

std::vector<Complex> localize(const std::vector<Complex>& dense, const Parallel_2D& layout)
{
    std::vector<Complex> local(layout.get_local_size());
    const int n = layout.get_global_row_size();
    for (int column = 0; column < layout.get_col_size(); ++column)
    {
        for (int row = 0; row < layout.get_row_size(); ++row)
        {
            const int global_row = layout.local2global_row(row);
            const int global_column = layout.local2global_col(column);
            local[row + column * layout.get_row_size()] = dense[global_row + global_column * n];
        }
    }
    return local;
}
}

TEST(UnitaryCovarianceDiagnostics, SamplingIsBoundedAndLayerSpecific)
{
    std::vector<int> samples;
    for (int step = 0; step <= 320; ++step)
    {
        if (ModuleRT::sample_unitary_covariance(step, 1, ModuleRT::UnitaryStateLayer::Trial, 80))
        { samples.push_back(step); }
    }
    EXPECT_EQ(samples, (std::vector<int>{0, 1, 80, 160, 240, 320}));
    EXPECT_FALSE(ModuleRT::sample_unitary_covariance(0, 0, ModuleRT::UnitaryStateLayer::Trial, 80));
    EXPECT_FALSE(ModuleRT::sample_unitary_covariance(1, 2, ModuleRT::UnitaryStateLayer::Trial, 80));
    EXPECT_TRUE(ModuleRT::sample_unitary_covariance(80, 3, ModuleRT::UnitaryStateLayer::Accepted, 80));
    EXPECT_THROW(ModuleRT::sample_unitary_covariance(1, 1, ModuleRT::UnitaryStateLayer::Trial, 0), std::invalid_argument);
}

TEST(UnitaryCovarianceDiagnostics, CoverageIsNotZeroAndSamplingIsDeterministic)
{
    auto mapping = gamma_map();
    const std::vector<ModuleBase::Matrix3> operations(3);
    const std::vector<std::vector<int>> little = {{0, 1, 2}};
    auto plan = ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, little, {{0, 1}});
    ASSERT_EQ(plan.size(), 2u);
    EXPECT_EQ(plan[0].status, "measured_partial_cache");
    EXPECT_EQ(plan[0].legal_count, 2);
    EXPECT_EQ(plan[0].cached_count, 1);
    EXPECT_EQ(plan[1].operation_b, 1);
    plan = ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, little, {{0}});
    EXPECT_EQ(plan[0].status, "missing_cached_operation");
    EXPECT_EQ(plan[1].status, "missing_cached_operation");
    EXPECT_FALSE(plan[1].measured);
    mapping.permitted_operations = {0};
    plan = ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, {{0}}, {{0}});
    EXPECT_EQ(plan[0].status, "no_eligible_representative");
    mapping.representative_points.push_back({0.2, 0, 0});
    mapping.star_sizes.push_back(0);
    EXPECT_THROW(ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, {{0}, {0}}, {{0}, {0}}), std::invalid_argument);
    mapping = gamma_map();
    mapping.full_points.resize(3);
    mapping.representative_points.resize(3);
    mapping.representative_indices = {0, 1, 2};
    mapping.member_operations = {0, 0, 0};
    mapping.star_sizes = {1, 1, 1};
    plan = ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8,
        {{0, 1}, {0, 1}, {0, 1}}, {{0, 1}, {0, 1}, {0, 1}});
    ASSERT_EQ(plan.size(), 4u);
    EXPECT_EQ(plan[0].representative, 0);
    EXPECT_EQ(plan[2].representative, 1);
    EXPECT_EQ(plan[0].total_representatives, 3);
    EXPECT_EQ(plan[0].sampled_representatives, 2);
}

TEST(UnitaryCovarianceDiagnostics, NonSelfInverseMappingAndNontrivialMemberPriority)
{
    auto mapping = gamma_map();
    const ModuleBase::Matrix3 cyclic(0, 1, 0, 0, 0, 1, 1, 0, 0);
    const ModuleBase::Matrix3 inverse = cyclic * cyclic;
    const std::vector<ModuleBase::Matrix3> operations = {ModuleBase::Matrix3(), cyclic, inverse};
    mapping.representative_points = {{0.1, 0.2, 0.3}};
    const auto full = mapping.representative_points[0] * inverse;
    mapping.full_points = {full};
    mapping.member_operations = {1};
    auto plan = ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, {{0}}, {{1}});
    EXPECT_EQ(plan[0].status, "no_eligible_representative");
    mapping.member_operations = {2};
    EXPECT_THROW(ModuleRT::plan_unitary_covariance(mapping, operations, 1e-8, {{0}}, {{2}}), std::invalid_argument);
    // Synthetic multiple operations map each member to Gamma. A nonidentity
    // base is prioritized despite the lower-index representative member.
    mapping = gamma_map();
    mapping.full_points.push_back({0, 0, 0});
    mapping.representative_indices.push_back(0);
    mapping.member_operations.push_back(1);
    mapping.star_sizes = {2};
    const std::vector<ModuleBase::Matrix3> gamma_operations(3);
    plan = ModuleRT::plan_unitary_covariance(mapping, gamma_operations, 1e-8, {{0, 1}}, {{0, 1, 2}});
    EXPECT_EQ(plan[1].member, 1);
    EXPECT_EQ(plan[1].operation_a, 1);
    EXPECT_EQ(plan[1].legal_count, 2);
    EXPECT_EQ(plan[1].eligible_members, 2);
}

TEST(UnitaryCovarianceDiagnostics, RealKernelSpinSumDifferenceAndInputImmutability)
{
    Parallel_2D layout;
    initialize_layout(layout, 2);
    auto mapping = gamma_map();
    mapping.permitted_operations = {0, 1};
    ModuleSymmetry::Symmetry symmetry;
    symmetry.nrotk = 2;
    symmetry.kgmatrix[0] = ModuleBase::Matrix3();
    symmetry.kgmatrix[1] = ModuleBase::Matrix3(-1, 0, 0, 0, 1, 0, 0, 0, 1);
    symmetry.epsilon = 1e-8;
    const auto identity = localize({1, 0, 0, 1}, layout);
    const auto sign = localize({1, 0, 0, -1}, layout);
    ModuleSymmetry::Symmetry_rotation_k sewing;
    sewing.set_density_rotations_for_testing({{{0, identity}, {1, sign}}}, {{0, 1}}, 2, 2);
    const auto up = localize({2, Complex(1, 0.5), Complex(1, -0.5), 3}, layout);
    const auto down = localize({2, Complex(-1, -0.5), Complex(-1, 0.5), 3}, layout);
    const std::vector<std::vector<Complex>> density = {up, down};
    const auto before = density;
    const auto cache = sewing.get_Ms();
    ModuleRT::UnitaryCovarianceFrame frame;
    frame.source.layer = ModuleRT::UnitaryStateLayer::Trial;
    frame.source.electronic_step = 0;
    frame.source.scf_iteration = 1;
    frame.source.source_version = 12;
    frame.source.sewing_generation = sewing.get_sewing_generation();
    const auto records = ModuleRT::collect_unitary_covariance(frame, density, 2, mapping, symmetry, sewing, layout);
    ASSERT_EQ(records.size(), 8u);
    EXPECT_NEAR(records[0].max_abs, std::sqrt(5.0), 1e-13);
    EXPECT_NEAR(records[0].frobenius, std::sqrt(10.0), 1e-13);
    EXPECT_DOUBLE_EQ(records[2].frobenius, 0.0);
    EXPECT_NEAR(records[3].frobenius, 2.0 * records[0].frobenius, 1e-13);
    EXPECT_EQ(records[0].channel, "spin0");
    EXPECT_EQ(records[2].channel, "charge");
    EXPECT_EQ(records[3].channel, "magnetic");
    EXPECT_EQ(density, before);
    EXPECT_EQ(sewing.get_Ms(), cache);
    EXPECT_EQ(frame.source.sewing_generation, sewing.get_sewing_generation());
    auto malformed = density;
    if (test_rank == 0 && !malformed[0].empty()) { malformed[0][0] = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(ModuleRT::collect_unitary_covariance(frame, malformed, 2, mapping, symmetry, sewing, layout), std::invalid_argument);
    auto divergent = frame;
    if (test_rank == 0) { ++divergent.source.source_version; }
#ifdef __MPI
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    if (size > 1)
    { EXPECT_THROW(ModuleRT::collect_unitary_covariance(divergent, density, 2, mapping, symmetry, sewing, layout), std::invalid_argument); }
#endif
}

TEST(UnitaryCovarianceDiagnostics, EmptyBlocksCoverageAndWriterFailures)
{
    Parallel_2D layout;
    initialize_layout(layout, 1);
    auto mapping = gamma_map();
    mapping.permitted_operations = {0};
    ModuleSymmetry::Symmetry symmetry;
    symmetry.nrotk = 1;
    symmetry.kgmatrix[0] = ModuleBase::Matrix3();
    symmetry.epsilon = 1e-8;
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const auto scalar = localize({1}, layout);
    sewing.set_density_rotations_for_testing({{{0, scalar}}}, {{0}}, 1, 1);
    ModuleRT::UnitaryCovarianceFrame frame;
    frame.source.scf_iteration = 1;
    frame.source.source_version = 1;
    frame.source.sewing_generation = sewing.get_sewing_generation();
    const auto records = ModuleRT::collect_unitary_covariance(frame, {scalar}, 1, mapping, symmetry, sewing, layout);
    ASSERT_EQ(records.size(), 1u);
    EXPECT_EQ(records[0].status, "no_eligible_representative");
    std::ostringstream output;
    std::ostream* writer = nullptr;
    if (test_rank == 0) { writer = &output; }
    ModuleRT::write_unitary_covariance(writer, frame, records, layout);
    if (writer) { EXPECT_NE(output.str().find("\tNA\tNA\tNA\tNA"), std::string::npos); }
    output.setstate(std::ios::badbit);
    EXPECT_THROW(ModuleRT::write_unitary_covariance(writer, frame, records, layout), std::invalid_argument);
    std::ofstream missing;
    const bool root = test_rank == 0;
    EXPECT_THROW(ModuleRT::prepare_unitary_covariance_output(missing,
        "__missing_unitary_covariance_directory__/test.tsv", root, layout), std::invalid_argument);
}

int main(int argc, char** argv)
{
    int processes = 1;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, test_rank);
#ifdef __MPI
    // No application pool/grid communicator is owned by this isolated test.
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
