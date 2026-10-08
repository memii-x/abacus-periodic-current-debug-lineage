#include "source_lcao/module_rt/endpoint_potential_diagnostics.h"
#include "source_base/matrix.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_parameter/input_parameter.h"
#include "gtest/gtest.h"
#include <complex>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace
{
int test_rank = 0;
int test_process_count = 1;
int projection_calls = 0;

// A controlled projector tests orchestration only, not cal_gint_vl physics.
void controlled_projector(const double* potential, hamilt::HContainer<double>* scratch)
{
    ++projection_calls;
    EXPECT_DOUBLE_EQ(scratch->get_wrapper()[0], 0.0);
    EXPECT_DOUBLE_EQ(scratch->get_wrapper()[1], 0.0);
    scratch->get_wrapper()[0] += 2.0 * potential[0];
    scratch->get_wrapper()[1] += 3.0 * potential[1];
}

void zero_grid_projector(const double*, hamilt::HContainer<double>* scratch)
{
    ++projection_calls;
    scratch->set_zero();
}

template <typename T>
hamilt::HContainer<T> make_layout()
{
    hamilt::HContainer<T> result(1);
    hamilt::AtomPair<T> pair(0, 0);
    pair.set_size(2, 1);
    pair.get_HR_values(0, 0, 0);
    result.insert_pair(pair);
    result.allocate(nullptr, true);
    result.get_wrapper()[0] = T(5.0);
    result.get_wrapper()[1] = T(7.0);
    return result;
}

Input_para supported_input()
{
    Input_para input;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.dft_functional = "PBE";
    input.td_stype = 2;
    return input;
}
}

TEST(EndpointPotentialDiagnostics, ScopeRejectsUnsupportedConfigurations)
{
    auto input = supported_input();
    EXPECT_EQ(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, true), nullptr);
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 3, false, false, true), nullptr);
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, true, false, true), nullptr);
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, true, true), nullptr);
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, false), nullptr);
    input.gint_precision = "mixed";
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, true), nullptr);
    input.gint_precision = "double";
    input.dft_functional = "default";
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, true), nullptr);
    input.dft_functional = "PBE";
    input.mdp.md_type = "npt";
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, true), nullptr);
    input.mdp.md_type = "nvt";
    input.vl_in_h = false;
    EXPECT_NE(ModuleRT::endpoint_potential_scope_rejection(input, 2, false, false, true), nullptr);
}

TEST(EndpointPotentialDiagnostics, TwoSpinsUseIndependentZeroScratchAndPreserveLiveLayouts)
{
    auto up = make_layout<double>();
    auto down = make_layout<double>();
    const std::vector<hamilt::HContainer<double>*> layouts = {&up, &down};
    ModuleBase::matrix potential(2, 2);
    potential(0, 0) = 1.0;
    potential(0, 1) = -2.0;
    potential(1, 0) = -4.0;
    potential(1, 1) = 0.5;
    projection_calls = 0;
    const auto result = ModuleRT::collect_endpoint_potential_delta(potential, true, 2, 2, layouts, controlled_projector);
    ASSERT_EQ(result.size(), 2);
    EXPECT_EQ(projection_calls, 2);
    EXPECT_DOUBLE_EQ(result[0].potential_max_ry, 2.0);
    EXPECT_DOUBLE_EQ(result[0].local_hr_max_ry, 6.0);
    EXPECT_DOUBLE_EQ(result[1].potential_max_ry, 4.0);
    EXPECT_DOUBLE_EQ(result[1].local_hr_max_ry, 8.0);
    EXPECT_DOUBLE_EQ(up.get_wrapper()[0], 5.0);
    EXPECT_DOUBLE_EQ(up.get_wrapper()[1], 7.0);
    EXPECT_DOUBLE_EQ(down.get_wrapper()[0], 5.0);
    EXPECT_DOUBLE_EQ(down.get_wrapper()[1], 7.0);
    EXPECT_DOUBLE_EQ(potential(0, 1), -2.0);
    EXPECT_DOUBLE_EQ(potential(1, 0), -4.0);
}

TEST(EndpointPotentialDiagnostics, ComplexLayoutRemainsUnmodified)
{
    auto live = make_layout<std::complex<double>>();
    live.get_wrapper()[0] = std::complex<double>(5.0, 9.0);
    const std::vector<hamilt::HContainer<std::complex<double>>*> layouts = {&live};
    ModuleBase::matrix potential(1, 2);
    potential(0, 0) = 1.0;
    potential(0, 1) = 2.0;
    const auto result = ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 2, layouts, controlled_projector);
    ASSERT_EQ(result.size(), 1);
    EXPECT_DOUBLE_EQ(result[0].local_hr_max_ry, 6.0);
    EXPECT_EQ(live.get_wrapper()[0], std::complex<double>(5.0, 9.0));
}

TEST(EndpointPotentialDiagnostics, RejectsBadInputsBeforeProjection)
{
    auto live = make_layout<double>();
    const std::vector<hamilt::HContainer<double>*> layouts = {&live};
    ModuleBase::matrix potential(1, 2);
    projection_calls = 0;
    EXPECT_THROW(ModuleRT::collect_endpoint_potential_delta(potential, false, 1, 2, layouts, controlled_projector),
        std::runtime_error);
    EXPECT_THROW(ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 3, layouts, controlled_projector),
        std::runtime_error);
    if (test_rank == 0) { potential(0, 0) = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 2, layouts, controlled_projector),
        std::runtime_error);
    EXPECT_EQ(projection_calls, 0);
}

TEST(EndpointPotentialDiagnostics, NativeOrbitalLayoutUsesIndependentRectangularScratch)
{
    Parallel_Orbitals orbitals;
    orbitals.set_serial(3, 3);
    const int atom_begin[] = {0, 1};
    const int atom_count = 2;
    const int orbital_count = 3;
    orbitals.set_atomic_trace(atom_begin, atom_count, orbital_count);
    const std::vector<int> ijr = {1, 0, 1, 1, 0, 0, 0};
    hamilt::HContainer<std::complex<double>> live(&orbitals, nullptr, &ijr);
    ASSERT_EQ(live.get_nnr(), 2);
    live.get_wrapper()[0] = std::complex<double>(5.0, 6.0);
    live.get_wrapper()[1] = std::complex<double>(7.0, 8.0);
    const std::vector<hamilt::HContainer<std::complex<double>>*> layouts = {&live};
    ModuleBase::matrix potential(1, 2);
    potential(0, 0) = 1.0;
    potential(0, 1) = 2.0;
    const auto result = ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 2, layouts, controlled_projector);
    ASSERT_EQ(result.size(), 1);
    EXPECT_DOUBLE_EQ(result[0].local_hr_max_ry, 6.0);
    EXPECT_EQ(live.get_wrapper()[0], std::complex<double>(5.0, 6.0));
    EXPECT_EQ(live.get_wrapper()[1], std::complex<double>(7.0, 8.0));
    EXPECT_EQ(live.get_ijr_info(), ijr);
}

TEST(EndpointPotentialDiagnostics, WorldMaxUsesDifferentRankLocalIncrements)
{
    auto live = make_layout<double>();
    const std::vector<hamilt::HContainer<double>*> layouts = {&live};
    ModuleBase::matrix potential(1, 2);
    potential(0, 0) = static_cast<double>(test_rank + 1);
    potential(0, 1) = -2.0 * (test_rank + 1);
    const auto result = ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 2, layouts, controlled_projector);
    ASSERT_EQ(result.size(), 1);
    EXPECT_DOUBLE_EQ(result[0].potential_max_ry, 2.0 * test_process_count);
    EXPECT_DOUBLE_EQ(result[0].local_hr_max_ry, 6.0 * test_process_count);
}

TEST(EndpointPotentialDiagnostics, EmptyGridStillParticipates)
{
    auto live = make_layout<double>();
    const std::vector<hamilt::HContainer<double>*> layouts = {&live};
    ModuleBase::matrix potential;
    projection_calls = 0;
    const auto result = ModuleRT::collect_endpoint_potential_delta(potential, true, 1, 0, layouts, zero_grid_projector);
    EXPECT_EQ(projection_calls, 1);
    ASSERT_EQ(result.size(), 1);
    EXPECT_DOUBLE_EQ(result[0].potential_max_ry, 0.0);
    EXPECT_DOUBLE_EQ(result[0].local_hr_max_ry, 0.0);
    EXPECT_DOUBLE_EQ(live.get_wrapper()[0], 5.0);
}

TEST(EndpointPotentialDiagnostics, WritesExplicitFrameAndPropagatesIoFailures)
{
    ModuleRT::EndpointPotentialFrame frame;
    frame.step = 3;
    frame.iteration = 4;
    frame.time_fs = 0.08;
    frame.a_state_ha = ModuleBase::Vector3<double>(0.1, 0.2, 0.3);
    ModuleRT::EndpointPotentialDelta delta;
    delta.potential_max_ry = 0.01;
    delta.local_hr_max_ry = 0.02;
    const std::vector<ModuleRT::EndpointPotentialDelta> values = {delta};
    std::ostringstream output;
    std::ostream* writer = nullptr;
    if (test_rank == 0) { writer = &output; }
    ModuleRT::write_endpoint_potential_delta(writer, frame, values);
    if (writer != nullptr) { EXPECT_EQ(output.str().substr(0, 4), "3\t4\t"); }
    output.setstate(std::ios::badbit);
    EXPECT_THROW(ModuleRT::write_endpoint_potential_delta(writer, frame, values), std::runtime_error);
    std::ofstream invalid_file;
    const bool is_writer = test_rank == 0;
    EXPECT_THROW(ModuleRT::prepare_endpoint_potential_output(invalid_file,
        "__missing_endpoint_diagnostic_directory__/diagnostic.tsv", is_writer), std::runtime_error);
}

int main(int argc, char** argv)
{
    int process_count = 1;
    int thread_count = 1;
    Parallel_Global::read_pal_param(argc, argv, process_count, thread_count, test_rank);
#ifdef __MPI
    // This isolated fixture uses only world reductions and creates no
    // application pool/grid communicators. Match the shared finalizer's
    // empty ownership state, as in the existing symmetry MPI test entrypoint.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    test_process_count = process_count;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
