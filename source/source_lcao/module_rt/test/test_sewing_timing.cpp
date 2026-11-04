#include "source_lcao/module_rt/sewing_timing.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include <gtest/gtest.h>
#include <chrono>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>

namespace
{
std::vector<std::string> fields(const std::string& row)
{
    std::vector<std::string> result;
    std::istringstream input(row);
    std::string field;
    while (std::getline(input, field, '\t')) { result.push_back(field); }
    return result;
}
}

TEST(SewingTiming, DisabledNeedsNeitherLayoutNorWritableStream)
{
    Parallel_2D layout;
    std::ostringstream output;
    output.setstate(std::ios::badbit);
    ModuleRT::SewingTiming timing(false, output, layout, true, "disabled", 0, 0);
    const auto detail_phase = ModuleRT::SewingTiming::PropagationPhase::Solve;
    ModuleRT::SewingTiming::PropagationScope detail(&timing, detail_phase);
    detail.stop();
    detail.stop();
    timing.phase("unused");
    timing.set_phase_gemm_calls(3, 2);
    EXPECT_NO_THROW(timing.finish());
    EXPECT_TRUE(output.str().empty());
}

TEST(SewingTiming, FlushesProgressAndReducesSlowRankToExplicitWriter)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    // Writer is deliberately not MPI root for the two-rank test. It must
    // receive the measured maximum without assuming a BLACS/root ordering.
    const bool writer = rank == size - 1;
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, writer, "trial", 3, 4);
    timing.set_workload(2, 8, 1, 4, false);
    timing.set_source(11, 7);
    timing.phase("restore_dm", 16, 0);
    const bool marker_found = output.str().find("begin\ttrial\trestore_dm\t3\t4") != std::string::npos;
    EXPECT_EQ(marker_found, writer);
    if (rank == 0) { std::this_thread::sleep_for(std::chrono::milliseconds(25)); }
    timing.phase("dmr");
    timing.finish();
    if (!writer)
    {
        EXPECT_TRUE(output.str().empty());
        return;
    }
    std::istringstream rows(output.str());
    std::string row;
    int completed = 0;
    while (std::getline(rows, row))
    {
        const auto columns = fields(row);
        ASSERT_EQ(columns.size(), 15U);
        if (columns[0] != "end") { continue; }
        ++completed;
        EXPECT_EQ(columns[5], "11");
        EXPECT_EQ(columns[6], "7");
        const double elapsed = std::stod(columns[12]);
        EXPECT_GE(elapsed, 0.0);
        if (columns[2] == "restore_dm")
        {
            EXPECT_GE(elapsed, 15.0);
            EXPECT_EQ(columns[13], "16");
        }
        else { EXPECT_EQ(columns[13], "0"); }
        EXPECT_EQ(columns[14], "0");
    }
    EXPECT_EQ(completed, 3);
    EXPECT_THROW(timing.finish(), std::logic_error);
}

TEST(SewingTiming, ReportsExecutedWorkloadWithoutChangingTheProgressMarker)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, true, "accepted", 1, 1);
    EXPECT_THROW(timing.set_phase_gemm_calls(0, 0), std::logic_error);
    timing.phase("restore_dm_wfc", 280, 140);
    timing.set_phase_gemm_calls(112, 56);
    timing.phase("dmr_refresh");
    timing.finish();
    std::istringstream rows(output.str());
    std::string row;
    int matched = 0;
    while (std::getline(rows, row))
    {
        const auto columns = fields(row);
        ASSERT_EQ(columns.size(), 15U);
        if (columns[2] != "restore_dm_wfc") { continue; }
        ++matched;
        const bool begin = columns[0] == "begin";
        const char* expected_dm = begin ? "280" : "112";
        const char* expected_wfc = begin ? "140" : "56";
        EXPECT_EQ(columns[13], expected_dm);
        EXPECT_EQ(columns[14], expected_wfc);
    }
    EXPECT_EQ(matched, 2);
    EXPECT_THROW(timing.set_phase_gemm_calls(0, 0), std::logic_error);
}

TEST(SewingTiming, WriteFailureIsRejectedOnEveryRank)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    const bool writer = rank == size - 1;
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, writer, "accepted", 1, 1);
    timing.phase("copy");
    if (writer) { output.setstate(std::ios::badbit); }
    EXPECT_THROW(timing.finish(), std::runtime_error);
}

TEST(SewingTiming, FixedDetailSuffixAllowsScopesOnOnlyOneRank)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    const bool writer = rank == size - 1;
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, writer, "hamilt2rho", 1, 1);
    timing.phase("propagate_psi");
    if (rank == 0)
    {
        const auto solve = ModuleRT::SewingTiming::PropagationPhase::Solve;
        ModuleRT::SewingTiming::PropagationScope solve_scope(&timing, solve);
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
        solve_scope.stop();
        solve_scope.stop();
        const auto gram = ModuleRT::SewingTiming::PropagationPhase::Gram;
        ModuleRT::SewingTiming::PropagationScope gram_scope(&timing, gram);
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    timing.phase("density");
    timing.finish();
    if (!writer)
    {
        EXPECT_TRUE(output.str().empty());
        return;
    }
    std::istringstream rows(output.str());
    std::string row;
    int detail_rows = 0;
    while (std::getline(rows, row))
    {
        const auto columns = fields(row);
        ASSERT_EQ(columns.size(), 15U);
        if (columns[0] != "end" || columns[2].find("propagation.") != 0)
        {
            continue;
        }
        ++detail_rows;
        const double elapsed = std::stod(columns[12]);
        if (columns[2] == "propagation.solve")
        {
            EXPECT_GE(elapsed, 8.0);
        }
        else if (columns[2] == "propagation.gram")
        {
            EXPECT_GE(elapsed, 1.0);
        }
        else
        {
            EXPECT_DOUBLE_EQ(elapsed, 0.0);
        }
    }
    const int expected = static_cast<int>(ModuleRT::SewingTiming::PropagationPhase::Count);
    EXPECT_EQ(detail_rows, expected);
}

TEST(SewingTiming, InvalidOrFinishedDetailScopeIsRejected)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, false, "hamilt2rho", 0, 0);
    const auto invalid = ModuleRT::SewingTiming::PropagationPhase::Count;
    EXPECT_THROW(ModuleRT::SewingTiming::PropagationScope scope(&timing, invalid), std::logic_error);
    timing.finish();
    const auto valid = ModuleRT::SewingTiming::PropagationPhase::Solve;
    EXPECT_THROW(ModuleRT::SewingTiming::PropagationScope scope(&timing, valid), std::logic_error);
}

TEST(SewingTiming, NestedSvdDetailsAreInclusiveAndAllowRankLocalScopes)
{
    Parallel_2D layout;
    layout.init(8, 8, 2, MPI_COMM_WORLD);
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(layout.comm(), size, rank);
    const bool writer = rank == size - 1;
    std::ostringstream output;
    ModuleRT::SewingTiming timing(true, output, layout, writer, "hamilt2rho", 2, 3);
    if (rank == 0)
    {
        const auto parent = ModuleRT::SewingTiming::PropagationPhase::WeightedSvd;
        const auto child = ModuleRT::SewingTiming::PropagationPhase::WeightedSvdDecomposition;
        ModuleRT::SewingTiming::PropagationScope outer(&timing, parent);
        {
            ModuleRT::SewingTiming::PropagationScope inner(&timing, child);
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    timing.finish();
    if (!writer)
    {
        EXPECT_TRUE(output.str().empty());
        return;
    }
    double parent_ms = 0.0;
    double child_ms = 0.0;
    int detail_rows = 0;
    std::istringstream rows(output.str());
    std::string row;
    while (std::getline(rows, row))
    {
        const auto columns = fields(row);
        ASSERT_EQ(columns.size(), 15U);
        if (columns[2].find("propagation.") != 0) { continue; }
        ++detail_rows;
        if (columns[2] == "propagation.weighted_svd") { parent_ms = std::stod(columns[12]); }
        if (columns[2] == "propagation.weighted_svd.decomposition") { child_ms = std::stod(columns[12]); }
    }
    EXPECT_GE(child_ms, 3.0);
    EXPECT_GE(parent_ms, child_ms + 3.0);
    const int expected = static_cast<int>(ModuleRT::SewingTiming::PropagationPhase::Count);
    EXPECT_EQ(detail_rows, expected);
    std::ostringstream header;
    ModuleRT::SewingTiming::write_header(header);
    EXPECT_NE(header.str().find("do not add parent and child"), std::string::npos);
}

int main(int argc, char** argv)
{
    int size = 0;
    int threads = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, size, threads, rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
