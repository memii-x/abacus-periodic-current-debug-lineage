#include "gtest/gtest.h"

#include "../module_current/current_component_ledger.h"

TEST(CurrentComponentLedgerTest, ReconstructsCartesianComponents)
{
    using ModuleIO::CurrentComponentLedger::CurrentVector;
    std::vector<CurrentVector> components = {CurrentVector{{1.5, -2.0, 0.5}}, CurrentVector{{-0.5, 0.75, 1.5}}};

    const CurrentVector reconstructed = ModuleIO::CurrentComponentLedger::sum(components);

    EXPECT_DOUBLE_EQ(1.0, reconstructed[0]);
    EXPECT_DOUBLE_EQ(-1.25, reconstructed[1]);
    EXPECT_DOUBLE_EQ(2.0, reconstructed[2]);
}

TEST(CurrentComponentLedgerTest, ReportsResidualAgainstReferenceCurrent)
{
    using ModuleIO::CurrentComponentLedger::CurrentVector;
    const CurrentVector reconstructed = {{1.0, -1.25, 2.0}};
    const CurrentVector reference = {{1.0, -1.5, 1.75}};

    const CurrentVector residual = ModuleIO::CurrentComponentLedger::difference(reconstructed, reference);

    EXPECT_DOUBLE_EQ(0.0, residual[0]);
    EXPECT_DOUBLE_EQ(0.25, residual[1]);
    EXPECT_DOUBLE_EQ(0.25, residual[2]);
}

TEST(CurrentComponentLedgerTest, ClassifiesOriginCell)
{
    EXPECT_TRUE(ModuleIO::CurrentComponentLedger::is_origin_cell(0.0, 0.0, 0.0));
    EXPECT_FALSE(ModuleIO::CurrentComponentLedger::is_origin_cell(1.0, 0.0, 0.0));
    EXPECT_FALSE(ModuleIO::CurrentComponentLedger::is_origin_cell(0.0, -1.0, 0.0));
}

TEST(CurrentComponentLedgerTest, ReconstructsOperatorAndCellBuckets)
{
    using ModuleIO::CurrentComponentLedger::CurrentVector;
    const CurrentVector grad_r0 = {{1.0, 2.0, 3.0}};
    const CurrentVector grad_rnonzero = {{0.5, -0.5, 1.0}};
    const CurrentVector vnl_r0 = {{-0.25, 0.75, 0.0}};
    const CurrentVector vnl_rnonzero = {{0.0, 0.25, -1.0}};

    const CurrentVector reconstructed
        = ModuleIO::CurrentComponentLedger::sum({grad_r0, grad_rnonzero, vnl_r0, vnl_rnonzero});

    EXPECT_DOUBLE_EQ(1.25, reconstructed[0]);
    EXPECT_DOUBLE_EQ(2.5, reconstructed[1]);
    EXPECT_DOUBLE_EQ(3.0, reconstructed[2]);
}
