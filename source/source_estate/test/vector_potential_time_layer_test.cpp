#include "gtest/gtest.h"

#include "../module_pot/vector_potential_time_layer.h"

TEST(VectorPotentialTimeLayer, InitialStepKeepsInitialEndpoint)
{
    ModuleBase::Vector3<double> at(0.0, 0.0, 0.0);
    ModuleBase::Vector3<double> pending(0.0, 0.0, 0.0);

    elecstate::advance_vector_potential_endpoint(at, pending);

    EXPECT_DOUBLE_EQ(at.x, 0.0);
    EXPECT_DOUBLE_EQ(at.y, 0.0);
    EXPECT_DOUBLE_EQ(at.z, 0.0);
}

TEST(VectorPotentialTimeLayer, AppliesTheCompleteCachedIncrement)
{
    ModuleBase::Vector3<double> at(0.0, 0.0, 0.0);
    ModuleBase::Vector3<double> pending(0.0, -0.4, 0.0);

    elecstate::advance_vector_potential_endpoint(at, pending);

    EXPECT_DOUBLE_EQ(at.y, -0.4);
    EXPECT_DOUBLE_EQ(pending.x, 0.0);
    EXPECT_DOUBLE_EQ(pending.y, 0.0);
    EXPECT_DOUBLE_EQ(pending.z, 0.0);
}

TEST(VectorPotentialTimeLayer, ProducesEndpointSequenceForConstantField)
{
    ModuleBase::Vector3<double> at(0.0, 0.0, 0.0);
    ModuleBase::Vector3<double> pending(0.0, 0.0, 0.0);

    elecstate::advance_vector_potential_endpoint(at, pending);
    EXPECT_DOUBLE_EQ(at.y, 0.0);

    pending.y = -0.4;
    elecstate::advance_vector_potential_endpoint(at, pending);
    EXPECT_DOUBLE_EQ(at.y, -0.4);

    pending.y = -0.4;
    elecstate::advance_vector_potential_endpoint(at, pending);
    EXPECT_DOUBLE_EQ(at.y, -0.8);
}
