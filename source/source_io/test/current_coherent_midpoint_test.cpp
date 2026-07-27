#include "gtest/gtest.h"

#include "../module_current/current_coherent_midpoint.h"

TEST(CurrentCoherentMidpointTest, AveragesComplexCoefficients)
{
    const std::complex<double> previous(1.0, -3.0);
    const std::complex<double> endpoint(5.0, 1.0);

    const std::complex<double> midpoint
        = ModuleIO::CurrentCoherentMidpoint::coefficient(previous, endpoint);

    EXPECT_DOUBLE_EQ(3.0, midpoint.real());
    EXPECT_DOUBLE_EQ(-1.0, midpoint.imag());
}

TEST(CurrentCoherentMidpointTest, AveragesCartesianVectorPotential)
{
    const ModuleBase::Vector3<double> previous(1.0, -2.0, 4.0);
    const ModuleBase::Vector3<double> endpoint(3.0, 2.0, -2.0);

    const ModuleBase::Vector3<double> midpoint
        = ModuleIO::CurrentCoherentMidpoint::cartesian_vector_potential(previous, endpoint);

    EXPECT_DOUBLE_EQ(2.0, midpoint.x);
    EXPECT_DOUBLE_EQ(0.0, midpoint.y);
    EXPECT_DOUBLE_EQ(1.0, midpoint.z);
}

TEST(CurrentCoherentMidpointTest, RestrictsOutputToSupportedDiagnosticPath)
{
    EXPECT_TRUE(ModuleIO::CurrentCoherentMidpoint::is_enabled(1, false, 2, true));
    EXPECT_FALSE(ModuleIO::CurrentCoherentMidpoint::is_enabled(1, true, 2, true));
    EXPECT_FALSE(ModuleIO::CurrentCoherentMidpoint::is_enabled(1, false, 1, true));
    EXPECT_FALSE(ModuleIO::CurrentCoherentMidpoint::is_enabled(1, false, 2, false));
    EXPECT_FALSE(ModuleIO::CurrentCoherentMidpoint::is_enabled(2, false, 2, true));
}
