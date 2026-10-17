#include "../module_unk/rt_berry_math.h"
#include <gtest/gtest.h>

TEST(RTBerryMath, EndpointPhaseMatchesDirectSpatialIntegral)
{
    // Integral of exp(i*(k+A)*x) from R to R+1; k=-A cancels exactly.
    const double k = 0.37;
    const double a = -0.37;
    const double r = 2.3;
    const std::complex<double> result = ModuleIO::rt_berry_link_phase(k * r, a * r);
    EXPECT_NEAR(result.real(), 1.0, 1e-15);
    EXPECT_NEAR(result.imag(), 0.0, 1e-15);
    // A nonzero endpoint must not silently use the zero-field kernel.
    const std::complex<double> finite_a = ModuleIO::rt_berry_link_phase(0.0, -0.5);
    EXPECT_NEAR(finite_a.real(), 0.8775825618903728, 1e-15);
    EXPECT_NEAR(finite_a.imag(), -0.4794255386042030, 1e-15);
}

TEST(RTBerryMath, ObliqueLatticePhasesReconstructCartesianVector)
{
    // Hexagonal a1/a2: equal phases have Px=1/2 and Py=sqrt(3)/2.
    const ModuleBase::Vector3<double> lattice[3] = {{1, 0, 0}, {-0.5, 0.8660254037844386, 0}, {0, 0, 4}};
    const double phases[3] = {1, 1, 0};
    const ModuleBase::Vector3<double> result = ModuleIO::rt_berry_cartesian(phases, lattice, 2.0, 8.0);
    EXPECT_NEAR(result.x, 0.125, 1e-15);
    EXPECT_NEAR(result.y, 0.21650635094610965, 1e-15);
    EXPECT_EQ(result.z, 0.0);
}

TEST(RTBerryMath, PolarizationQuantumIsAConstantLatticeShift)
{
    const ModuleBase::Vector3<double> lattice[3] = {{3, 0, 0}, {-1.5, 2, 0}, {0, 0, 10}};
    const double original[3] = {0.1, -0.2, 0.3};
    const double shifted[3] = {0.1, 1.8, 0.3};
    const auto p0 = ModuleIO::rt_berry_cartesian(original, lattice, 1.0, 60.0);
    const auto p1 = ModuleIO::rt_berry_cartesian(shifted, lattice, 1.0, 60.0);
    EXPECT_NEAR(p1.x - p0.x, -0.05, 1e-15);
    EXPECT_NEAR(p1.y - p0.y, 1.0 / 15.0, 1e-15);
    EXPECT_NEAR(p1.z - p0.z, 0.0, 1e-15);
}
