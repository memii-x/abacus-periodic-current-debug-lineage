#include "source_lcao/module_ri/rt_unitary_density.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <gtest/gtest.h>
#include <limits>

TEST(RtUnitaryExxDensity, IdentityRetainsFullWeightsAndRequiresLabelledSource)
{
    ModuleSymmetry::Symmetry_rotation_k sewing;
    K_Vectors representatives;
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {{0, 0, 0}, {0.5, 0, 0}};
    Parallel_Orbitals layout;
    UnitCell cell;
    const auto restore = RI_2D_Comm::make_rt_unitary_density_restorer(
        sewing, representatives, mapping, layout, cell, 1, true);
    ExxDensityFrame frame;
    frame.hybrid = true;
    frame.electronic_step = 3;
    frame.source_A_ha = {0.1, -0.2, 0.3};
    const std::vector<std::vector<std::complex<double>>> density = {{{0.2, 0.4}}, {{0.3, -0.5}}};
    EXPECT_EQ(restore(density, frame), density);
    auto incomplete = density;
    incomplete.pop_back();
    EXPECT_THROW(restore(incomplete, frame), std::invalid_argument);
    frame.hybrid = false;
    EXPECT_THROW(restore(density, frame), std::invalid_argument);
    frame.hybrid = true;
    frame.electronic_step = -1;
    EXPECT_THROW(restore(density, frame), std::invalid_argument);
    frame.electronic_step = 3;
    frame.source_A_ha.x = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(restore(density, frame), std::invalid_argument);
    EXPECT_EQ(density[0][0], std::complex<double>(0.2, 0.4));
}

TEST(RtUnitaryExxDensity, SpinorRetainsOneKSlotAndRejectsUnsupportedMaps)
{
    ModuleSymmetry::Symmetry_rotation_k sewing;
    K_Vectors representatives;
    K_Vectors::UnitaryStarMap mapping;
    Parallel_Orbitals layout;
    UnitCell cell;
    EXPECT_THROW(RI_2D_Comm::make_rt_unitary_density_restorer(
        sewing, representatives, mapping, layout, cell, 1, true), std::invalid_argument);
    mapping.full_points = {{0, 0, 0}};
    const auto restore = RI_2D_Comm::make_rt_unitary_density_restorer(
        sewing, representatives, mapping, layout, cell, 4, true);
    ExxDensityFrame frame;
    frame.hybrid = true;
    frame.electronic_step = 1;
    using Complex = std::complex<double>;
    const std::vector<std::vector<Complex>> spinor = {{0.5, Complex(0,-0.5), Complex(0,0.5), 0.5}};
    EXPECT_EQ(restore(spinor, frame), spinor);
    EXPECT_THROW(RI_2D_Comm::make_rt_unitary_density_restorer(
        sewing, representatives, mapping, layout, cell, 2, true), std::invalid_argument);
}
