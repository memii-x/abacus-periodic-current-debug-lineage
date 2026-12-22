#include "source_md/prescribed_trajectory.h"
#include "source_cell/mdcell.h"
#include "source_base/parallel_cell.h"
#include <gtest/gtest.h>
#include <fstream>
#include <cstdio>

TEST(PrescribedTrajectory, KeepsAtomIdentityAndBothVelocityTimeLayers)
{
    const std::string path = "prescribed-trajectory-test.txt";
    {
        std::ofstream output(path);
        output << "ABACUS_MD_TRAJECTORY_V1 2 2\n"
               << "8\n0 1 0.2 0 0 0 0 0 -0.1 0 0\n0 0 0.99 0 0 0 0 0 0.2 0 0\n"
               << "9\n0 0 1.01 0 0 0.3 0 0 0.4 0 0\n0 1 0.19 0 0 -0.2 0 0 -0.3 0 0\n";
    }
    PrescribedTrajectory trajectory(path);
    std::remove(path.c_str());
    std::vector<LocalAtom> atoms(2);
    atoms[0].frac.x = 0.99;
    atoms[0].vel.x = 0.2;
    atoms[0].force.x = 1e8;
    atoms[1].type_index = 1;
    atoms[1].frac.x = 0.2;
    atoms[1].vel.x = -0.1;
    ModuleBase::Matrix3 lattice;
    lattice.e11 = 1.0;
    lattice.e22 = 1.0;
    lattice.e33 = 1.0;
    const auto domain = ModuleBase::world_comm_domain();
    const std::vector<std::string> labels(1, "X");
    const std::vector<double> masses(1, 1.0);
    const std::vector<std::int64_t> counts(1, 2);
    MDCell cell;
    cell.initialize_from_owned_atoms(lattice, lattice, 1.0, 1.0, 2, atoms, labels, masses, counts, 0.0, domain);
    EXPECT_NO_THROW(trajectory.check_start(cell, 8));
    trajectory.arrive(cell, 9);
    EXPECT_NEAR(cell.owned_atoms()[0].frac.x, 0.01, 1e-14);
    EXPECT_NEAR(cell.owned_atoms()[0].displacement.x, 0.02, 1e-14);
    EXPECT_NEAR(cell.owned_atoms()[1].frac.x, 0.19, 1e-14);
    EXPECT_DOUBLE_EQ(cell.owned_atoms()[0].vel.x, 0.3);
    EXPECT_DOUBLE_EQ(cell.owned_atoms()[1].vel.x, -0.2);
    trajectory.finish(cell, 9);
    EXPECT_DOUBLE_EQ(cell.owned_atoms()[0].vel.x, 0.4);
    EXPECT_DOUBLE_EQ(cell.owned_atoms()[1].vel.x, -0.3);
    EXPECT_THROW(trajectory.check_start(cell, 8), std::runtime_error);
    EXPECT_THROW(trajectory.arrive(cell, 10), std::runtime_error);
}
