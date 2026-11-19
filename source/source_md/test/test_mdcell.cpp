#include "source_cell/mdcell.h"
#include "source_cell/unitcell.h"
#include "source_base/parallel_cell.h"
#include <gtest/gtest.h>

TEST(MDCellImages, ExactImagesRepeatedSyncAndNextUpdate)
{
    UnitCell ucell;
    ucell.ntype = 1;
    ucell.nat = 2;
    ucell.atoms = new Atom[1];
    ucell.set_atom_flag = true;
    Atom& species = ucell.atoms[0];
    species.na = 2;
    species.tau.resize(2);
    species.taud.resize(2);
    species.dis.resize(2);
    species.vel.resize(2);
    species.mbl.resize(2);
    ModuleBase::Matrix3 lattice;
    lattice.e11 = 1.0;
    lattice.e22 = 1.0;
    lattice.e33 = 1.0;
    std::vector<LocalAtom> atoms(2);
    atoms[0].frac.set(-0.1, 2.2, 0.4);
    atoms[1].frac.set(-1e-18, -2.3, 1.0);
    atoms[0].displacement.y = 0.75;
    atoms[1].type_index = 1;
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    MDCell cell;
    cell.initialize_from_owned_atoms(lattice, lattice, 1.0, 1.0, 2, atoms,
                                    std::vector<std::string>(1, "X"),
                                    std::vector<double>(1, 1.0),
                                    std::vector<std::int64_t>(1, 2), 0.0, domain);
    cell.set_backing_unitcell(ucell);
    cell.wrap_owned_positions();
    cell.refresh_cart_from_frac(); // A barostat refresh follows drift before the electronic step.
    for (int repeat = 0; repeat < 2; ++repeat)
    {
        cell.sync_backing_unitcell(false);
        EXPECT_DOUBLE_EQ(species.dis[0].y, 0.75);
        EXPECT_EQ(species.boundary_shift[0].x, 1);
        EXPECT_EQ(species.boundary_shift[0].y, -2);
        EXPECT_EQ(species.boundary_shift[1].x, 0);
        EXPECT_DOUBLE_EQ(species.taud[1].x, 0.0);
        EXPECT_EQ(species.boundary_shift[1].y, 3);
        EXPECT_EQ(species.boundary_shift[1].z, -1);
        EXPECT_NEAR(species.taud[0].x, 0.9, 1e-14);
        EXPECT_NEAR(species.taud[1].y, 0.7, 1e-14);
    }
    cell.wrap_owned_positions();
    cell.sync_backing_unitcell(false);
    for (const auto& shift : species.boundary_shift)
    {
        EXPECT_EQ(shift.x, 0);
        EXPECT_EQ(shift.y, 0);
        EXPECT_EQ(shift.z, 0);
    }
}
