#include "source_lcao/module_rt/imag_time_native_seed.h"

#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <gtest/gtest.h>

#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <unistd.h>

namespace
{
TEST(ImagTimeNativeSeed, RejectsDifferentFieldLayoutGeometryAndBasis)
{
    std::string directory = "/tmp/abacus-shg-seed-test-XXXXXX";
    ASSERT_NE(mkdtemp(&directory[0]), nullptr);
    UnitCell cell;
    cell.ntype = 1;
    cell.lat0 = 2.3;
    cell.a1 = {1.0, 0.0, 0.0};
    cell.a2 = {0.0, 1.0, 0.0};
    cell.a3 = {0.0, 0.0, 1.0};
    cell.orbital_fn = {"Si.orb"};
    cell.pseudo_fn = {"Si.UPF"};
    K_Vectors grid;
    grid.set_nkstot(3);
    grid.nmp[0] = 3;
    grid.nmp[1] = 1;
    grid.nmp[2] = 1;
    grid.kvec_d = {{0.0, 0.0, 0.0}, {1.0 / 3.0, 0.0, 0.0}, {2.0 / 3.0, 0.0, 0.0}};
    grid.wk.assign(3, 1.0 / 3.0);
    Input_para input;
    input.nspin = 4;
    input.nbands = 8;
    input.nelec = 4.0;
    input.lspinorb = true;
    input.dft_plus_u = 1;
    input.l_channel = {1};
    input.hubbard_u_eV = {1.0};
    input.shg_imag_field = {0.004, 0.0, 0.0};
    const ModuleBase::Vector3<double> field(0.004, 0.0, 0.0);
    const ModuleBase::Vector3<double> wrong_field(0.004, 0.0, 0.004);
    EXPECT_NO_THROW(module_rt::write_imag_time_seed(directory, cell, grid, input, 14));
    EXPECT_NO_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, field));
    EXPECT_TRUE(module_rt::read_imag_time_phases(directory, cell, grid, input, 14).empty());
    const std::vector<double> phases = {-3.4, -1.5, 0.1, 2.2};
    module_rt::write_imag_time_seed(directory, cell, grid, input, 14, phases);
    EXPECT_EQ(module_rt::read_imag_time_phases(directory, cell, grid, input, 14), phases);
    EXPECT_NO_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, field));
    EXPECT_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, wrong_field), std::invalid_argument);
    EXPECT_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 16, field), std::invalid_argument);
    cell.lat0 += 0.1;
    EXPECT_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, field), std::invalid_argument);
    cell.lat0 -= 0.1;
    cell.orbital_fn[0] = "Si-other.orb";
    EXPECT_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, field), std::invalid_argument);
    const std::string manifest = directory + "/SHG_IMAG_SEED";
    EXPECT_EQ(module_rt::imag_time_wfc_step(directory), 0);
    EXPECT_EQ(std::remove(manifest.c_str()), 0);
    EXPECT_EQ(module_rt::imag_time_wfc_step(directory), -1);
    cell.orbital_fn[0] = "Si.orb";
    module_rt::write_imag_time_restart(directory, cell, grid, input, 14, phases, 5);
    EXPECT_EQ(module_rt::imag_time_wfc_step(directory), 5);
    EXPECT_EQ(module_rt::read_imag_time_phases(directory, cell, grid, input, 14), phases);
    EXPECT_THROW(module_rt::validate_imag_time_seed(directory, cell, grid, input, 14, field), std::invalid_argument);
    const std::string restart = directory + "/SHG_IMAG_RESTART";
    EXPECT_EQ(std::remove(restart.c_str()), 0);
    EXPECT_EQ(rmdir(directory.c_str()), 0);
}
} // namespace
