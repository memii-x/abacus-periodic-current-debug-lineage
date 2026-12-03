#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/input_parameter.h"
#define private public
#include "source_io/module_parameter/read_input.h"
#undef private
#include "source_io/module_parameter/system_parameter.h"
/************************************************
 *  unit test of read_input_test_item.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Item_test:
 *     - read in specific values for some items
 */

class InputTest : public testing::Test
{
  protected:
    std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator find_label(
        const std::string& label,
        std::vector<std::pair<std::string, ModuleIO::Input_Item>>& bcastfuncs)
    {
        auto it = std::find_if(
            bcastfuncs.begin(),
            bcastfuncs.end(),
            [&label](const std::pair<std::string, ModuleIO::Input_Item>& item) { return item.first == label; });
        return it;
    }
};

/// @brief Friend helper to invoke ReadInput private setters in unit tests.
/// @details ReadInput grants friend access to TestParameters so the test can
/// drive its private setup routines without `#define private public`. The
/// class must stay at global scope to match the friend declaration in
/// read_input.h; an anonymous-namespace class would not be the friend.
class TestParameters
{
  public:
    static void set_global_dir(ModuleIO::ReadInput& readinput, const Input_para& inp, System_para& sys)
    {
        readinput.set_global_dir(inp, sys);
    }
    static void set_globalv(ModuleIO::ReadInput& readinput, const Input_para& inp, System_para& sys)
    {
        readinput.set_globalv(inp, sys);
    }
    static void set_response_restart_dir(ModuleIO::ReadInput& readinput, const Input_para& inp, System_para& sys)
    {
        const auto source = ModuleIO::ReadInput::StructureSource::FixedInputForResponseRestart;
        readinput.set_global_dir(inp, sys, source);
    }
};
ModuleIO::ReadInput readinput(0);
Input_para input;
System_para sys;
std::string output = "";

TEST_F(InputTest, ResponseElectronicRestartUsesFixedInputStructureWithoutMdCheckpoint)
{
    Input_para restart_input;
    System_para restart_system;
    restart_input.calculation = "md";
    restart_input.mdp.md_restart = true;
    restart_input.stru_file = "fixed-input-STRU";
    restart_input.read_file_dir = "/no-ionic-checkpoint-needed/native-restart/";
    TestParameters::set_response_restart_dir(readinput, restart_input, restart_system);
    EXPECT_EQ(restart_system.global_in_stru, "fixed-input-STRU");
    EXPECT_EQ(restart_system.global_readin_dir, "/no-ionic-checkpoint-needed/native-restart/");
}

TEST_F(InputTest, FixedFrameHubbardRestartUsesOriginalAoGeometry)
{
    Input_para restart;
    restart.calculation = "md";
    restart.esolver_type = "tddft";
    restart.basis_type = "lcao";
    restart.device = "cpu";
    restart.precision = "double";
    restart.gint_precision = "double";
    restart.symmetry = "1";
    restart.dft_functional = "pbe";
    restart.ks_solver = "scalapack_gvx";
    restart.td_fixed_sewing_frame = true;
    restart.td_stype = 2;
    restart.propagator = 3;
    restart.td_orthonormalize = true;
    restart.td_orthonormalize_every = 1;
    restart.chg_extrap = "first-order";
    restart.nspin = 4;
    restart.lspinorb = true;
    restart.dft_plus_u = 1;
    restart.cal_force = false;
    restart.mdp.dump_force = false;
    restart.mdp.md_restart = true;
    restart.init_wfc = "file";
    restart.init_wfc_file_format = "binary";
    restart.stru_file = "original-order-STRU";
    restart.read_file_dir = "electronic-checkpoint/";

    System_para system;
    TestParameters::set_global_dir(readinput, restart, system);
    EXPECT_EQ(system.global_in_stru, "original-order-STRU");
    EXPECT_EQ(system.global_readin_dir, "electronic-checkpoint/");
}

TEST_F(InputTest, Item_test)
{
    readinput.check_ntype_flag = false;

    {
        input.suffix = "test";
        TestParameters::set_global_dir(readinput, input, sys);

        EXPECT_EQ(sys.global_out_dir, "OUT.test/");
        EXPECT_EQ(sys.global_stru_dir, "OUT.test/STRU/");
        EXPECT_EQ(sys.global_matrix_dir, "OUT.test/matrix/");

        TestParameters::set_globalv(readinput, input, sys);

        input.basis_type = "lcao";
        input.gamma_only = true;
        input.esolver_type = "tddft";
        input.nspin = 2;
        TestParameters::set_globalv(readinput, input, sys);
        EXPECT_EQ(sys.gamma_only_local, 0);

        input.deepks_scf = true;
        input.deepks_out_labels = true;
        TestParameters::set_globalv(readinput, input, sys);
        EXPECT_EQ(sys.deepks_setorb, 1);

        input.nspin = 4;
        input.noncolin = true;
        TestParameters::set_globalv(readinput, input, sys);
        EXPECT_EQ(sys.domag, 1);
        EXPECT_EQ(sys.domag_z, 0);
        EXPECT_EQ(sys.npol, 2);

        input.nspin = 1;
        input.lspinorb = true;
        input.noncolin = false;
        TestParameters::set_globalv(readinput, input, sys);
        EXPECT_EQ(sys.domag, 0);
        EXPECT_EQ(sys.domag_z, 0);
        EXPECT_EQ(sys.npol, 1);
    }
}
