#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_io/module_parameter/parameter.h"
#include "source_estate/module_charge/chg_atomic.h"
#include "source_estate/module_charge/chg_extra.h"
#include "prepare_unitcell.h"
#include "source_base/module_fft/fft_bundle.h"
#include "source_base/parallel_grid.h"
// mock functions for UnitCell

Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}


// mock functions for Charge
Charge::Charge()
{
    rhopw = new ModulePW::PW_Basis;
    rhopw->nrxx = 8;
    rhopw->nx = 2;
    rhopw->ny = 2;
    rhopw->nz = 2;
    rho = new double*[1];
    rho[0] = new double[rhopw->nrxx];
    ModuleBase::GlobalFunc::ZEROS(rho[0], rhopw->nrxx);
    for (int i = 0; i < rhopw->nrxx; ++i)
    {
        rho[0][i] = i + 1;
    }
}
Charge::~Charge()
{
    delete[] rho[0];
    delete[] rho;
    delete rhopw;
}

// mock for module_charge::atomic_rho to keep this unit test isolated
// from the full PW basis implementation.
namespace
{
int mock_atomic_rho_calls = 0;
int mock_sf_setup_calls = 0;
bool mock_atomic_rho_fill = false;
} // namespace

namespace module_charge
{
void atomic_rho(const int spin_number_need,
                const double& omega,
                double** rho_in,
                const ModuleBase::ComplexMatrix& strucFac,
                const UnitCell& ucell,
                const ModulePW::PW_Basis* rhopw,
                const AtomicRhoCfg& cfg)
{
    ++mock_atomic_rho_calls;
    if (!mock_atomic_rho_fill)
    {
        return;
    }
    const double base = 0.5 * omega;
    for (int is = 0; is < spin_number_need; ++is)
    {
        for (int ir = 0; ir < rhopw->nrxx; ++ir)
        {
            rho_in[is][ir] = base + 0.01 * is;
        }
    }
}
} // namespace module_charge

// mock functions for PW_Basis
namespace ModulePW
{
PW_Basis::PW_Basis()
{
}
PW_Basis::~PW_Basis()
{
}
void PW_Basis::initgrids(const double lat0_in, const ModuleBase::Matrix3 latvec_in, const double gridecut)
{
}
void PW_Basis::initgrids(const double lat0_in,
                         const ModuleBase::Matrix3 latvec_in,
                         const int nx_in,
                         int ny_in,
                         int nz_in)
{
}
void PW_Basis::distribute_r()
{
}
} // namespace ModulePW

// mock functions for Structure_Factor
Structure_Factor::Structure_Factor()
{
}
Structure_Factor::~Structure_Factor()
{
}
void Structure_Factor::setup(const UnitCell* ucell_in, const Parallel_Grid&, const ModulePW::PW_Basis* pw_in, const bool)
{
    ++mock_sf_setup_calls;
    if (ucell_in != nullptr && pw_in != nullptr)
    {
        this->strucFac.create(ucell_in->ntype, pw_in->npw);
    }
}

/************************************************
 *  unit test of module_charge/chg_extra.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Charge_Extra::Init_CE()
 *     - Initialization of viriables used in charge extrapolation methods
 *   - Charge_Extra::extrapolate_charge()
 *     - charge extrapolation
 *   - Charge_Extra::update_all_dis()
 *     - update displacements
 *   - Charge_Extra::find_alpha_and_beta()
 *     - determine alpha and beta
 */

class ChargeExtraTest : public ::testing::Test
{
  protected:
    module_charge::Charge_Extra CE;
    UcellTestPrepare utp = UcellTestLib["Si"];
    std::unique_ptr<UnitCell> ucell;
    Parallel_Grid* pgrid = nullptr;
    Charge charge;
    Structure_Factor sf;
    /// Init_CE() takes the spin count and the extrapolation method as
    /// arguments, so the fixture owns them instead of staging them in the
    /// global parameter singleton.
    int nspin = 1;
    std::string chg_extrap;
    void SetUp() override
    {
        ucell = utp.SetUcellInfo();
        ucell->omega = 1.0;
    }
    void TearDown() override
    {
    }
};

TEST_F(ChargeExtraTest, InitCEWarningQuit)
{
    chg_extrap ="wwww";
    testing::internal::CaptureStdout();
    EXPECT_EXIT(CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap),
                ::testing::ExitedWithCode(1),
                "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("charge extrapolation method is not available"));
}

TEST_F(ChargeExtraTest, InitCECase1)
{
    chg_extrap ="none";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    EXPECT_EQ(CE.get_pot_order(), 0);
}

TEST_F(ChargeExtraTest, InitCECase2)
{
    chg_extrap ="atomic";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    EXPECT_EQ(CE.get_pot_order(), 1);
}

TEST_F(ChargeExtraTest, InitCECase3)
{
    chg_extrap ="first-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    EXPECT_EQ(CE.get_pot_order(), 2);
    EXPECT_NE(CE.get_delta_rho1().size(), 0);
    EXPECT_NE(CE.get_delta_rho2().size(), 0);
}

TEST_F(ChargeExtraTest, ImportedGroundStateSeedsFirstOrderHistoryBeforeFirstAdvance)
{
    // atomic_rho and structure-factor setup are stubbed in this unit test.
    // Exercise the production CE history sequence, independently of an RT solve.
    const int points = charge.rhopw->nrxx;
    const double omega = 2.0;
    ucell->omega = omega;
    std::ofstream running;
    std::ofstream warning;
    Parallel_Grid grid;
    const module_charge::AtomicRhoCfg cfg{8.0, 0, false, false, warning};
    CE.Init_CE(nspin, ucell->nat, points, "first-order");
    std::vector<double> initial(charge.rho[0], charge.rho[0] + points);

    // The importer must perform the same t=0 update as normal after_scf().
    CE.update_delta_rho(*ucell, &charge, *charge.rhopw, &sf, cfg);
    EXPECT_EQ(CE.get_istep(), 0);
    for (int point = 0; point < points; ++point)
    {
        EXPECT_DOUBLE_EQ(CE.get_delta_rho1()[0][point], omega * initial[point]);
        charge.rho[0][point] = -999.0;
    }
    CE.update_all_dis(*ucell);
    CE.extrapolate_charge(&grid, *ucell, &charge, *charge.rhopw, &sf, running, warning, cfg, false);
    EXPECT_EQ(CE.get_rho_extr(), 1);
    for (int point = 0; point < points; ++point)
    {
        EXPECT_DOUBLE_EQ(charge.rho[0][point], initial[point]);
        charge.rho[0][point] = initial[point] + 0.125;
    }
    CE.update_delta_rho(*ucell, &charge, *charge.rhopw, &sf, cfg);
    CE.update_all_dis(*ucell);
    CE.extrapolate_charge(&grid, *ucell, &charge, *charge.rhopw, &sf, running, warning, cfg, false);
    EXPECT_EQ(CE.get_rho_extr(), 2);
    for (int point = 0; point < points; ++point)
    {
        EXPECT_DOUBLE_EQ(charge.rho[0][point], initial[point] + 0.25);
    }
}

TEST_F(ChargeExtraTest, InitCECase4)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    EXPECT_EQ(CE.get_pot_order(), 3);
    EXPECT_DOUBLE_EQ(CE.get_alpha(), 1.0);
    EXPECT_DOUBLE_EQ(CE.get_beta(), 0.0);
    EXPECT_NE(CE.get_delta_rho1().size(), 0);
    EXPECT_NE(CE.get_delta_rho2().size(), 0);
    EXPECT_EQ(CE.get_dis_old1().size(), static_cast<size_t>(ucell->nat));
    EXPECT_EQ(CE.get_dis_old2().size(), static_cast<size_t>(ucell->nat));
    EXPECT_EQ(CE.get_dis_now().size(), static_cast<size_t>(ucell->nat));
}

TEST_F(ChargeExtraTest, ExtrapolateChargeCase1)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(0);
    CE.set_pot_order(3);

    GlobalV::ofs_running.open("log");
    const module_charge::AtomicRhoCfg atomic_rho_cfg_test{
        PARAM.inp.nelec,
        PARAM.inp.test_charge,
        PARAM.globalv.domag,
        PARAM.globalv.domag_z,
        GlobalV::ofs_warning};
    CE.extrapolate_charge(pgrid, *ucell.get(), &charge, *charge.rhopw, &sf, GlobalV::ofs_running, GlobalV::ofs_warning, atomic_rho_cfg_test, false);
    GlobalV::ofs_running.close();

    // Check the results
    std::ifstream ifs("log");
    std::string expected_output = " charge density from previous step !\n";
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("log");

    EXPECT_EQ(output, expected_output);
    EXPECT_EQ(CE.get_rho_extr(), 0);
}

TEST_F(ChargeExtraTest, ExtrapolateChargeCase2)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(1);
    CE.set_pot_order(3);

    GlobalV::ofs_running.open("log");
    const module_charge::AtomicRhoCfg atomic_rho_cfg_test{
        PARAM.inp.nelec,
        PARAM.inp.test_charge,
        PARAM.globalv.domag,
        PARAM.globalv.domag_z,
        GlobalV::ofs_warning};
    CE.extrapolate_charge(pgrid, *ucell.get(), &charge, *charge.rhopw, &sf, GlobalV::ofs_running, GlobalV::ofs_warning, atomic_rho_cfg_test, false);
    GlobalV::ofs_running.close();

    // Check the results
    std::ifstream ifs("log");
    std::string expected_output = " NEW-OLD atomic charge density approx. for the potential !\n";
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("log");

    EXPECT_EQ(output, expected_output);
    EXPECT_EQ(CE.get_rho_extr(), 1);
}

TEST_F(ChargeExtraTest, ExtrapolateChargeCase3)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(2);
    CE.set_pot_order(3);

    GlobalV::ofs_running.open("log");
    const module_charge::AtomicRhoCfg atomic_rho_cfg_test{
        PARAM.inp.nelec,
        PARAM.inp.test_charge,
        PARAM.globalv.domag,
        PARAM.globalv.domag_z,
        GlobalV::ofs_warning};
    CE.extrapolate_charge(pgrid, *ucell.get(), &charge, *charge.rhopw, &sf, GlobalV::ofs_running, GlobalV::ofs_warning, atomic_rho_cfg_test, false);
    GlobalV::ofs_running.close();

    // Check the results
    std::ifstream ifs("log");
    std::string expected_output = " first order charge density extrapolation !\n";
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("log");

    EXPECT_EQ(output, expected_output);
    EXPECT_EQ(CE.get_rho_extr(), 2);
}

TEST_F(ChargeExtraTest, ExtrapolateChargeCase4)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(3);

    GlobalV::ofs_running.open("log");
    const module_charge::AtomicRhoCfg atomic_rho_cfg_test{
        PARAM.inp.nelec,
        PARAM.inp.test_charge,
        PARAM.globalv.domag,
        PARAM.globalv.domag_z,
        GlobalV::ofs_warning};
    CE.extrapolate_charge(pgrid, *ucell.get(), &charge, *charge.rhopw, &sf, GlobalV::ofs_running, GlobalV::ofs_warning, atomic_rho_cfg_test, false);
    GlobalV::ofs_running.close();

    // Check the results
    std::ifstream ifs("log");
    std::string expected_output = " second order charge density extrapolation !\n alpha = 0\n beta = 0\n";
    std::string output((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove("log");

    EXPECT_EQ(output, expected_output);
    EXPECT_EQ(CE.get_rho_extr(), 3);
    std::remove("./support/OLD2_SPIN1_CHG.cube");
}

TEST_F(ChargeExtraTest, UpdateAllDis)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(3);
    for (int i = 0; i < ucell->nat; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            CE.get_dis_old1()[i][j] = i;
            CE.get_dis_now()[i][j] = j;
        }
    }

    CE.update_all_dis(*ucell.get());

    EXPECT_EQ(CE.get_istep(), 4);
    EXPECT_DOUBLE_EQ(CE.get_dis_old2()[0][2], 0.0);
    EXPECT_DOUBLE_EQ(CE.get_dis_old1()[0][2], 2.0);
    EXPECT_DOUBLE_EQ(CE.get_dis_now()[0][2], 0.0);
}

TEST_F(ChargeExtraTest, FindAlphaAndBeta)
{
    chg_extrap ="second-order";
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, chg_extrap);
    CE.set_istep(3);
    for (int i = 0; i < ucell->nat; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            CE.get_dis_old1()[i][j] = i;
            CE.get_dis_now()[i][j] = j;
        }
    }

    CE.find_alpha_and_beta_for_testing(ucell->nat, GlobalV::ofs_running, GlobalV::ofs_warning);

    EXPECT_DOUBLE_EQ(CE.get_alpha(), 1.0);
    EXPECT_DOUBLE_EQ(CE.get_beta(), 0.0);
}

TEST_F(ChargeExtraTest, FixedGeometryReusesAtomicRhoAndInvalidatesOnMove)
{
    mock_atomic_rho_calls = 0;
    mock_sf_setup_calls = 0;
    mock_atomic_rho_fill = true;
    charge.rhopw->npw = 4;
    sf.strucFac.create(ucell->ntype, charge.rhopw->npw);
    sf.eigts1.create(ucell->nat, 2 * charge.rhopw->nx + 1);
    sf.eigts2.create(ucell->nat, 2 * charge.rhopw->ny + 1);
    sf.eigts3.create(ucell->nat, 2 * charge.rhopw->nz + 1);
    ucell->omega = 2.0;
    std::ofstream running;
    std::ofstream warning;
    Parallel_Grid grid;
    const module_charge::AtomicRhoCfg cfg{8.0, 0, false, false, warning};
    CE.Init_CE(nspin, ucell->nat, charge.rhopw->nrxx, "second-order");
    CE.set_fixed_atomic_cache(true);

    // update_delta_rho populates rho_atom, but never claims sf->setup() was run.
    CE.update_delta_rho(*ucell, &charge, *charge.rhopw, &sf, cfg);
    EXPECT_EQ(mock_atomic_rho_calls, 1);

    // First extrapolate_charge must still run sf->setup() once to validate sf.
    CE.update_all_dis(*ucell);
    CE.extrapolate_charge(&grid, *ucell, &charge, *charge.rhopw, &sf, running, warning, cfg, false);
    EXPECT_EQ(mock_sf_setup_calls, 1);
    EXPECT_EQ(mock_atomic_rho_calls, 2);

    // Subsequent update_delta_rho and extrapolate_charge on unchanged geometry reuse both.
    CE.update_delta_rho(*ucell, &charge, *charge.rhopw, &sf, cfg);
    EXPECT_EQ(mock_atomic_rho_calls, 2);
    CE.update_all_dis(*ucell);
    CE.extrapolate_charge(&grid, *ucell, &charge, *charge.rhopw, &sf, running, warning, cfg, false);
    EXPECT_EQ(mock_sf_setup_calls, 1);
    EXPECT_EQ(mock_atomic_rho_calls, 2);

    // Changing local magnetization or moving an atom must invalidate the cache.
    ucell->atoms[0].m_loc_[0].z += 0.25;
    CE.update_delta_rho(*ucell, &charge, *charge.rhopw, &sf, cfg);
    EXPECT_EQ(mock_atomic_rho_calls, 3);

    ucell->atoms[0].tau[0].x += 0.1;
    CE.update_all_dis(*ucell);
    CE.extrapolate_charge(&grid, *ucell, &charge, *charge.rhopw, &sf, running, warning, cfg, false);
    EXPECT_EQ(mock_atomic_rho_calls, 4);
    EXPECT_EQ(mock_sf_setup_calls, 2);
    CE.set_fixed_atomic_cache(false);
    mock_atomic_rho_fill = false;
}
