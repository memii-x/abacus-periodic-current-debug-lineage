#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "source_base/matrix3.h"
#include "source_basis/module_pw/pw_basis_sup.h"
#include "source_cell/magnetism.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_estate/module_charge/xc_grid_share.h"
#include "source_estate/module_charge/chg_mix_cfg.h"
#include "source_estate/module_charge/chg_routine.h"
#include "source_io/module_parameter/parameter.h"

#include <vector>

// charge.cpp references Magnetism; provide a lightweight stub.
Magnetism::Magnetism()
{
    this->tot_mag = 0.0;
    this->abs_mag = 0.0;
}
Magnetism::~Magnetism()
{
}

/************************************************
 *  unit test of module_charge/chg_mix_rho.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Charge_Mixing::mix_rho: dispatches to mix_rho_recip (scf_thr_type==1)
 *     or mix_rho_real (scf_thr_type==2), then copies rho->rho_save.
 *     - abort on null chr / null chr->rhopw
 *     - abort when the grid was not set via set_mixing
 *     - abort when double_grid is on but rhodpw is null
 *     - real-space plain mixing: rho = rho_save + beta * (rho_new - rho_save)
 */

namespace
{

MixingConfig make_cfg(int nspin, int scf_thr_type, bool double_grid, bool mixing_tau)
{
    MixingConfig cfg{
        "plain",       // mixing_mode
        0.7,           // mixing_beta
        1,             // mixing_ndim
        0.0,           // mixing_gg0
        mixing_tau,    // mixing_tau
        1.6,           // mixing_beta_mag
        0.0,           // mixing_gg0_mag
        0.1,           // mixing_gg0_min
        -10.0,         // mixing_angle
        false,         // mixing_dmr
        nspin,         // nspin
        scf_thr_type,  // scf_thr_type
        double_grid,   // double_grid
        false,         // gamma_only_pw
        false,         // domag
        false,         // domag_z
        100            // scf_nmax
    };
    return cfg;
}

} // namespace

class ChargeMixRhoTest : public ::testing::Test
{
  public:
    ModulePW::PW_Basis pw_basis;
    ModulePW::PW_Basis_Sup pw_dbasis;
    Charge charge;
    double omega = 1.0;
    double tpiba = 1.0;

    ChargeMixRhoTest()
    {
        pw_basis.initgrids(4, ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1), 20);
        pw_basis.initparameters(false, 20);
        pw_basis.setuptransform();
        pw_basis.collect_local_pw();
        pw_dbasis.initgrids(4, ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1), 40);
        pw_dbasis.initparameters(false, 40);
        pw_dbasis.setuptransform(&pw_basis);
        pw_dbasis.collect_local_pw();
    }

    /// Configure a Charge_Mixing for plain mixing on the smooth grid.
    void setup_mixing(Charge_Mixing& cm, int nspin, int scf_thr_type, bool double_grid)
    {
        MixingConfig cfg = make_cfg(nspin, scf_thr_type, double_grid, false);
        if (double_grid)
        {
            cm.set_mixing(cfg, &pw_basis, &pw_dbasis, omega, tpiba);
        }
        else
        {
            cm.set_mixing(cfg, &pw_basis, &pw_basis, omega, tpiba);
        }
        cm.init_mixing();
    }

    /// Allocate Charge buffers (rho, rho_save) for nspin without kinetic density.
    void setup_charge(int nspin)
    {
        charge.set_rhopw(&pw_basis);
        const bool kin_den = false;
        const bool meta_gga = false;
        charge.allocate(nspin, kin_den, meta_gga, 0);
    }
};

// ---------------------------------------------------------------------------
// abort paths
// ---------------------------------------------------------------------------

TEST_F(ChargeMixRhoTest, MixRhoNullChrAborts)
{
    Charge_Mixing cm;
    MixingConfig cfg = make_cfg(1, 2, false, false);
    cm.set_mixing(cfg, &pw_basis, &pw_basis, omega, tpiba);
    cm.init_mixing();
    EXPECT_DEATH(cm.mix_rho(nullptr), "");
}

TEST_F(ChargeMixRhoTest, MixRhoNullChrRhopwAborts)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    Charge empty_charge;
    EXPECT_DEATH(cm.mix_rho(&empty_charge), "");
}

TEST_F(ChargeMixRhoTest, MixRhoUnsetRhopwAborts)
{
    Charge_Mixing cm;
    MixingConfig cfg = make_cfg(1, 2, false, false);
    // Pass rhopw == nullptr to set_mixing to simulate a skipped grid setup.
    // Do NOT call init_mixing() here: init_mixing already WARNING_QUITs when
    // the grid is unset, which would kill the death-test parent process
    // before EXPECT_DEATH runs. The guard under test lives in mix_rho itself
    // and only checks this->rhopw == nullptr, independent of init_mixing.
    cm.set_mixing(cfg, nullptr, nullptr, omega, tpiba);
    setup_charge(1);
    EXPECT_DEATH(cm.mix_rho(&charge), "");
}

TEST_F(ChargeMixRhoTest, MixRhoDoubleGridWithoutRhodpwAborts)
{
    Charge_Mixing cm;
    MixingConfig cfg = make_cfg(1, 2, true, false);
    // set_mixing with rhodpw == nullptr while double_grid is on
    cm.set_mixing(cfg, &pw_basis, nullptr, omega, tpiba);
    cm.init_mixing();
    setup_charge(1);
    EXPECT_DEATH(cm.mix_rho(&charge), "");
}

// ---------------------------------------------------------------------------
// real-space plain mixing: rho = rho_save + beta * (rho - rho_save)
// ---------------------------------------------------------------------------

TEST_F(ChargeMixRhoTest, MixRhoRealPlainNspin1)
{
    Charge_Mixing cm;
    const int nspin = 1;
    setup_mixing(cm, nspin, 2, false);
    setup_charge(nspin);

    const double rho_save_val = 1.0;
    const double rho_new_val = 3.0;
    const double beta = 0.7;
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.rho[0][ir] = rho_new_val;
        charge.rho_save[0][ir] = rho_save_val;
    }

    cm.mix_rho(&charge);

    // mixed rho = rho_save + beta * (rho_new - rho_save) = 1 + 0.7 * 2 = 2.4
    const double expected = rho_save_val + beta * (rho_new_val - rho_save_val);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        EXPECT_NEAR(charge.rho[0][ir], expected, 1e-8);
    }
    // rho_save holds the pre-mixing rho (rho_new_val)
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        EXPECT_NEAR(charge.rho_save[0][ir], rho_new_val, 1e-8);
    }
}

TEST_F(ChargeMixRhoTest, DirectDensityKeepsRawOutputAndLeavesMixerEmpty)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.rho_save[0][ir] = 1.0;
        charge.rho[0][ir] = 3.0;
    }
    module_charge::DirectDensity trial;
    trial.update(charge, cm, 1e-5);
    ASSERT_EQ(trial.updates(), 1);
    ASSERT_FALSE(trial.fallback());
    ASSERT_EQ(cm.get_rho_mdata().ndim_history, 0);
    EXPECT_EQ(charge.rho[0][0], 3.0);
    // Real-space normalization follows input selection in chgmixing_ks_trial.
    charge.renormalize_rho(2.0, 1.0);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        EXPECT_NEAR(charge.rho[0][ir], 2.0, 1e-12);
        EXPECT_EQ(charge.rho_save[0][ir], 3.0);
    }
}

TEST_F(ChargeMixRhoTest, DirectDensityFallsBackOnCurrentPairForRestOfStep)
{
    Charge_Mixing cm;
    auto cfg = make_cfg(1, 2, false, false);
    cfg.mixing_mode = "broyden";
    cfg.mixing_ndim = 4;
    cm.set_mixing(cfg, &pw_basis, &pw_basis, omega, tpiba);
    cm.init_mixing();
    setup_charge(1);
    module_charge::DirectDensity trial;
    const auto pair = [&](double input, double output) {
        for (int ir = 0; ir < pw_basis.nrxx; ++ir)
        {
            charge.rho_save[0][ir] = input;
            charge.rho[0][ir] = output;
        }
    };
    pair(1.0, 1.1);
    trial.update(charge, cm, 1e-5);
    pair(1.1, 1.2);
    trial.update(charge, cm, 5e-7);
    ASSERT_EQ(trial.updates(), 2);
    ASSERT_EQ(cm.get_rho_mdata().ndim_history, 0);

    // Residual fell only fivefold. The first actual Broyden push uses the
    // current input/output pair with beta=0.7 and screening disabled.
    pair(1.0, 3.0);
    trial.update(charge, cm, 1e-7);
    ASSERT_TRUE(trial.fallback());
    EXPECT_EQ(cm.get_rho_mdata().ndim_history, 1);
    EXPECT_NEAR(charge.rho[0][0], 2.4, 1e-12);
    EXPECT_EQ(charge.rho_save[0][0], 3.0);
    pair(2.4, 2.3);
    trial.update(charge, cm, 1e-9);
    EXPECT_EQ(cm.get_rho_mdata().ndim_history, 2);
    EXPECT_EQ(trial.updates(), 2);

    cm.mix_reset();
    module_charge::DirectDensity next;
    pair(1.0, 1.1);
    next.update(charge, cm, 1e-5);
    EXPECT_EQ(next.updates(), 1);
    EXPECT_FALSE(next.fallback());
    EXPECT_EQ(cm.get_rho_mdata().ndim_history, 0);
}

TEST_F(ChargeMixRhoTest, FirstSecantMustRecoverTwoStepBudget)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    std::vector<double> delta;
    module_charge::DirectDensity trial(delta, true);
    const auto pair = [&](double input, double output) {
        for (int ir = 0; ir < pw_basis.nrxx; ++ir)
        {
            charge.rho_save[0][ir] = input;
            charge.rho[0][ir] = output;
        }
    };
    pair(1.0, 2.0);
    trial.update(charge, cm, 1e-5);
    pair(2.0, 3.0);
    delta.assign(pw_basis.nrxx, 0.25);
    trial.update(charge, cm, 1.8e-6);
    ASSERT_FALSE(trial.fallback());
    EXPECT_EQ(charge.rho[0][0], 3.25);
    EXPECT_EQ(charge.rho_save[0][0], 3.0);
    // A tenfold drop from the last trial alone would have passed.
    pair(3.25, 4.25);
    trial.update(charge, cm, 1.4e-7);
    EXPECT_TRUE(trial.fallback());
    EXPECT_NEAR(charge.rho[0][0], 3.95, 1e-12);
    EXPECT_EQ(charge.rho_save[0][0], 4.25);
    pair(3.95, 4.95);
    trial.update(charge, cm, 1e-9);
    EXPECT_EQ(trial.updates(), 2);
}

TEST_F(ChargeMixRhoTest, CumulativeProgressKeepsOnlyDecreasingTrials)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    using Update = module_charge::DirectDensity;
    const std::vector<double> correction(pw_basis.nrxx, 0.25);
    const auto run = [&](Update& trial, double residual)
    {
        for (int i = 0; i < pw_basis.nrxx; ++i)
        {
            charge.rho_save[0][i] = 1.0;
            charge.rho[0][i] = 2.0;
        }
        trial.update(charge, cm, residual);
    };
    Update trial(correction, Update::Progress::SinceStart);
    run(trial, 5.68e-6);
    run(trial, 4.25e-7);
    run(trial, 4.73e-8);
    EXPECT_FALSE(trial.fallback());
    EXPECT_EQ(charge.rho_save[0][0], 2.0);
    EXPECT_EQ(charge.rho[0][0], 2.25);
    run(trial, 6.0e-9);
    EXPECT_TRUE(trial.fallback());
    EXPECT_EQ(trial.updates(), 3);

    Update second(correction, Update::Progress::SinceStart);
    run(second, 1.0e-5);
    run(second, 1.0e-8);
    run(second, 2.0e-8);
    EXPECT_TRUE(second.fallback());
}

TEST_F(ChargeMixRhoTest, FirstSecantNeedsAProposalAndADrop)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.rho_save[0][ir] = 1.0;
        charge.rho[0][ir] = 2.0;
    }
    std::vector<double> delta;
    module_charge::DirectDensity missing(delta, true);
    missing.update(charge, cm, 1e-5);
    missing.update(charge, cm, 1.8e-6);
    EXPECT_TRUE(missing.fallback());

    module_charge::DirectDensity growing(delta, true);
    growing.update(charge, cm, 1e-5);
    delta.assign(pw_basis.nrxx, 0.25);
    growing.update(charge, cm, 1.1e-5);
    EXPECT_TRUE(growing.fallback());

    delta.clear();
    module_charge::DirectDensity ok(delta, true);
    ok.update(charge, cm, 1e-5);
    delta.assign(pw_basis.nrxx, 0.25);
    ok.update(charge, cm, 1.8e-6);
    ok.update(charge, cm, 8e-8);
    EXPECT_EQ(ok.updates(), 3);
    ok.update(charge, cm, 1e-8);
    EXPECT_TRUE(ok.fallback());
}

TEST_F(ChargeMixRhoTest, DirectDensityCorrectionIsNotSavedAsRawOutput)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    std::vector<double> delta(pw_basis.nrxx, 0.25);
    module_charge::DirectDensity trial(delta);
    for (int ir = 0; ir < pw_basis.nrxx; ++ir)
    {
        charge.rho_save[0][ir] = 1.0;
        charge.rho[0][ir] = 3.0;
    }
    trial.update(charge, cm, 1e-5);
    EXPECT_EQ(charge.rho[0][0], 3.25);
    EXPECT_EQ(charge.rho_save[0][0], 3.0);

    charge.save_rho_before_sum_band();
    for (int ir = 0; ir < pw_basis.nrxx; ++ir) { charge.rho[0][ir] = 4.25; }
    trial.update(charge, cm, 5e-6);
    EXPECT_TRUE(trial.fallback());
    // Fallback uses the actual pair (3.25, 4.25), with no further correction.
    EXPECT_NEAR(charge.rho[0][0], 3.95, 1e-12);
    EXPECT_EQ(charge.rho_save[0][0], 4.25);
}

TEST_F(ChargeMixRhoTest, XCGridMatchesBothNonGammaForwardTransforms)
{
    setup_charge(1);
    ASSERT_GT(pw_basis.npw, 0);
    ASSERT_FALSE(pw_basis.gamma_only);
    std::vector<std::complex<double>> porter(pw_basis.nmaxgr);
    for (int i = 0; i < charge.nrxx; ++i)
    {
        charge.rho[0][i] = (i % 17) * .0125 + .035;
        porter[i] += std::complex<double>(charge.rho[0][i], 0.0);
    }
    // Original scalar Hartree path, followed by the GGA real-input path.
    pw_basis.real2recip(porter.data(), porter.data());
    pw_basis.real2recip(charge.rho[0], charge.rhog[0]);
    std::vector<std::complex<double>> reference(charge.rhog[0], charge.rhog[0] + pw_basis.npw);
    for (int i = 0; i < pw_basis.npw; ++i) { EXPECT_EQ(porter[i], reference[i]); }

    module_charge::XCGridScope scope;
    scope.reset(&charge, nullptr, true);
    scope.begin(&charge, nullptr);
    auto* target = scope.hartree_target(&pw_basis, nullptr, charge.rho[0], 1);
    ASSERT_EQ(target, charge.rhog[0]);
    for (int i = 0; i < charge.nrxx; ++i) { porter[i] = charge.rho[0][i]; }
    pw_basis.real2recip(porter.data(), target);
    for (int i = 0; i < pw_basis.npw; ++i) { EXPECT_EQ(target[i], reference[i]); }
    bool valence = false;
    bool core = false;
    ASSERT_TRUE(scope.prepare(&charge, &pw_basis, nullptr, valence, core));
    EXPECT_TRUE(valence);
    EXPECT_FALSE(core);
    pw_basis.real2recip(charge.rho_core, charge.rhog_core);
    scope.end();

    scope.begin(&charge, nullptr);
    ASSERT_TRUE(scope.prepare(&charge, &pw_basis, nullptr, valence, core));
    EXPECT_FALSE(valence);
    EXPECT_TRUE(core);
    scope.end();
    scope.reset(&charge, nullptr, true);
    scope.begin(&charge, nullptr);
    ASSERT_TRUE(scope.prepare(&charge, &pw_basis, nullptr, valence, core));
    EXPECT_FALSE(core);
    EXPECT_FALSE(valence);
}

TEST_F(ChargeMixRhoTest, XCGridForceNeedsConvergenceAndUnchangedFields)
{
    setup_charge(1);
    ASSERT_GT(pw_basis.npw, 0);
    ASSERT_GT(charge.nrxx, 0);
    module_charge::XCGridScope scope;
    scope.reset(&charge, nullptr, true);
    std::vector<double> v(charge.nrxx, 1.125);
    const auto matches = [&]() { return scope.matches(&charge, &pw_basis, nullptr, omega, tpiba); };
    const auto snapshot = [&]() {
        scope.begin(&charge, nullptr);
        bool valence = false;
        bool core = false;
        EXPECT_TRUE(scope.prepare(&charge, &pw_basis, nullptr, valence, core));
        scope.capture(&charge, nullptr, v.data(), charge.nrxx, omega, tpiba);
        scope.end();
    };
    snapshot();
    EXPECT_FALSE(matches());
    scope.next_is_converged(&charge);
    snapshot();
    EXPECT_TRUE(matches());
    EXPECT_FALSE(scope.matches(&charge, &pw_dbasis, nullptr, omega, tpiba));
    EXPECT_FALSE(scope.matches(&charge, &pw_basis, nullptr, 2 * omega, tpiba));
    EXPECT_FALSE(scope.matches(&charge, &pw_basis, nullptr, omega, 2 * tpiba));
    charge.rho[0][0] = 1.;
    EXPECT_FALSE(matches());
    charge.rho[0][0] = 0.;
    charge.rho_core[0] = 1.;
    EXPECT_FALSE(matches());
    charge.rho_core[0] = 0.;
    charge.rhog[0][0] = 1.;
    EXPECT_FALSE(matches());
    charge.rhog[0][0] = 0.;
    charge.rhog_core[0] = 1.;
    EXPECT_FALSE(matches());
    charge.rhog_core[0] = 0.;
    ASSERT_TRUE(matches());
    std::vector<double> restored(charge.nrxx);
    scope.restore(restored.data());
    EXPECT_EQ(restored, v);
    EXPECT_FALSE(matches());
}

TEST_F(ChargeMixRhoTest, XCGridHasNoStateAcrossForceWindows)
{
    setup_charge(1);
    using module_charge::XCGridScope;
    EXPECT_EQ(XCGridScope::current(), nullptr);
    {
        XCGridScope outer;
        outer.reset(&charge, nullptr, true);
        {
            XCGridScope nested;
            EXPECT_EQ(XCGridScope::current(), &nested);
            EXPECT_FALSE(nested.enabled());
        }
        EXPECT_EQ(XCGridScope::current(), &outer);
        outer.reset(&charge, nullptr, false);
        outer.begin(&charge, nullptr);
        EXPECT_EQ(outer.hartree_target(&pw_basis, nullptr, charge.rho[0], 1), nullptr);
    }
    EXPECT_EQ(XCGridScope::current(), nullptr);
}

TEST(PairedFieldsTest, RequiresInversionClosureWithoutNyquist)
{
    using module_charge::PairedFields;
    std::vector<int> bands(3*4*3);
    const auto set = [&](int x, int y, int lo, int hi) {
        auto* a = bands.data() + 3*(x*3+y);
        a[0] = hi-lo+1;
        a[1] = lo;
        a[2] = hi;
    };
    set(0, 0, -2, 2);
    set(1, 1, -2, 0);
    EXPECT_FALSE(PairedFields::closed(4, 3, 6, bands));
    set(3, 2, 0, 2);
    EXPECT_TRUE(PairedFields::closed(4, 3, 6, bands));
    EXPECT_FALSE(PairedFields::closed(4, 3, 4, bands));
    --bands[0];
    EXPECT_FALSE(PairedFields::closed(4, 3, 6, bands));
    ++bands[0];
    set(2, 0, 0, 0);
    EXPECT_FALSE(PairedFields::closed(4, 3, 6, bands));
}


TEST_F(ChargeMixRhoTest, ContractingInverseUsesRawDecreaseAndRetiresOnStall)
{
    Charge_Mixing cm;
    setup_mixing(cm, 1, 2, false);
    setup_charge(1);
    using Update = module_charge::DirectDensity;
    std::vector<double> correction;
    Update trial(correction, Update::Progress::Contracting);
    const auto run = [&](double norm)
    {
        for (int i = 0; i < pw_basis.nrxx; ++i)
        {
            charge.rho_save[0][i] = 1.0;
            charge.rho[0][i] = 2.0;
        }
        trial.update(charge, cm, norm);
    };
    run(1.e-5);
    correction.assign(pw_basis.nrxx, 0.25);
    run(2.e-6);
    run(3.e-7);
    EXPECT_EQ(trial.updates(), 3);
    EXPECT_FALSE(trial.fallback());
    EXPECT_DOUBLE_EQ(charge.rho_save[0][0], 2.0);
    EXPECT_DOUBLE_EQ(charge.rho[0][0], 2.25);
    run(3.e-7);
    EXPECT_TRUE(trial.fallback());
    run(1.e-10);
    EXPECT_EQ(trial.updates(), 3);
}
