#include "source_estate/module_pot/density_potential_snapshot.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_estate/module_charge/charge.h"
#include "source_base/constants.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_xc/xc_functional.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

// Geometry construction only is stubbed. Charge allocation, FFTs, Hartree,
// PBE/gradcorr and every numerical backend below are the production objects.
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

namespace
{
using Complex = std::complex<double>;
using Snapshot = elecstate::DensityPotentialSnapshot;
using Pp = elecstate::DensitySnapshotPseudopotential;
int test_size = 1;
int test_rank = 0;

struct Inputs
{
    ModulePW::PW_Basis pw;
    std::vector<Atom> atoms;
    UnitCell cell;
    Charge charge;

    Inputs() : pw("cpu", "double")
    {
        pw.initmpi(test_size, test_rank, POOL_WORLD);
        const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
        pw.initgrids(4.0, lattice, 8, 8, 8);
        pw.initparameters(false, 20.0, 1, false);
        pw.setuptransform();
        pw.collect_local_pw();
        pw.collect_uniqgg();
        cell.lat0 = pw.lat0;
        cell.latvec = pw.latvec;
        cell.omega = pw.omega;
        cell.tpiba = pw.tpiba;
        cell.tpiba2 = pw.tpiba2;
        atoms.resize(1);
        atoms[0].ncpp.pp_type = "NC";
        cell.ntype = 1;
        cell.atoms = atoms.data();
        charge.set_rhopw(&pw);
        // ELF-only kinetic arrays may exist even though PBE does not use tau.
        charge.allocate(1, true, false, 0);
        for (int ir = 0; ir < pw.nrxx; ++ir)
        {
            const double x = ModuleBase::TWO_PI * (ir / (pw.ny * pw.nplane)) / pw.nx;
            const double y = ModuleBase::TWO_PI * ((ir / pw.nplane) % pw.ny) / pw.ny;
            const double z = ModuleBase::TWO_PI * (ir % pw.nplane + pw.startz_current) / pw.nz;
            charge.rho[0][ir] = 0.0008 + 0.00017 * std::cos(x) + 0.00011 * std::sin(y);
            charge.rho_core[ir] = 0.0019 + 0.00013 * std::cos(z);
            charge.rho_save[0][ir] = 7.0 + ir;
            charge.kin_r[0][ir] = 11.0 + ir;
            charge.kin_r_save[0][ir] = 13.0 + ir;
        }
        for (int ig = 0; ig < pw.npw; ++ig)
        {
            charge.rhog[0][ig] = Complex(17.0 + ig, -19.0);
            charge.rhog_save[0][ig] = Complex(23.0 + ig, -29.0);
            charge.rhog_core[ig] = Complex(31.0 + ig, -37.0);
        }
        XC_Functional::set_xc_type("PBE");
    }
};

struct ChargeCopy
{
    std::vector<double> rho;
    std::vector<double> rho_save;
    std::vector<double> core;
    std::vector<double> kinetic;
    std::vector<double> kinetic_save;
    std::vector<Complex> reciprocal;
    std::vector<Complex> reciprocal_save;
    std::vector<Complex> core_reciprocal;
    double* rho_pointer;
    double* core_pointer;

    explicit ChargeCopy(const Charge& charge)
    {
        rho.assign(charge.rho[0], charge.rho[0] + charge.nrxx);
        rho_save.assign(charge.rho_save[0], charge.rho_save[0] + charge.nrxx);
        core.assign(charge.rho_core, charge.rho_core + charge.nrxx);
        kinetic.assign(charge.kin_r[0], charge.kin_r[0] + charge.nrxx);
        kinetic_save.assign(charge.kin_r_save[0], charge.kin_r_save[0] + charge.nrxx);
        reciprocal.assign(charge.rhog[0], charge.rhog[0] + charge.ngmc);
        reciprocal_save.assign(charge.rhog_save[0], charge.rhog_save[0] + charge.ngmc);
        core_reciprocal.assign(charge.rhog_core, charge.rhog_core + charge.ngmc);
        rho_pointer = charge.rho[0];
        core_pointer = charge.rho_core;
    }

    void expect_unchanged(const Charge& charge) const
    {
        EXPECT_EQ(charge.rho[0], rho_pointer);
        EXPECT_EQ(charge.rho_core, core_pointer);
        for (int ir = 0; ir < charge.nrxx; ++ir)
        {
            EXPECT_EQ(charge.rho[0][ir], rho[ir]);
            EXPECT_EQ(charge.rho_save[0][ir], rho_save[ir]);
            EXPECT_EQ(charge.rho_core[ir], core[ir]);
            EXPECT_EQ(charge.kin_r[0][ir], kinetic[ir]);
            EXPECT_EQ(charge.kin_r_save[0][ir], kinetic_save[ir]);
        }
        for (int ig = 0; ig < charge.ngmc; ++ig)
        {
            EXPECT_EQ(charge.rhog[0][ig], reciprocal[ig]);
            EXPECT_EQ(charge.rhog_save[0][ig], reciprocal_save[ig]);
            EXPECT_EQ(charge.rhog_core[ig], core_reciprocal[ig]);
        }
    }
};

Snapshot evaluate(const Inputs& input)
{
    return elecstate::evaluate_pbe_hxc_snapshot(input.charge, input.cell, Pp::NormConserving, 0);
}

void expect_same(const ModuleBase::matrix& first, const ModuleBase::matrix& second)
{
    ASSERT_EQ(first.nr, second.nr);
    ASSERT_EQ(first.nc, second.nc);
    for (int i = 0; i < first.nr * first.nc; ++i) { EXPECT_DOUBLE_EQ(first.c[i], second.c[i]); }
}
}

TEST(DensityPotentialSnapshot, RealFourierHartreePreservesArbitraryChargeAndAllInputCaches)
{
    Inputs input;
    const ChargeCopy before(input.charge);
    const auto xc_ids = XC_Functional::get_func_id();
    const int xc_type = XC_Functional::get_func_type();
    const bool xc_ked = XC_Functional::get_ked_flag();
    const double alpha = XC_Functional::get_hybrid_alpha();
    const double omega = XC_Functional::get_hse_omega();
    const auto runtime = XC_Functional::get_runtime_parameters();
    const double saved_energy = elecstate::H_Hartree_pw::hartree_energy;
    elecstate::H_Hartree_pw::hartree_energy = 123.456;
    const Snapshot result = evaluate(input);
    before.expect_unchanged(input.charge);
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, 123.456);
    EXPECT_EQ(XC_Functional::get_func_id(), xc_ids);
    EXPECT_EQ(XC_Functional::get_func_type(), xc_type);
    EXPECT_EQ(XC_Functional::get_ked_flag(), xc_ked);
    EXPECT_EQ(XC_Functional::get_hybrid_alpha(), alpha);
    EXPECT_EQ(XC_Functional::get_hse_omega(), omega);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_temperature, runtime.xc_temperature);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_fock_alpha, runtime.exx_fock_alpha);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_erfc_alpha, runtime.exx_erfc_alpha);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_exch_ext, runtime.xc_exch_ext);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_corr_ext, runtime.xc_corr_ext);
    // Both test amplitudes integrate below 0.1 and are unrelated to nelec.
    EXPECT_NEAR(result.valence_electron_count, 0.0008 * input.cell.omega, 1e-15);
    EXPECT_LT(result.valence_electron_count, 0.1);
    const double factor = ModuleBase::e2 * ModuleBase::FOUR_PI / input.cell.tpiba2;
    const double expected_energy = input.cell.omega * factor * (0.00017 * 0.00017 + 0.00011 * 0.00011) / 4.0;
    EXPECT_NEAR(result.hartree_energy_ry, expected_energy, 1e-16);
    for (int ir = 0; ir < input.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (input.pw.ny * input.pw.nplane)) / input.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / input.pw.nplane) % input.pw.ny) / input.pw.ny;
        const double expected = factor * (0.00017 * std::cos(x) + 0.00011 * std::sin(y));
        EXPECT_NEAR(result.hartree_ry(0, ir), expected, 2e-13);
        EXPECT_DOUBLE_EQ(result.hxc_ry(0, ir), result.hartree_ry(0, ir) + result.xc_ry(0, ir));
    }
    const Snapshot repeat = evaluate(input);
    expect_same(result.hxc_ry, repeat.hxc_ry);
    EXPECT_DOUBLE_EQ(result.xc_energy_ry, repeat.xc_energy_ry);
    before.expect_unchanged(input.charge);
    elecstate::H_Hartree_pw::hartree_energy = saved_energy;
}

TEST(DensityPotentialSnapshot, PbeMatchesProductionPrimitiveAndCoreOnlyChangesXc)
{
    Inputs input;
    const Snapshot first = evaluate(input);
    Charge direct;
    direct.set_rhopw(&input.pw);
    direct.allocate(1, false, false, 0);
    std::copy(input.charge.rho[0], input.charge.rho[0] + input.pw.nrxx, direct.rho[0]);
    std::copy(input.charge.rho_core, input.charge.rho_core + input.pw.nrxx, direct.rho_core);
    const double alpha = XC_Functional::get_hybrid_alpha();
    const double omega = XC_Functional::get_hse_omega();
    const auto reference = XC_Functional::v_xc(input.pw.nrxx, &direct, &input.cell, 1, false, false, 0, alpha, omega);
    expect_same(first.xc_ry, std::get<2>(reference));
    EXPECT_DOUBLE_EQ(first.xc_energy_ry, std::get<0>(reference));
    EXPECT_DOUBLE_EQ(first.xc_potential_integral_ry, std::get<1>(reference));
    double reciprocal_norm = 0.0;
    for (int ig = 0; ig < input.pw.npw; ++ig) { reciprocal_norm += std::norm(direct.rhog[0][ig]); }
    Parallel_Reduce::reduce_pool(reciprocal_norm);
    EXPECT_GT(reciprocal_norm, 0.0);
    std::fill(input.charge.rho_core, input.charge.rho_core + input.pw.nrxx, 0.0);
    const Snapshot no_core = evaluate(input);
    expect_same(first.hartree_ry, no_core.hartree_ry);
    EXPECT_DOUBLE_EQ(first.hartree_energy_ry, no_core.hartree_energy_ry);
    EXPECT_GT(std::abs(first.xc_energy_ry - no_core.xc_energy_ry), 1e-8);
    for (int ir = 0; ir < input.pw.nrxx; ++ir) { input.charge.rho[0][ir] *= 0.83; }
    const Snapshot scaled = evaluate(input);
    EXPECT_NEAR(scaled.valence_electron_count, 0.83 * no_core.valence_electron_count, 1e-15);
    EXPECT_NEAR(scaled.hartree_energy_ry, 0.83 * 0.83 * no_core.hartree_energy_ry, 1e-16);
}

TEST(DensityPotentialSnapshot, ReturnedMatricesOwnStorageAfterInputsAreDestroyed)
{
    Snapshot snapshot;
    double expected = 0.0;
    {
        Inputs input;
        snapshot = evaluate(input);
        const Snapshot again = evaluate(input);
        EXPECT_NE(snapshot.hartree_ry.c, snapshot.xc_ry.c);
        EXPECT_NE(snapshot.hxc_ry.c, snapshot.xc_ry.c);
        EXPECT_NE(snapshot.hxc_ry.c, again.hxc_ry.c);
        expected = snapshot.hxc_ry(0, 0);
    }
    EXPECT_EQ(snapshot.hxc_ry(0, 0), expected);
    EXPECT_TRUE(std::isfinite(snapshot.xc_energy_ry));
}

TEST(DensityPotentialSnapshot, PoolRejectsRankLocalShapeNonfiniteAndUnsupportedInputsBeforeFft)
{
    Inputs input;
    const ChargeCopy before(input.charge);
    const int fault_rank = test_size > 1 ? 1 : 0;
    if (test_rank == fault_rank) { --input.charge.nrxx; }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    input.charge.nrxx = input.pw.nrxx;
    const double original = input.charge.rho[0][0];
    if (test_rank == fault_rank) { input.charge.rho[0][0] = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    if (test_rank == fault_rank) { EXPECT_TRUE(std::isnan(input.charge.rho[0][0])); }
    input.charge.rho[0][0] = original;
    const double original_core = input.charge.rho_core[0];
    if (test_rank == fault_rank) { input.charge.rho_core[0] = std::numeric_limits<double>::infinity(); }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    if (test_rank == fault_rank) { EXPECT_TRUE(std::isinf(input.charge.rho_core[0])); }
    input.charge.rho_core[0] = original_core;
    if (test_rank == fault_rank) { input.atoms[0].ncpp.tvanp = true; }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    input.atoms[0].ncpp.tvanp = false;
    Pp kind = Pp::NormConserving;
    if (test_rank == fault_rank) { kind = Pp::Paw; }
    EXPECT_THROW(elecstate::evaluate_pbe_hxc_snapshot(input.charge, input.cell, kind, 0), std::invalid_argument);
    int gradient = 0;
    if (test_rank == fault_rank) { gradient = 2; }
    EXPECT_THROW(elecstate::evaluate_pbe_hxc_snapshot(input.charge, input.cell, Pp::NormConserving, gradient), std::invalid_argument);
    if (test_rank == fault_rank) { input.cell.omega *= 1.01; }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    input.cell.omega = input.pw.omega;
    if (test_rank == fault_rank) { input.charge.nspin = 2; }
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    input.charge.nspin = 1;
    before.expect_unchanged(input.charge);
    const Snapshot recovered = evaluate(input);
    EXPECT_TRUE(std::isfinite(recovered.xc_energy_ry));
}

TEST(DensityPotentialSnapshot, DoesNotSelectPbeWhenAnotherFunctionalOrTauGraphIsActive)
{
    Inputs input;
    XC_Functional::set_xc_type("PZ");
    const auto ids = XC_Functional::get_func_id();
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    EXPECT_EQ(XC_Functional::get_func_id(), ids);
    EXPECT_EQ(XC_Functional::get_func_type(), 1);
    XC_Functional::set_xc_type("PBE");
    input.charge.meta_gga = true;
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    input.charge.meta_gga = false;
    XC_Functional::set_ked_flag(true);
    EXPECT_THROW(evaluate(input), std::invalid_argument);
    EXPECT_TRUE(XC_Functional::get_ked_flag());
    XC_Functional::set_ked_flag(false);
    const Snapshot recovered = evaluate(input);
    EXPECT_TRUE(std::isfinite(recovered.hartree_energy_ry));
}

namespace
{
elecstate::InputPotentialStamp source_stamp()
{
    elecstate::InputPotentialStamp result;
    result.electronic_step = 7;
    result.scf_iteration = 3;
    result.time_au = 1.25;
    result.frame = "native-real-grid; common-A-layer-7";
    result.source_version = "a07b544a44fe4f48f0df2d418351f5f923054cf8";
    return result;
}
struct PotentialArrays
{
    ModuleBase::matrix effective;
    std::vector<double> fixed;
    explicit PotentialArrays(const Inputs& input)
    {
        const auto hxc = evaluate(input);
        effective = hxc.hxc_ry;
        fixed.resize(input.pw.nrxx);
        for (int ir=0;ir<input.pw.nrxx;++ir)
        {
            fixed[ir] = .37+.019*std::cos(.13*ir);
            effective(0,ir) += fixed[ir];
        }
    }
};
using InputSnapshot = elecstate::InputDensityPotentialSnapshot;
InputSnapshot capture(const Inputs& input, const PotentialArrays& potentials)
{
    const double tolerance = 1e-12;
    const auto stamp = source_stamp();
    return elecstate::capture_pbe_input_potential_snapshot(input.charge,potentials.effective,
        potentials.fixed,input.cell,Pp::NormConserving,0,stamp,tolerance);
}
}

TEST(InputDensityPotentialSnapshot, OwnedValuesMovesAndActiveArrayChangesPreserveTheReference)
{
    static_assert(!std::is_copy_constructible<InputSnapshot>::value,"Snapshot owns its Charge");
    static_assert(std::is_move_constructible<InputSnapshot>::value,"Snapshot is move-only");
    Inputs input;
    Parallel_Grid grid(input.pw.nx,input.pw.ny,input.pw.nz,input.pw.nplane,input.pw.nrxx,1,input.pw.nplane);
    input.charge.pgrid = &grid;
    PotentialArrays potentials(input);
    const ChargeCopy before(input.charge);
    const auto effective_before = potentials.effective;
    const auto fixed_before = potentials.fixed;
    const auto expected = evaluate(input);
    const auto ids = XC_Functional::get_func_id();
    const double energy = elecstate::H_Hartree_pw::hartree_energy;
    elecstate::H_Hartree_pw::hartree_energy = 311.25;
    auto snapshot = capture(input,potentials);
    ASSERT_TRUE(snapshot.has_value());
    snapshot.validate_context(input.cell);
    EXPECT_LE(snapshot.normalized_hxc_residual(),1e-12);
    EXPECT_NE(snapshot.reference_charge().rho[0],input.charge.rho[0]);
    EXPECT_NE(snapshot.reference_charge().rho_core,input.charge.rho_core);
    EXPECT_EQ(snapshot.reference_charge().rhopw,&input.pw);
    EXPECT_EQ(snapshot.reference_charge().pgrid,&grid);
    EXPECT_EQ(snapshot.reference_charge().nrxx,input.charge.nrxx);
    EXPECT_EQ(snapshot.reference_charge().nxyz,input.charge.nxyz);
    EXPECT_EQ(snapshot.reference_charge().ngmc,input.charge.ngmc);
    EXPECT_EQ(snapshot.reference_charge().nspin,1);
    EXPECT_FALSE(snapshot.reference_charge().meta_gga);
    EXPECT_EQ(snapshot.stamp().electronic_step,7);
    EXPECT_EQ(snapshot.stamp().scf_iteration,3);
    EXPECT_EQ(snapshot.stamp().source_version,source_stamp().source_version);
    EXPECT_EQ(snapshot.stamp().frame,source_stamp().frame);
    EXPECT_DOUBLE_EQ(snapshot.stamp().time_au,1.25);
    expect_same(snapshot.effective_potential_ry(),effective_before);
    expect_same(snapshot.rebuilt_hxc().hxc_ry,expected.hxc_ry);
    before.expect_unchanged(input.charge);
    expect_same(potentials.effective,effective_before);
    EXPECT_EQ(potentials.fixed,fixed_before);
    EXPECT_EQ(XC_Functional::get_func_id(),ids);
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,311.25);
    auto moved = std::move(snapshot);
    EXPECT_FALSE(snapshot.has_value());
    EXPECT_THROW(snapshot.reference_charge(),std::logic_error);
    snapshot = std::move(moved);
    EXPECT_FALSE(moved.has_value());
    for (int ir=0;ir<input.pw.nrxx;++ir)
    {
        input.charge.rho[0][ir] *= .83;
        input.charge.rho_core[ir] += .001;
        potentials.effective(0,ir) += 5;
        potentials.fixed[ir] -= 3;
        EXPECT_DOUBLE_EQ(snapshot.reference_charge().rho[0][ir],before.rho[ir]);
        EXPECT_DOUBLE_EQ(snapshot.reference_charge().rho_core[ir],before.core[ir]);
        EXPECT_DOUBLE_EQ(snapshot.fixed_potential_ry()(0,ir),fixed_before[ir]);
    }
    snapshot.validate_context(input.cell);
    const auto repeat = elecstate::evaluate_pbe_hxc_snapshot(snapshot.reference_charge(),input.cell,Pp::NormConserving,0);
    expect_same(repeat.hxc_ry,expected.hxc_ry);
    expect_same(snapshot.effective_potential_ry(),effective_before);
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy,311.25);
    elecstate::H_Hartree_pw::hartree_energy = energy;
}

TEST(InputDensityPotentialSnapshot, ActiveChargeAndPotentialArrayOwnersMayDieWhilePwRemainsLive)
{
    Inputs geometry;
    InputSnapshot snapshot;
    double expected_rho = 0;
    double expected_potential = 0;
    {
        std::unique_ptr<Charge> active(new Charge());
        active->set_rhopw(&geometry.pw);
        active->allocate(1,false,false,0);
        std::copy(geometry.charge.rho[0],geometry.charge.rho[0]+geometry.pw.nrxx,active->rho[0]);
        std::copy(geometry.charge.rho_core,geometry.charge.rho_core+geometry.pw.nrxx,active->rho_core);
        const auto hxc = elecstate::evaluate_pbe_hxc_snapshot(*active,geometry.cell,Pp::NormConserving,0);
        auto effective = hxc.hxc_ry;
        const std::vector<double> fixed(geometry.pw.nrxx,.5);
        for (int ir=0;ir<geometry.pw.nrxx;++ir) { effective(0,ir) += fixed[ir]; }
        const auto stamp = source_stamp();
        const double tolerance = 1e-12;
        snapshot = elecstate::capture_pbe_input_potential_snapshot(*active,effective,fixed,
            geometry.cell,Pp::NormConserving,0,stamp,tolerance);
        expected_rho = active->rho[0][0];
        expected_potential = effective(0,0);
    }
    snapshot.validate_context(geometry.cell);
    EXPECT_DOUBLE_EQ(snapshot.reference_charge().rho[0][0],expected_rho);
    EXPECT_DOUBLE_EQ(snapshot.effective_potential_ry()(0,0),expected_potential);
    const auto repeat = elecstate::evaluate_pbe_hxc_snapshot(snapshot.reference_charge(),geometry.cell,Pp::NormConserving,0);
    expect_same(repeat.hxc_ry,snapshot.rebuilt_hxc().hxc_ry);
}

TEST(InputDensityPotentialSnapshot, WrongOutputDensityAndRankLocalInputsRejectThenRecover)
{
    Inputs input;
    PotentialArrays potentials(input);
    const ChargeCopy before(input.charge);
    auto stamp = source_stamp();
    double tolerance = 1e-12;
    const int fault_rank = test_size>1?1:0;
    const auto attempt = [&]() {
        return elecstate::capture_pbe_input_potential_snapshot(input.charge,potentials.effective,
            potentials.fixed,input.cell,Pp::NormConserving,0,stamp,tolerance);
    };
    for (int ir=0;ir<input.pw.nrxx;++ir) { input.charge.rho[0][ir] *= .83; }
    EXPECT_THROW(attempt(),std::invalid_argument); // rho_out paired with the earlier rho_in's Veff.
    std::copy(before.rho.begin(),before.rho.end(),input.charge.rho[0]);
    for (int ir=0;ir<input.pw.nrxx;++ir) { input.charge.rho_core[ir] += .001; }
    EXPECT_THROW(attempt(),std::invalid_argument);
    std::copy(before.core.begin(),before.core.end(),input.charge.rho_core);
    const auto saved_effective = potentials.effective;
    const auto saved_fixed = potentials.fixed;
    if (test_rank==fault_rank) { potentials.effective.create(1,input.pw.nrxx-1); }
    EXPECT_THROW(attempt(),std::invalid_argument); potentials.effective = saved_effective;
    if (test_rank==fault_rank) { potentials.fixed.pop_back(); }
    EXPECT_THROW(attempt(),std::invalid_argument); potentials.fixed = saved_fixed;
    if (test_rank==fault_rank) { potentials.effective(0,0) = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(attempt(),std::invalid_argument); potentials.effective = saved_effective;
    if (test_rank==fault_rank) { potentials.fixed[0] = std::numeric_limits<double>::infinity(); }
    EXPECT_THROW(attempt(),std::invalid_argument); potentials.fixed = saved_fixed;
    if (test_rank==fault_rank) { potentials.effective(0,0) += .01; }
    EXPECT_THROW(attempt(),std::invalid_argument); potentials.effective = saved_effective;
    if (test_rank==fault_rank) { stamp.frame.clear(); }
    EXPECT_THROW(attempt(),std::invalid_argument); stamp = source_stamp();
    if (test_rank==fault_rank) { tolerance = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(attempt(),std::invalid_argument); tolerance = 1e-12;
    const int saved_pool_rank = input.pw.poolrank;
    if (test_rank==fault_rank)
    {
        const int different_rank = test_size==2 ? 1-saved_pool_rank : saved_pool_rank+1;
        input.pw.poolrank = different_rank;
    }
    EXPECT_THROW(attempt(),std::invalid_argument); input.pw.poolrank = saved_pool_rank;
    if (test_size==2)
    {
        for (int fault=0;fault<6;++fault)
        {
            if (test_rank==fault_rank)
            {
                if (fault==0) { stamp.frame += "-other"; }
                if (fault==1) { stamp.source_version.back() = '9'; }
                if (fault==2) { ++stamp.electronic_step; }
                if (fault==3) { stamp.time_au += .01; }
                if (fault==4) { tolerance *= 2; }
                if (fault==5) { ++stamp.scf_iteration; }
            }
            EXPECT_THROW(attempt(),std::invalid_argument);
            stamp = source_stamp(); tolerance = 1e-12;
        }
    }
    const auto recovered = attempt(); recovered.validate_context(input.cell);
    EXPECT_LE(recovered.normalized_hxc_residual(),1e-12);
    before.expect_unchanged(input.charge);
}

TEST(InputDensityPotentialSnapshot, ExplicitContextValidationRejectsGeometryMappingsAndXcChanges)
{
    Inputs input;
    Parallel_Grid grid(input.pw.nx,input.pw.ny,input.pw.nz,input.pw.nplane,input.pw.nrxx,1,input.pw.nplane);
    input.charge.pgrid = &grid;
    PotentialArrays potentials(input);
    const auto snapshot = capture(input,potentials);
    const int fault_rank = test_size>1?1:0;
    const int initial_start = input.pw.startz_current;
    if (test_rank==fault_rank) { ++input.pw.startz_current; }
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument);
    input.pw.startz_current = initial_start;
    const double initial_g = input.pw.gg[0];
    if (test_rank==fault_rank) { input.pw.gg[0] += .125; }
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument); input.pw.gg[0] = initial_g;
    const int initial_map = input.pw.ig2isz[0];
    if (test_rank==fault_rank) { ++input.pw.ig2isz[0]; }
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument); input.pw.ig2isz[0] = initial_map;
    if (test_rank==fault_rank) { input.cell.latvec.e12 += .01; }
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument); input.cell.latvec.e12 = input.pw.latvec.e12;
    if (test_rank==fault_rank)
    {
        grid = Parallel_Grid(input.pw.nx+1,input.pw.ny,input.pw.nz,input.pw.nplane,input.pw.nrxx,1,input.pw.nplane);
    }
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument);
    grid = Parallel_Grid(input.pw.nx,input.pw.ny,input.pw.nz,input.pw.nplane,input.pw.nrxx,1,input.pw.nplane);
    const auto old_parameters = XC_Functional::get_runtime_parameters();
    auto new_parameters = old_parameters;
    if (test_rank==fault_rank) { new_parameters.xc_temperature += .01; }
    XC_Functional::set_runtime_parameters(new_parameters);
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument);
    XC_Functional::set_runtime_parameters(old_parameters);
    XC_Functional::set_xc_type("PZ");
    EXPECT_THROW(snapshot.validate_context(input.cell),std::invalid_argument);
    XC_Functional::set_xc_type("PBE");
    snapshot.validate_context(input.cell);
    EXPECT_TRUE(snapshot.has_value());
}

int main(int argc, char** argv)
{
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, test_size, threads, test_rank);
    POOL_WORLD = MPI_COMM_WORLD;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
    Parallel_Reduce::reduce_pool(&result, 1);
    Parallel_Global::finalize_mpi();
    return result;
}
