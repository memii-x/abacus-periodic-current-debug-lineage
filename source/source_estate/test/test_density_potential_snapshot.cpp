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
