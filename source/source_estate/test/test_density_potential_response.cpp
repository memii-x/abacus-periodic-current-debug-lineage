#include "source_estate/module_pot/density_potential_response.h"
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
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

// Only geometry constructors are stubbed. Charge, PW FFTs, Hartree and PBE
// are the production objects, as in test_density_potential_snapshot.cpp.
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
using Response = elecstate::DensityPotentialResponse;
using Pp = elecstate::DensitySnapshotPseudopotential;
using Complex = std::complex<double>;
int test_size = 1;
int test_rank = 0;

struct Inputs
{
    ModulePW::PW_Basis pw;
    std::vector<Atom> atoms;
    UnitCell cell;
    Charge charge;
    std::vector<double> direction;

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
        charge.allocate(1, true, false, 0);
        direction.resize(pw.nrxx);
        for (int ir = 0; ir < pw.nrxx; ++ir)
        {
            const double x = ModuleBase::TWO_PI * (ir / (pw.ny * pw.nplane)) / pw.nx;
            const double y = ModuleBase::TWO_PI * ((ir / pw.nplane) % pw.ny) / pw.ny;
            charge.rho[0][ir] = 0.0008 + 0.00017 * std::cos(x) + 0.00011 * std::sin(y);
            charge.rho_core[ir] = 0.0019;
            direction[ir] = 0.0001 + 0.00034 * std::cos(x) + 0.00022 * std::sin(y);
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

struct InputCopy
{
    std::vector<std::vector<double>> real;
    std::vector<std::vector<Complex>> reciprocal;
    double* rho_pointer;
    double* core_pointer;

    explicit InputCopy(const Inputs& in)
    {
        const Charge& c = in.charge;
        const double* real_ptrs[] = {c.rho[0], c.rho_core, c.rho_save[0], c.kin_r[0], c.kin_r_save[0]};
        for (const double* p : real_ptrs) { real.emplace_back(p, p + c.nrxx); }
        const Complex* reciprocal_ptrs[] = {c.rhog[0], c.rhog_save[0], c.rhog_core};
        for (const Complex* p : reciprocal_ptrs) { reciprocal.emplace_back(p, p + c.ngmc); }
        rho_pointer = c.rho[0];
        core_pointer = c.rho_core;
    }

    void expect_unchanged(const Inputs& in) const
    {
        const Charge& c = in.charge;
        EXPECT_EQ(c.rho[0], rho_pointer);
        EXPECT_EQ(c.rho_core, core_pointer);
        const double* real_ptrs[] = {c.rho[0], c.rho_core, c.rho_save[0], c.kin_r[0], c.kin_r_save[0]};
        for (int i = 0; i < 5; ++i)
        {
            for (int j = 0; j < c.nrxx; ++j) { EXPECT_EQ(real_ptrs[i][j], real[i][j]); }
        }
        const Complex* reciprocal_ptrs[] = {c.rhog[0], c.rhog_save[0], c.rhog_core};
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < c.ngmc; ++j) { EXPECT_EQ(reciprocal_ptrs[i][j], reciprocal[i][j]); }
        }
    }
};

Response evaluate(const Inputs& in, const std::vector<double>& direction, const double epsilon)
{
    return elecstate::evaluate_pbe_hxc_response_fd(in.charge, direction, in.cell, Pp::NormConserving, 0, epsilon);
}

Response analytic(const Inputs& in, const std::vector<double>& direction)
{
    return elecstate::evaluate_pbe_hxc_response(in.charge, direction, in.cell, Pp::NormConserving, 0);
}

double distance(const ModuleBase::matrix& first, const ModuleBase::matrix& second)
{
    double sum = 0.0;
    for (int i = 0; i < first.nr * first.nc; ++i)
    {
        const double delta = first.c[i] - second.c[i];
        sum += delta * delta;
    }
    Parallel_Reduce::reduce_pool(sum);
    return std::sqrt(sum);
}

// Check the ENTIRE perturbation interval, not only its endpoints. sigma is a
// convex quadratic in epsilon, whose minimum may be inside the interval.
void expect_fixed_branches(const Inputs& in, const std::vector<double>& direction, const double epsilon)
{
    std::vector<double> total(in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        total[ir] = in.charge.rho[0][ir] + in.charge.rho_core[ir];
    }
    std::vector<Complex> reciprocal(in.pw.npw);
    std::vector<Complex> core_reciprocal(in.pw.npw);
    std::vector<ModuleBase::Vector3<double>> gradient(in.pw.nrxx);
    std::vector<ModuleBase::Vector3<double>> delta_gradient(in.pw.nrxx);
    in.pw.real2recip(in.charge.rho[0], reciprocal.data());
    in.pw.real2recip(in.charge.rho_core, core_reciprocal.data());
    for (int ig = 0; ig < in.pw.npw; ++ig) { reciprocal[ig] += core_reciprocal[ig]; }
    XC_Functional::grad_rho(reciprocal.data(), gradient.data(), &in.pw, in.cell.tpiba);
    in.pw.real2recip(direction.data(), reciprocal.data());
    XC_Functional::grad_rho(reciprocal.data(), delta_gradient.data(), &in.pw, in.cell.tpiba);
    int active = 0;
    int inactive = 0;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double n0 = total[ir];
        const double spread = epsilon * std::abs(direction[ir]);
        const double abs_max = std::abs(n0) + spread;
        const double abs_min = std::max(0.0, std::abs(n0) - spread);
        const bool local_active = std::abs(n0) > 1e-10;
        if (local_active) { EXPECT_GT(abs_min, 1e-10); }
        else { EXPECT_LE(abs_max, 1e-10); }
        const double a = gradient[ir].norm2();
        const double b = 2.0 * (gradient[ir] * delta_gradient[ir]);
        const double c = delta_gradient[ir].norm2();
        const double left = a - b * epsilon + c * epsilon * epsilon;
        const double right = a + b * epsilon + c * epsilon * epsilon;
        double sigma_min = std::min(left, right);
        const double sigma_max = std::max(left, right);
        if (c > 0.0)
        {
            const double vertex = -b / (2.0 * c);
            if (std::abs(vertex) < epsilon)
            {
                sigma_min = std::min(sigma_min, a + b * vertex + c * vertex * vertex);
            }
        }
        const bool gga_active = std::abs(n0) > 1e-6 && a >= 1e-10;
        if (gga_active)
        {
            ++active;
            EXPECT_GT(abs_min, 1e-6);
            EXPECT_GE(sigma_min, 1e-10);
        }
        else
        {
            ++inactive;
            EXPECT_TRUE(abs_max <= 1e-6 || sigma_max < 1e-10);
        }
    }
    Parallel_Reduce::reduce_pool(&active, 1);
    Parallel_Reduce::reduce_pool(&inactive, 1);
    std::cout << "PBE fixed branch interval +/-" << epsilon << " active=" << active
              << " inactive=" << inactive << std::endl;
}
}

TEST(DensityPotentialResponse, SignedNonzeroChargeHartreeAndAllInputStateArePreserved)
{
    Inputs in;
    expect_fixed_branches(in, in.direction, 0.4);
    InputCopy before(in);
    const auto ids = XC_Functional::get_func_id();
    const auto parameters = XC_Functional::get_runtime_parameters();
    const double saved_energy = elecstate::H_Hartree_pw::hartree_energy;
    elecstate::H_Hartree_pw::hartree_energy = 123.456;
    const Response response = evaluate(in, in.direction, 0.01);
    EXPECT_TRUE(XC_Functional::is_builtin_pbe());
    EXPECT_EQ(XC_Functional::get_func_id(), ids);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_temperature, parameters.xc_temperature);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_fock_alpha, parameters.exx_fock_alpha);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_erfc_alpha, parameters.exx_erfc_alpha);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_exch_ext, parameters.xc_exch_ext);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_corr_ext, parameters.xc_corr_ext);
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, 123.456);
    elecstate::H_Hartree_pw::hartree_energy = saved_energy;
    before.expect_unchanged(in);
    EXPECT_LT(*std::min_element(in.direction.begin(), in.direction.end()), 0.0);
    EXPECT_NEAR(response.direction_electrons, 0.0001 * in.cell.omega, 1e-15);
    const double factor = ModuleBase::e2 * ModuleBase::FOUR_PI / in.cell.tpiba2;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        const double expected = factor * (0.00034 * std::cos(x) + 0.00022 * std::sin(y));
        EXPECT_NEAR(response.hartree_ry(0, ir), expected, 2e-12);
    }
}

TEST(DensityPotentialResponse, FixedEpsilonScanShowsSecondOrderAndSignedLinearity)
{
    Inputs in;
    std::vector<ModuleBase::matrix> scans;
    const double epsilons[] = {0.4, 0.2, 0.1, 0.05};
    for (const double epsilon : epsilons)
    {
        const Response result = evaluate(in, in.direction, epsilon);
        scans.push_back(result.xc_ry);
    }
    const double first = distance(scans[0], scans[1]);
    const double second = distance(scans[1], scans[2]);
    const double third = distance(scans[2], scans[3]);
    std::cout << "PBE FD adjacent differences " << first << " " << second << " " << third << std::endl;
    EXPECT_GT(first / second, 3.7);
    EXPECT_LT(first / second, 4.3);
    EXPECT_GT(second / third, 3.7);
    EXPECT_LT(second / third, 4.3);
    const Response plain = evaluate(in, in.direction, 1e-4);
    std::vector<double> reversed(in.direction);
    for (double& value : reversed) { value *= -2.0; }
    const Response scaled = evaluate(in, reversed, 1e-4);
    ModuleBase::matrix expected(plain.hxc_ry);
    for (int i = 0; i < expected.nr * expected.nc; ++i) { expected.c[i] *= -2.0; }
    EXPECT_LT(distance(scaled.hxc_ry, expected), 1e-8);

    std::vector<double> other(in.pw.nrxx);
    std::vector<double> combined(in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        other[ir] = -0.00005 + 0.00019 * std::cos(2.0 * x) - 0.00008 * std::sin(y);
        combined[ir] = 0.7 * in.direction[ir] - 0.4 * other[ir];
    }
    expect_fixed_branches(in, other, 1e-4);
    expect_fixed_branches(in, combined, 1e-4);
    const Response second_direction = evaluate(in, other, 1e-4);
    const Response sum_direction = evaluate(in, combined, 1e-4);
    for (int i = 0; i < expected.nr * expected.nc; ++i)
    {
        expected.c[i] = 0.7 * plain.hxc_ry.c[i] - 0.4 * second_direction.hxc_ry.c[i];
    }
    const double fd_linearity_error = distance(sum_direction.hxc_ry, expected);
    std::cout << "PBE FD noncollinear additivity error " << fd_linearity_error << std::endl;
    EXPECT_LT(fd_linearity_error, 1e-8);
}

TEST(DensityPotentialResponse, CoreIsFixedAndOwnedResultsOutliveInputs)
{
    Response owned;
    Response owned_analytic;
    {
        Inputs in;
        const Response with_core = evaluate(in, in.direction, 0.001);
        std::fill(in.charge.rho_core, in.charge.rho_core + in.pw.nrxx, 0.0);
        const Response no_core = evaluate(in, in.direction, 0.001);
        EXPECT_LT(distance(with_core.hartree_ry, no_core.hartree_ry), 1e-14);
        EXPECT_GT(distance(with_core.xc_ry, no_core.xc_ry), 1e-5);
        owned = evaluate(in, in.direction, 0.001);
        owned_analytic = analytic(in, in.direction);
        const Response repeat = evaluate(in, in.direction, 0.001);
        EXPECT_DOUBLE_EQ(distance(owned.hxc_ry, repeat.hxc_ry), 0.0);
    }
    ASSERT_GT(owned.hxc_ry.nc, 0);
    EXPECT_TRUE(std::isfinite(owned.hxc_ry(0, 0)));
    ModuleBase::matrix copy(owned.hxc_ry);
    EXPECT_NE(copy.c, owned.hxc_ry.c);
    ASSERT_GT(owned_analytic.hxc_ry.nc, 0);
    EXPECT_TRUE(std::isfinite(owned_analytic.hxc_ry(0, 0)));
    ModuleBase::matrix analytic_copy(owned_analytic.hxc_ry);
    EXPECT_NE(analytic_copy.c, owned_analytic.hxc_ry.c);
}

TEST(DensityPotentialResponse, CollectiveInvalidInputAndBackendFailBeforeResponse)
{
    Inputs in;
    std::vector<double> bad(in.direction);
    if (test_rank == test_size - 1) { bad[0] = std::numeric_limits<double>::quiet_NaN(); }
    EXPECT_THROW(evaluate(in, bad, 0.01), std::invalid_argument);
    EXPECT_THROW(evaluate(in, in.direction, 0.0), std::invalid_argument);
    EXPECT_THROW(evaluate(in, in.direction, std::numeric_limits<double>::max()), std::invalid_argument);
    EXPECT_THROW(evaluate(in, in.direction, std::numeric_limits<double>::denorm_min()), std::invalid_argument);
    if (test_size > 1)
    {
        const double epsilon = test_rank == 0 ? 0.01 : 0.02;
        EXPECT_THROW(evaluate(in, in.direction, epsilon), std::invalid_argument);
    }
    XC_Functional::set_xc_type("PZ");
    const auto ids = XC_Functional::get_func_id();
    EXPECT_THROW(evaluate(in, in.direction, 0.01), std::invalid_argument);
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
    EXPECT_EQ(XC_Functional::get_func_id(), ids);
    EXPECT_FALSE(XC_Functional::is_builtin_pbe());
    XC_Functional::set_xc_type("PBE");
}

TEST(DensityPotentialResponse, AnalyticBuiltinMatchesSnapshotOracleAndNoncollinearLinearity)
{
    Inputs in;
    const InputCopy before(in);
    const double saved_energy = elecstate::H_Hartree_pw::hartree_energy;
    elecstate::H_Hartree_pw::hartree_energy = 987.654;
    const auto parameters = XC_Functional::get_runtime_parameters();
    const auto ids = XC_Functional::get_func_id();
    const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
    const double hse_omega = XC_Functional::get_hse_omega();
    const Response exact = analytic(in, in.direction);
    EXPECT_DOUBLE_EQ(exact.finite_difference_epsilon, 0.0);
    EXPECT_NEAR(exact.direction_electrons, 0.0001 * in.cell.omega, 1e-15);
    const double hartree_factor = ModuleBase::e2 * ModuleBase::FOUR_PI / in.cell.tpiba2;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        const double expected_hartree = hartree_factor * (0.00034 * std::cos(x) + 0.00022 * std::sin(y));
        EXPECT_NEAR(exact.hartree_ry(0, ir), expected_hartree, 2e-13);
    }
    EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, 987.654);
    elecstate::H_Hartree_pw::hartree_energy = saved_energy;
    EXPECT_TRUE(XC_Functional::is_builtin_pbe());
    EXPECT_EQ(XC_Functional::get_func_id(), ids);
    EXPECT_DOUBLE_EQ(XC_Functional::get_hybrid_alpha(), hybrid_alpha);
    EXPECT_DOUBLE_EQ(XC_Functional::get_hse_omega(), hse_omega);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_temperature, parameters.xc_temperature);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_exch_ext, parameters.xc_exch_ext);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_corr_ext, parameters.xc_corr_ext);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_fock_alpha, parameters.exx_fock_alpha);
    EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_erfc_alpha, parameters.exx_erfc_alpha);
    before.expect_unchanged(in);
    expect_fixed_branches(in, in.direction, 0.1);
    const double epsilons[] = {0.1, 0.05, 0.025, 0.0125, 1e-4};
    std::vector<double> errors;
    for (const double epsilon : epsilons)
    {
        const Response oracle = evaluate(in, in.direction, epsilon);
        const double error = distance(exact.xc_ry, oracle.xc_ry);
        errors.push_back(error);
        std::cout << "PBE dual/FD XC epsilon=" << epsilon << " L2_error=" << error << std::endl;
    }
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_GT(errors[i] / errors[i + 1], 3.7);
        EXPECT_LT(errors[i] / errors[i + 1], 4.3);
    }
    EXPECT_LT(errors.back(), 5e-9);
    const Response repeat = analytic(in, in.direction);
    EXPECT_DOUBLE_EQ(distance(exact.hxc_ry, repeat.hxc_ry), 0.0);

    std::vector<double> other(in.pw.nrxx);
    std::vector<double> combined(in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        other[ir] = -0.00005 + 0.00019 * std::cos(2.0 * x) - 0.00008 * std::sin(y);
        combined[ir] = 0.7 * in.direction[ir] - 0.4 * other[ir];
    }
    const Response second = analytic(in, other);
    const Response sum = analytic(in, combined);
    ModuleBase::matrix expected(exact.hxc_ry);
    for (int i = 0; i < expected.nr * expected.nc; ++i)
    {
        expected.c[i] = 0.7 * exact.hxc_ry.c[i] - 0.4 * second.hxc_ry.c[i];
    }
    const double error = distance(expected, sum.hxc_ry);
    std::cout << "PBE analytic noncollinear additivity L2_error=" << error << std::endl;
    EXPECT_LT(error, 1e-12);
    EXPECT_NEAR(sum.direction_electrons,
                0.7 * exact.direction_electrons - 0.4 * second.direction_electrons, 1e-15);
}

TEST(DensityPotentialResponse, AnalyticIncludesSpatialCoreGradientAndSignedAbsoluteDensity)
{
    Inputs in;
    const Response constant_core = analytic(in, in.direction);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double z = ModuleBase::TWO_PI * (ir % in.pw.nplane + in.pw.startz_current) / in.pw.nz;
        in.charge.rho_core[ir] += 0.00013 * std::cos(z);
    }
    expect_fixed_branches(in, in.direction, 1e-4);
    const Response spatial_core = analytic(in, in.direction);
    const Response core_oracle = evaluate(in, in.direction, 1e-4);
    EXPECT_LT(distance(spatial_core.hartree_ry, constant_core.hartree_ry), 1e-14);
    EXPECT_GT(distance(spatial_core.xc_ry, constant_core.xc_ry), 1e-6);
    const double core_error = distance(spatial_core.xc_ry, core_oracle.xc_ry);
    std::cout << "PBE spatial-core dual/FD L2_error=" << core_error << std::endl;
    EXPECT_LT(core_error, 5e-9);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        // Flip total n while keeping core fixed. This checks the derivative
        // of abs(n) separately from the SIGNED gradient/divergence graph.
        in.charge.rho[0][ir] = -in.charge.rho[0][ir] - 2.0 * in.charge.rho_core[ir];
    }
    expect_fixed_branches(in, in.direction, 1e-4);
    const Response negative = analytic(in, in.direction);
    const Response negative_oracle = evaluate(in, in.direction, 1e-4);
    const double negative_error = distance(negative.xc_ry, negative_oracle.xc_ry);
    std::cout << "PBE negative-base dual/FD L2_error=" << negative_error << std::endl;
    EXPECT_LT(negative_error, 5e-9);
}

TEST(DensityPotentialResponse, AnalyticZeroDirectionAndCollectiveScopeBoundaryFailures)
{
    Inputs in;
    const std::vector<double> zero(in.pw.nrxx, 0.0);
    const Response response = analytic(in, zero);
    EXPECT_DOUBLE_EQ(response.direction_electrons, 0.0);
    for (int ir = 0; ir < in.pw.nrxx; ++ir) { EXPECT_DOUBLE_EQ(response.hxc_ry(0, ir), 0.0); }
    EXPECT_THROW(elecstate::evaluate_pbe_hxc_response(in.charge, in.direction, in.cell, Pp::Ultrasoft, 0),
                 std::invalid_argument);
    EXPECT_THROW(elecstate::evaluate_pbe_hxc_response(in.charge, in.direction, in.cell, Pp::NormConserving, 1),
                 std::invalid_argument);
    in.charge.nspin = 2;
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
    in.charge.nspin = 1;
    double* saved_rho = in.charge.rho[0];
    if (test_rank == test_size - 1) { in.charge.rho[0] = nullptr; }
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
    EXPECT_THROW(XC_Functional::pbe_vxc_directional(in.charge, in.cell, in.direction), std::invalid_argument);
    in.charge.rho[0] = saved_rho;
    const double saved_tpiba = in.cell.tpiba;
    if (test_rank == test_size - 1) { in.cell.tpiba = -1.0; }
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
    in.cell.tpiba = saved_tpiba;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        in.charge.rho[0][ir] = 1e-6;
        in.charge.rho_core[ir] = 0.0;
    }
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
    for (int ir = 0; ir < in.pw.nrxx; ++ir) { in.charge.rho[0][ir] = 1e-10; }
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
}

TEST(DensityPotentialResponse, FiniteExtremeInputsFailCollectivelyInsteadOfMaskingNanGradients)
{
    Inputs in;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        in.charge.rho[0][ir] = 0.0008;
        in.charge.rho_core[ir] = 0.0019;
    }
    // Uniform base has inactive GGA. Without intermediate finite gates a NaN
    // direction gradient could otherwise be ignored by the cutoff branch.
    std::vector<double> huge(in.direction);
    if (test_rank == test_size - 1) { std::fill(huge.begin(), huge.end(), 1e306); }
    for (const double value : huge) { ASSERT_TRUE(std::isfinite(value)); }
    EXPECT_THROW(XC_Functional::pbe_vxc_directional(in.charge, in.cell, huge), std::invalid_argument);
    EXPECT_THROW(analytic(in, huge), std::invalid_argument);
    if (test_rank == test_size - 1)
    {
        std::fill(in.charge.rho[0], in.charge.rho[0] + in.pw.nrxx, 1e306);
    }
    EXPECT_THROW(XC_Functional::pbe_vxc_directional(in.charge, in.cell, in.direction), std::invalid_argument);
    EXPECT_THROW(analytic(in, in.direction), std::invalid_argument);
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
