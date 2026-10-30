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
using SecondResponse = elecstate::DensityPotentialSecondResponse;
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

SecondResponse second_path(const Inputs& in, const std::vector<double>& rho1, const std::vector<double>& rho2)
{
    return elecstate::evaluate_pbe_hxc_second_response(
        in.charge, rho1, rho2, in.cell, Pp::NormConserving, 0);
}

std::vector<double> independent_direction(const Inputs& in)
{
    std::vector<double> direction(in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        direction[ir] = -0.00005 + 0.00019 * std::cos(2.0 * x) - 0.00008 * std::sin(y);
    }
    return direction;
}

void fill_path_charge(const Inputs& in, const std::vector<double>& rho1,
                       const std::vector<double>& rho2, const double s, Charge& path)
{
    path.set_rhopw(in.charge.rhopw);
    path.allocate(1, false, false, 0);
    path.pgrid = in.charge.pgrid;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        path.rho[0][ir] = in.charge.rho[0][ir] + s * rho1[ir] + 0.5 * s * s * rho2[ir];
        path.rho_core[ir] = in.charge.rho_core[ir];
    }
}

Response first_at_shift(const Inputs& in, const std::vector<double>& base_direction,
                         const std::vector<double>& fixed_direction, const double s)
{
    Charge shifted;
    const std::vector<double> zero(in.pw.nrxx, 0.0);
    fill_path_charge(in, base_direction, zero, s, shifted);
    return elecstate::evaluate_pbe_hxc_response(
        shifted, fixed_direction, in.cell, Pp::NormConserving, 0);
}

ModuleBase::matrix first_jvp_second_oracle(const Inputs& in, const std::vector<double>& rho1,
                                           const std::vector<double>& rho2, const double epsilon)
{
    const Response plus = first_at_shift(in, rho1, rho1, epsilon);
    const Response minus = first_at_shift(in, rho1, rho1, -epsilon);
    const Response acceleration = analytic(in, rho2);
    ModuleBase::matrix result(1, in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        result(0, ir) = (plus.xc_ry(0, ir) - minus.xc_ry(0, ir)) / (2.0 * epsilon)
            + acceleration.xc_ry(0, ir);
    }
    return result;
}

ModuleBase::matrix production_second_oracle(const Inputs& in, const std::vector<double>& rho1,
                                            const std::vector<double>& rho2, const double epsilon)
{
    Charge plus;
    Charge minus;
    fill_path_charge(in, rho1, rho2, epsilon, plus);
    fill_path_charge(in, rho1, rho2, -epsilon, minus);
    const auto v0 = elecstate::evaluate_pbe_hxc_snapshot(in.charge, in.cell, Pp::NormConserving, 0);
    const auto vp = elecstate::evaluate_pbe_hxc_snapshot(plus, in.cell, Pp::NormConserving, 0);
    const auto vm = elecstate::evaluate_pbe_hxc_snapshot(minus, in.cell, Pp::NormConserving, 0);
    ModuleBase::matrix result(1, in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        result(0, ir) = (vp.xc_ry(0, ir) - 2.0 * v0.xc_ry(0, ir) + vm.xc_ry(0, ir))
            / (epsilon * epsilon);
    }
    return result;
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

// For a curved density path, sigma(s) is quartic. Triangle bounds on the
// ENTIRE interval avoid incorrectly reusing the linear-path vertex test.
void expect_fixed_path_branches(const Inputs& in, const std::vector<double>& rho1,
                                 const std::vector<double>& rho2, const double epsilon)
{
    std::vector<Complex> reciprocal(in.pw.npw);
    std::vector<Complex> core_reciprocal(in.pw.npw);
    std::vector<ModuleBase::Vector3<double>> g0(in.pw.nrxx);
    std::vector<ModuleBase::Vector3<double>> g1(in.pw.nrxx);
    std::vector<ModuleBase::Vector3<double>> g2(in.pw.nrxx);
    in.pw.real2recip(in.charge.rho[0], reciprocal.data());
    in.pw.real2recip(in.charge.rho_core, core_reciprocal.data());
    for (int ig = 0; ig < in.pw.npw; ++ig) { reciprocal[ig] += core_reciprocal[ig]; }
    XC_Functional::grad_rho(reciprocal.data(), g0.data(), &in.pw, in.cell.tpiba);
    in.pw.real2recip(rho1.data(), reciprocal.data());
    XC_Functional::grad_rho(reciprocal.data(), g1.data(), &in.pw, in.cell.tpiba);
    in.pw.real2recip(rho2.data(), reciprocal.data());
    XC_Functional::grad_rho(reciprocal.data(), g2.data(), &in.pw, in.cell.tpiba);
    int active = 0;
    int inactive = 0;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double n0 = std::abs(in.charge.rho[0][ir] + in.charge.rho_core[ir]);
        const double spread_n = epsilon * std::abs(rho1[ir]) + 0.5 * epsilon * epsilon * std::abs(rho2[ir]);
        const double n_min = std::max(0.0, n0 - spread_n);
        const double n_max = n0 + spread_n;
        if (n0 > 1e-10) { EXPECT_GT(n_min, 1e-10); }
        else { EXPECT_LE(n_max, 1e-10); }
        const double gnorm = std::sqrt(g0[ir].norm2());
        const double spread_g = epsilon * std::sqrt(g1[ir].norm2())
            + 0.5 * epsilon * epsilon * std::sqrt(g2[ir].norm2());
        const double lower = std::max(0.0, gnorm - spread_g);
        const double sigma_min = lower * lower;
        const double sigma_max = (gnorm + spread_g) * (gnorm + spread_g);
        if (n0 > 1e-6 && g0[ir].norm2() >= 1e-10)
        {
            ++active;
            EXPECT_GT(n_min, 1e-6);
            EXPECT_GE(sigma_min, 1e-10);
        }
        else
        {
            ++inactive;
            EXPECT_TRUE(n_max <= 1e-6 || sigma_max < 1e-10);
        }
    }
    Parallel_Reduce::reduce_pool(&active, 1);
    Parallel_Reduce::reduce_pool(&inactive, 1);
    std::cout << "PBE second-path fixed branch interval +/-" << epsilon << " active=" << active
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

TEST(DensityPotentialResponse, SecondPathUsesActualDerivativesAndLinearAcceleration)
{
    Inputs in;
    const std::vector<double> zero(in.pw.nrxx, 0.0);
    const std::vector<double> rho2 = independent_direction(in);
    const Response first = analytic(in, in.direction);
    const Response acceleration = analytic(in, rho2);
    const SecondResponse path = second_path(in, in.direction, rho2);
    const SecondResponse curvature = second_path(in, in.direction, zero);
    const SecondResponse pure_acceleration = second_path(in, zero, rho2);
    EXPECT_LT(distance(path.first.hxc_ry, first.hxc_ry), 1e-12);
    EXPECT_LT(distance(pure_acceleration.second.hxc_ry, acceleration.hxc_ry), 1e-12);
    ModuleBase::matrix difference(path.second.hxc_ry);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        difference(0, ir) -= curvature.second.hxc_ry(0, ir);
        EXPECT_DOUBLE_EQ(pure_acceleration.first.hxc_ry(0, ir), 0.0);
    }
    const double identity_error = distance(difference, acceleration.hxc_ry);
    std::cout << "PBE second-path acceleration identity L2_error=" << identity_error << std::endl;
    EXPECT_LT(identity_error, 1e-12);
    EXPECT_NEAR(path.first.direction_electrons, 0.0001 * in.cell.omega, 1e-15);
    EXPECT_NEAR(path.second.direction_electrons, -0.00005 * in.cell.omega, 1e-15);
    const double factor = ModuleBase::e2 * ModuleBase::FOUR_PI / in.cell.tpiba2;
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
        const double y = ModuleBase::TWO_PI * ((ir / in.pw.nplane) % in.pw.ny) / in.pw.ny;
        const double expected = factor * (0.00019 * std::cos(2.0 * x) / 4.0 - 0.00008 * std::sin(y));
        EXPECT_NEAR(path.second.hartree_ry(0, ir), expected, 2e-13);
        EXPECT_DOUBLE_EQ(curvature.second.hartree_ry(0, ir), 0.0);
    }
    const SecondResponse all_zero = second_path(in, zero, zero);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        EXPECT_DOUBLE_EQ(all_zero.first.hxc_ry(0, ir), 0.0);
        EXPECT_DOUBLE_EQ(all_zero.second.hxc_ry(0, ir), 0.0);
    }
}

TEST(DensityPotentialResponse, SecondPathMatchesTwoIndependentOracleScans)
{
    Inputs in;
    const std::vector<double> rho2 = independent_direction(in);
    expect_fixed_path_branches(in, in.direction, rho2, 0.1);
    const SecondResponse exact = second_path(in, in.direction, rho2);
    const double epsilons[] = {0.1, 0.05, 0.025, 0.0125};
    std::vector<double> first_errors;
    std::vector<double> production_errors;
    for (const double epsilon : epsilons)
    {
        const ModuleBase::matrix first_oracle = first_jvp_second_oracle(in, in.direction, rho2, epsilon);
        const ModuleBase::matrix production_oracle = production_second_oracle(in, in.direction, rho2, epsilon);
        const double first_error = distance(exact.second.xc_ry, first_oracle);
        const double production_error = distance(exact.second.xc_ry, production_oracle);
        first_errors.push_back(first_error);
        production_errors.push_back(production_error);
        std::cout << "PBE second-path epsilon=" << epsilon << " first-JVP oracle error=" << first_error
                  << " production-second oracle error=" << production_error << std::endl;
    }
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_GT(first_errors[i] / first_errors[i + 1], 3.5);
        EXPECT_LT(first_errors[i] / first_errors[i + 1], 4.5);
        EXPECT_GT(production_errors[i] / production_errors[i + 1], 3.5);
        EXPECT_LT(production_errors[i] / production_errors[i + 1], 4.5);
    }
    const ModuleBase::matrix fine_first = first_jvp_second_oracle(in, in.direction, rho2, 1e-4);
    const ModuleBase::matrix fine_production = production_second_oracle(in, in.direction, rho2, 0.001);
    const double first_error = distance(exact.second.xc_ry, fine_first);
    const double production_error = distance(exact.second.xc_ry, fine_production);
    std::cout << "PBE second-path fine first-JVP error=" << first_error
              << " fine production error=" << production_error << std::endl;
    EXPECT_LT(first_error, 1e-8);
    EXPECT_LT(production_error, 1e-7);
    const std::vector<double> zero(in.pw.nrxx, 0.0);
    const SecondResponse curvature = second_path(in, in.direction, zero);
    const ModuleBase::matrix curvature_first = first_jvp_second_oracle(in, in.direction, zero, 1e-4);
    const ModuleBase::matrix curvature_production = production_second_oracle(in, in.direction, zero, 0.001);
    EXPECT_LT(distance(curvature.second.xc_ry, curvature_first), 1e-8);
    EXPECT_LT(distance(curvature.second.xc_ry, curvature_production), 1e-7);
}

TEST(DensityPotentialResponse, SecondPathSpatialCoreSignedBaseAndMixedCurvature)
{
    Inputs in;
    const std::vector<double> other = independent_direction(in);
    const std::vector<double> zero(in.pw.nrxx, 0.0);
    const SecondResponse constant_core = second_path(in, in.direction, other);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        const double z = ModuleBase::TWO_PI * (ir % in.pw.nplane + in.pw.startz_current) / in.pw.nz;
        in.charge.rho_core[ir] += 0.00013 * std::cos(z);
    }
    expect_fixed_path_branches(in, in.direction, other, 0.01);
    const SecondResponse spatial_core = second_path(in, in.direction, other);
    EXPECT_LT(distance(constant_core.second.hartree_ry, spatial_core.second.hartree_ry), 1e-14);
    EXPECT_GT(distance(constant_core.second.xc_ry, spatial_core.second.xc_ry), 1e-6);
    const ModuleBase::matrix core_oracle = first_jvp_second_oracle(in, in.direction, other, 1e-4);
    EXPECT_LT(distance(spatial_core.second.xc_ry, core_oracle), 1e-8);
    const ModuleBase::matrix core_production = production_second_oracle(in, in.direction, other, 0.001);
    EXPECT_LT(distance(spatial_core.second.xc_ry, core_production), 1e-7);
    std::vector<double> sum(in.pw.nrxx);
    std::vector<double> difference(in.pw.nrxx);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        sum[ir] = in.direction[ir] + other[ir];
        difference[ir] = in.direction[ir] - other[ir];
    }
    expect_fixed_path_branches(in, sum, zero, 0.01);
    expect_fixed_path_branches(in, difference, zero, 0.01);
    const SecondResponse plus = second_path(in, sum, zero);
    const SecondResponse minus = second_path(in, difference, zero);
    ModuleBase::matrix mixed(plus.second.xc_ry);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        mixed(0, ir) = (plus.second.xc_ry(0, ir) - minus.second.xc_ry(0, ir)) / 4.0;
    }
    const Response plus_first = first_at_shift(in, in.direction, other, 1e-4);
    const Response minus_first = first_at_shift(in, in.direction, other, -1e-4);
    ModuleBase::matrix mixed_oracle(mixed);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        mixed_oracle(0, ir) = (plus_first.xc_ry(0, ir) - minus_first.xc_ry(0, ir)) / 2e-4;
    }
    const double mixed_error = distance(mixed, mixed_oracle);
    std::cout << "PBE mixed-curvature oracle L2_error=" << mixed_error << std::endl;
    EXPECT_LT(mixed_error, 1e-8);
    for (int ir = 0; ir < in.pw.nrxx; ++ir)
    {
        in.charge.rho[0][ir] = -in.charge.rho[0][ir] - 2.0 * in.charge.rho_core[ir];
    }
    expect_fixed_path_branches(in, in.direction, other, 0.01);
    const SecondResponse negative = second_path(in, in.direction, other);
    const ModuleBase::matrix negative_oracle = first_jvp_second_oracle(in, in.direction, other, 1e-4);
    const double negative_error = distance(negative.second.xc_ry, negative_oracle);
    std::cout << "PBE negative-base second-path oracle L2_error=" << negative_error << std::endl;
    EXPECT_LT(negative_error, 1e-8);
    const ModuleBase::matrix negative_production = production_second_oracle(in, in.direction, other, 0.001);
    EXPECT_LT(distance(negative.second.xc_ry, negative_production), 1e-7);
}

TEST(DensityPotentialResponse, SecondPathOwnedNoninterferenceAndCollectiveFailures)
{
    SecondResponse owned;
    {
        Inputs in;
        const InputCopy before(in);
        const std::vector<double> rho2 = independent_direction(in);
        const auto ids = XC_Functional::get_func_id();
        const auto parameters = XC_Functional::get_runtime_parameters();
        const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
        const double hse_omega = XC_Functional::get_hse_omega();
        const double saved_energy = elecstate::H_Hartree_pw::hartree_energy;
        elecstate::H_Hartree_pw::hartree_energy = 456.789;
        owned = second_path(in, in.direction, rho2);
        const SecondResponse repeat = second_path(in, in.direction, rho2);
        EXPECT_DOUBLE_EQ(distance(owned.first.hxc_ry, repeat.first.hxc_ry), 0.0);
        EXPECT_DOUBLE_EQ(distance(owned.second.hxc_ry, repeat.second.hxc_ry), 0.0);
        EXPECT_NE(owned.first.hxc_ry.c, owned.second.hxc_ry.c);
        EXPECT_DOUBLE_EQ(elecstate::H_Hartree_pw::hartree_energy, 456.789);
        elecstate::H_Hartree_pw::hartree_energy = saved_energy;
        EXPECT_EQ(XC_Functional::get_func_id(), ids);
        EXPECT_TRUE(XC_Functional::is_builtin_pbe());
        EXPECT_DOUBLE_EQ(XC_Functional::get_hybrid_alpha(), hybrid_alpha);
        EXPECT_DOUBLE_EQ(XC_Functional::get_hse_omega(), hse_omega);
        EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_temperature, parameters.xc_temperature);
        EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_fock_alpha, parameters.exx_fock_alpha);
        EXPECT_EQ(XC_Functional::get_runtime_parameters().exx_erfc_alpha, parameters.exx_erfc_alpha);
        EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_exch_ext, parameters.xc_exch_ext);
        EXPECT_EQ(XC_Functional::get_runtime_parameters().xc_corr_ext, parameters.xc_corr_ext);
        before.expect_unchanged(in);
        std::vector<double> bad(rho2);
        if (test_rank == test_size - 1) { bad[0] = std::numeric_limits<double>::quiet_NaN(); }
        EXPECT_THROW(second_path(in, in.direction, bad), std::invalid_argument);
        EXPECT_THROW(XC_Functional::pbe_vxc_path_second(in.charge, in.cell, in.direction, bad), std::invalid_argument);
        bad = rho2;
        if (test_rank == test_size - 1) { bad.push_back(0.0); }
        EXPECT_THROW(second_path(in, in.direction, bad), std::invalid_argument);
        EXPECT_THROW(XC_Functional::pbe_vxc_path_second(in.charge, in.cell, in.direction, bad), std::invalid_argument);
        bad = rho2;
        if (test_rank == test_size - 1) { std::fill(bad.begin(), bad.end(), 1e306); }
        EXPECT_THROW(second_path(in, in.direction, bad), std::invalid_argument);
        EXPECT_THROW(XC_Functional::pbe_vxc_path_second(in.charge, in.cell, in.direction, bad), std::invalid_argument);
        EXPECT_THROW(elecstate::evaluate_pbe_hxc_second_response(
                         in.charge, in.direction, rho2, in.cell, Pp::Ultrasoft, 0), std::invalid_argument);
        EXPECT_THROW(elecstate::evaluate_pbe_hxc_second_response(
                         in.charge, in.direction, rho2, in.cell, Pp::NormConserving, 1), std::invalid_argument);
        // Finite first-direction FFTs, but sigma2=2|g1|^2 overflows.
        std::vector<double> huge(in.pw.nrxx);
        for (int ir = 0; ir < in.pw.nrxx; ++ir)
        {
            const double x = ModuleBase::TWO_PI * (ir / (in.pw.ny * in.pw.nplane)) / in.pw.nx;
            huge[ir] = 1e155 * std::sin(x);
        }
        EXPECT_THROW(second_path(in, huge, rho2), std::invalid_argument);
        for (int ir = 0; ir < in.pw.nrxx; ++ir)
        {
            in.charge.rho[0][ir] = 1e-6;
            in.charge.rho_core[ir] = 0.0;
        }
        EXPECT_THROW(second_path(in, in.direction, rho2), std::invalid_argument);
    }
    EXPECT_TRUE(std::isfinite(owned.first.hxc_ry(0, 0)));
    EXPECT_TRUE(std::isfinite(owned.second.hxc_ry(0, 0)));
    ModuleBase::matrix copy(owned.second.hxc_ry);
    EXPECT_NE(copy.c, owned.second.hxc_ry.c);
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
