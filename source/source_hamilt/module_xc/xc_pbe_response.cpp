#include "xc_functional.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace
{
// A single real directional derivative of the potential, not a numerical
// finite difference and not a second-order density-response object.
struct Dual
{
    double value;
    double tangent;
    Dual(const double value_in, const double tangent_in = 0.0)
        : value(value_in), tangent(tangent_in) {}
};
Dual operator+(const Dual a, const Dual b) { return Dual(a.value + b.value, a.tangent + b.tangent); }
Dual operator-(const Dual a, const Dual b) { return Dual(a.value - b.value, a.tangent - b.tangent); }
Dual operator-(const Dual a) { return Dual(-a.value, -a.tangent); }
Dual operator*(const Dual a, const Dual b)
{
    return Dual(a.value * b.value, a.tangent * b.value + a.value * b.tangent);
}
Dual operator/(const Dual a, const Dual b)
{
    return Dual(a.value / b.value, (a.tangent * b.value - a.value * b.tangent) / (b.value * b.value));
}
Dual pow(const Dual a, const double exponent)
{
    return Dual(std::pow(a.value, exponent), exponent * std::pow(a.value, exponent - 1.0) * a.tangent);
}
Dual sqrt(const Dual a)
{
    const double root = std::sqrt(a.value);
    return Dual(root, 0.5 * a.tangent / root);
}
Dual exp(const Dual a)
{
    const double exponential = std::exp(a.value);
    return Dual(exponential, exponential * a.tangent);
}
Dual log(const Dual a) { return Dual(std::log(a.value), a.tangent / a.value); }

// Actual derivatives, with no factorial absorbed into second. The independent
// first-order Dual above remains the implementation of the inexpensive JVP.
struct Jet2
{
    double value;
    double first;
    double second;
    Jet2(const double value_in, const double first_in = 0.0, const double second_in = 0.0)
        : value(value_in), first(first_in), second(second_in) {}
};
Jet2 operator+(const Jet2 a, const Jet2 b)
{
    return Jet2(a.value + b.value, a.first + b.first, a.second + b.second);
}
Jet2 operator-(const Jet2 a, const Jet2 b)
{
    return Jet2(a.value - b.value, a.first - b.first, a.second - b.second);
}
Jet2 operator-(const Jet2 a) { return Jet2(-a.value, -a.first, -a.second); }
Jet2 operator*(const Jet2 a, const Jet2 b)
{
    return Jet2(a.value * b.value, a.first * b.value + a.value * b.first,
                a.second * b.value + 2.0 * a.first * b.first + a.value * b.second);
}
Jet2 operator/(const Jet2 a, const Jet2 b)
{
    const double value = a.value / b.value;
    const double first = (a.first * b.value - a.value * b.first) / (b.value * b.value);
    const double second = (a.second - 2.0 * first * b.first - value * b.second) / b.value;
    return Jet2(value, first, second);
}
Jet2 pow(const Jet2 a, const double exponent)
{
    const double derivative = exponent * std::pow(a.value, exponent - 1.0);
    const double curvature = exponent * (exponent - 1.0) * std::pow(a.value, exponent - 2.0);
    return Jet2(std::pow(a.value, exponent), derivative * a.first,
                derivative * a.second + curvature * a.first * a.first);
}
Jet2 sqrt(const Jet2 a)
{
    const double root = std::sqrt(a.value);
    return Jet2(root, 0.5 * a.first / root,
                0.5 * a.second / root - a.first * a.first / (4.0 * a.value * root));
}
Jet2 exp(const Jet2 a)
{
    const double exponential = std::exp(a.value);
    return Jet2(exponential, exponential * a.first,
                exponential * (a.second + a.first * a.first));
}
Jet2 log(const Jet2 a)
{
    return Jet2(std::log(a.value), a.first / a.value,
                a.second / a.value - a.first * a.first / (a.value * a.value));
}

// The expressions/constants below mirror the production Slater/PW(iflag=0),
// PBEx(iflag=0) and PBEc(iflag=0) POTENTIAL routines. In particular PW's rounded
// a=0.031091 is intentionally not replaced by a Libxc parameterization.
template <typename Scalar>
void pw0(const Scalar rs, Scalar& ec, Scalar& vc)
{
    const double a = 0.0310910;
    const double b1 = 7.59570;
    const double b2 = 3.58760;
    const double b3 = 1.63820;
    const double b4 = 0.492940;
    const double a1 = 0.213700;
    const Scalar rs12 = sqrt(rs);
    const Scalar rs32 = rs * rs12;
    const Scalar rs2 = rs * rs;
    const Scalar om = 2.0 * a * (b1 * rs12 + b2 * rs + b3 * rs32 + b4 * rs2);
    const Scalar dom = 2.0 * a * (0.50 * b1 * rs12 + b2 * rs + 1.50 * b3 * rs32 + 2.0 * b4 * rs2);
    const Scalar olog = log(1.0 + 1.0 / om);
    ec = -2.0 * a * (1.0 + a1 * rs) * olog;
    vc = -2.0 * a * (1.0 + 2.0 / 3.0 * a1 * rs) * olog
         - 2.0 / 3.0 * a * (1.0 + a1 * rs) * dom / (om * (om + 1.0));
}

template <typename Scalar>
Scalar lda_potential(const Scalar density)
{
    const double third = 1.0 / 3.0;
    const double pi34 = 0.6203504908994;
    const Scalar rs = pi34 / pow(density, third);
    const double slater_f = -0.687247939924714;
    const double alpha = 2.0 / 3.0;
    const Scalar vx = 4.0 / 3.0 * slater_f * alpha / rs;
    Scalar ec(0.0);
    Scalar vc(0.0);
    pw0(rs, ec, vc);
    return vx + vc;
}

template <typename Scalar>
void pbex0(const Scalar density, const Scalar sigma, Scalar& v1, Scalar& v2)
{
    const double third = 1.0 / 3.0;
    const double c1 = 0.750 / ModuleBase::PI;
    const double c2 = 3.0936677262801360;
    const double c5 = 4.0 * third;
    const double k = 0.8040;
    const double mu = 0.2195149727645171;
    const Scalar agrho = sqrt(sigma);
    const Scalar kf = c2 * pow(density, third);
    const Scalar dsg = 0.50 / kf;
    const Scalar s1 = agrho * dsg / density;
    const Scalar s2 = s1 * s1;
    const Scalar ds = -c5 * s1;
    const Scalar f1 = s2 * mu / k;
    const Scalar f2 = 1.0 + f1;
    const Scalar f3 = k / f2;
    const Scalar fx = k - f3;
    const Scalar exunif = -c1 * kf;
    const Scalar sx = exunif * fx;
    const Scalar dxunif = exunif * third;
    const Scalar dfx1 = f2 * f2;
    const Scalar dfx = 2.0 * mu * s1 / dfx1;
    v1 = sx + dxunif * fx + exunif * dfx * ds;
    v2 = exunif * dfx * dsg / agrho;
}

template <typename Scalar>
void pbec0(const Scalar density, const Scalar sigma, Scalar& v1, Scalar& v2)
{
    const double ga = 0.0310906908696548950;
    const double be = 0.06672455060314922;
    const double third = 1.0 / 3.0;
    const double pi34 = 0.62035049089940;
    const double xkf = 1.9191582926775130;
    const double xks = 1.1283791670955130;
    const Scalar rs = pi34 / pow(density, third);
    Scalar ec(0.0);
    Scalar vc(0.0);
    pw0(rs, ec, vc);
    const Scalar kf = xkf / rs;
    const Scalar ks = xks * sqrt(kf);
    const Scalar t = sqrt(sigma) / (2.0 * ks * density);
    const Scalar expe = exp(-ec / ga);
    const Scalar af = be / ga * (1.0 / (expe - 1.0));
    const Scalar bf = expe * (vc - ec);
    const Scalar y = af * t * t;
    const Scalar xy = (1.0 + y) / (1.0 + y + y * y);
    const Scalar x = 1.0 + y + y * y;
    const Scalar qy = y * y * (2.0 + y) / (x * x);
    const Scalar s1 = 1.0 + be / ga * t * t * xy;
    const Scalar h0 = ga * log(s1);
    const Scalar dh0 = be * t * t / s1 * (-7.0 / 3.0 * xy - qy * (af * bf / be - 7.0 / 3.0));
    const Scalar ddh0 = be / (2.0 * ks * ks * density) * (xy - qy) / s1;
    v1 = h0 + dh0;
    v2 = ddh0;
}

void require_pool(const bool ok, const char* message)
{
    int invalid = ok ? 0 : 1;
    Parallel_Reduce::reduce_pool(&invalid, 1);
    if (invalid != 0) { throw std::invalid_argument(message); }
}

bool finite_vector(const ModuleBase::Vector3<double>& vector)
{
    return std::isfinite(vector.x) && std::isfinite(vector.y) && std::isfinite(vector.z);
}

bool finite_reciprocal(const std::vector<std::complex<double>>& values)
{
    for (const auto& value : values)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { return false; }
    }
    return true;
}
}

bool XC_Functional::is_builtin_pbe()
{
    return !use_libxc && func_type == 2 && !ked_flag && !need_laplacian
        && func_id.size() == 2 && func_id[0] == XC_GGA_X_PBE && func_id[1] == XC_GGA_C_PBE;
}

ModuleBase::matrix XC_Functional::pbe_vxc_directional(
    const Charge& base, const UnitCell& cell, const std::vector<double>& delta_rho)
{
    bool valid = is_builtin_pbe() && base.nspin == 1 && !base.meta_gga
        && base.get_allocate_rho() && base.nrxx > 0 && base.rhopw != nullptr
        && base.rho != nullptr && base.rho_core != nullptr
        && delta_rho.size() == static_cast<std::size_t>(base.nrxx);
    if (valid)
    {
        valid = base.rho[0] != nullptr && base.rhopw->get_device() == "cpu"
            && base.rhopw->get_precision() == "double" && !base.rhopw->gamma_only
            && base.rhopw->nrxx == base.nrxx && base.rhopw->nxyz == base.nxyz
            && base.rhopw->npw == base.ngmc && base.rhopw->npw > 0
            && base.rhopw->nmaxgr >= base.nrxx && base.rhopw->nmaxgr >= base.ngmc
            && base.rhopw->gcar != nullptr && std::isfinite(cell.tpiba) && cell.tpiba > 0.0
            && std::isfinite(base.rhopw->tpiba)
            && std::abs(cell.tpiba - base.rhopw->tpiba) <= 1e-12 * std::max(1.0, cell.tpiba);
    }
    if (valid)
    {
        for (int ir = 0; ir < base.nrxx; ++ir)
        {
            valid = valid && std::isfinite(base.rho[0][ir]) && std::isfinite(base.rho_core[ir])
                && std::isfinite(base.rho[0][ir] + base.rho_core[ir]) && std::isfinite(delta_rho[ir]);
        }
    }
    require_pool(valid, "Invalid builtin-PBE XC directional input on a pool rank");

    std::vector<double> density(base.nrxx);
    for (int ir = 0; ir < base.nrxx; ++ir) { density[ir] = base.rho[0][ir] + base.rho_core[ir]; }
    std::vector<std::complex<double>> reciprocal(base.rhopw->npw);
    std::vector<std::complex<double>> core_reciprocal(base.rhopw->npw);
    std::vector<ModuleBase::Vector3<double>> gradient(base.nrxx);
    std::vector<ModuleBase::Vector3<double>> delta_gradient(base.nrxx);
    // Match gradcorr_prepare_rho's operation order as well as its mathematical
    // grid operator: separate rho/core FFTs, then sum reciprocal buffers.
    base.rhopw->real2recip(base.rho[0], reciprocal.data());
    base.rhopw->real2recip(base.rho_core, core_reciprocal.data());
    for (int ig = 0; ig < base.rhopw->npw; ++ig) { reciprocal[ig] += core_reciprocal[ig]; }
    const bool base_reciprocal_finite = finite_reciprocal(reciprocal);
    require_pool(base_reciprocal_finite, "Nonfinite builtin-PBE base reciprocal density");
    grad_rho(reciprocal.data(), gradient.data(), base.rhopw, cell.tpiba);
    base.rhopw->real2recip(delta_rho.data(), reciprocal.data());
    const bool direction_reciprocal_finite = finite_reciprocal(reciprocal);
    require_pool(direction_reciprocal_finite, "Nonfinite builtin-PBE reciprocal direction");
    grad_rho(reciprocal.data(), delta_gradient.data(), base.rhopw, cell.tpiba);

    bool smooth = true;
    bool gradients_finite = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        const double absolute = std::abs(density[ir]);
        const double sigma = gradient[ir].norm2();
        const double delta_sigma = 2.0 * (gradient[ir] * delta_gradient[ir]);
        gradients_finite = gradients_finite && finite_vector(gradient[ir])
            && finite_vector(delta_gradient[ir]) && std::isfinite(sigma) && std::isfinite(delta_sigma);
        smooth = smooth && absolute != 1e-10 && absolute != 1e-6
            && !(absolute > 1e-6 && sigma == 1e-10);
    }
    require_pool(gradients_finite, "Nonfinite builtin-PBE density gradient or sigma direction");
    require_pool(smooth, "Builtin-PBE directional response does not support an exact cutoff boundary");

    ModuleBase::matrix response(1, base.nrxx);
    std::vector<ModuleBase::Vector3<double>> delta_h(base.nrxx);
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        const double absolute = std::abs(density[ir]);
        const double sign = density[ir] < 0.0 ? -1.0 : 1.0;
        const Dual n(absolute, sign * delta_rho[ir]);
        if (absolute > 1e-10) { response(0, ir) = ModuleBase::e2 * lda_potential(n).tangent; }
        const double sigma_value = gradient[ir].norm2();
        if (absolute > 1e-6 && sigma_value >= 1e-10)
        {
            const double delta_sigma = 2.0 * (gradient[ir] * delta_gradient[ir]);
            const Dual sigma(sigma_value, delta_sigma);
            Dual v1x(0.0);
            Dual v2x(0.0);
            Dual v1c(0.0);
            Dual v2c(0.0);
            pbex0(n, sigma, v1x, v2x);
            pbec0(n, sigma, v1c, v2c);
            const Dual v1 = v1x + v1c;
            const Dual v2 = v2x + v2c;
            response(0, ir) += ModuleBase::e2 * v1.tangent;
            delta_h[ir] = ModuleBase::e2
                * (v2.tangent * gradient[ir] + v2.value * delta_gradient[ir]);
        }
    }
    bool flux_finite = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        flux_finite = flux_finite && std::isfinite(response(0, ir)) && finite_vector(delta_h[ir]);
    }
    require_pool(flux_finite, "Nonfinite builtin-PBE local potential or flux direction");
    std::vector<double> divergence(base.nrxx);
    grad_dot(delta_h.data(), divergence.data(), base.rhopw, cell.tpiba);
    bool finite = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        response(0, ir) -= divergence[ir];
        finite = finite && std::isfinite(response(0, ir));
    }
    require_pool(finite, "Nonfinite builtin-PBE XC directional output on a pool rank");
    return response;
}

std::pair<ModuleBase::matrix, ModuleBase::matrix> XC_Functional::pbe_vxc_path_second(
    const Charge& base, const UnitCell& cell,
    const std::vector<double>& rho1, const std::vector<double>& rho2)
{
    bool valid = is_builtin_pbe() && base.nspin == 1 && !base.meta_gga
        && base.get_allocate_rho() && base.nrxx > 0 && base.rhopw != nullptr
        && base.rho != nullptr && base.rho_core != nullptr
        && rho1.size() == static_cast<std::size_t>(base.nrxx)
        && rho2.size() == static_cast<std::size_t>(base.nrxx);
    if (valid)
    {
        valid = base.rho[0] != nullptr && base.rhopw->get_device() == "cpu"
            && base.rhopw->get_precision() == "double" && !base.rhopw->gamma_only
            && base.rhopw->nrxx == base.nrxx && base.rhopw->nxyz == base.nxyz
            && base.rhopw->npw == base.ngmc && base.rhopw->npw > 0
            && base.rhopw->nmaxgr >= base.nrxx && base.rhopw->nmaxgr >= base.ngmc
            && base.rhopw->gcar != nullptr && std::isfinite(cell.tpiba) && cell.tpiba > 0.0
            && std::isfinite(base.rhopw->tpiba)
            && std::abs(cell.tpiba - base.rhopw->tpiba) <= 1e-12 * std::max(1.0, cell.tpiba);
    }
    if (valid)
    {
        for (int ir = 0; ir < base.nrxx; ++ir)
        {
            valid = valid && std::isfinite(base.rho[0][ir]) && std::isfinite(base.rho_core[ir])
                && std::isfinite(base.rho[0][ir] + base.rho_core[ir])
                && std::isfinite(rho1[ir]) && std::isfinite(rho2[ir]);
        }
    }
    require_pool(valid, "Invalid builtin-PBE second-path input on a pool rank");
    std::vector<std::complex<double>> reciprocal(base.rhopw->npw);
    std::vector<std::complex<double>> core_reciprocal(base.rhopw->npw);
    std::vector<ModuleBase::Vector3<double>> g0(base.nrxx);
    std::vector<ModuleBase::Vector3<double>> g1(base.nrxx);
    std::vector<ModuleBase::Vector3<double>> g2(base.nrxx);
    base.rhopw->real2recip(base.rho[0], reciprocal.data());
    base.rhopw->real2recip(base.rho_core, core_reciprocal.data());
    for (int ig = 0; ig < base.rhopw->npw; ++ig) { reciprocal[ig] += core_reciprocal[ig]; }
    const bool finite_base = finite_reciprocal(reciprocal);
    require_pool(finite_base, "Nonfinite builtin-PBE second-path base reciprocal density");
    grad_rho(reciprocal.data(), g0.data(), base.rhopw, cell.tpiba);
    base.rhopw->real2recip(rho1.data(), reciprocal.data());
    const bool finite_first = finite_reciprocal(reciprocal);
    require_pool(finite_first, "Nonfinite builtin-PBE first reciprocal path direction");
    grad_rho(reciprocal.data(), g1.data(), base.rhopw, cell.tpiba);
    base.rhopw->real2recip(rho2.data(), reciprocal.data());
    const bool finite_second = finite_reciprocal(reciprocal);
    require_pool(finite_second, "Nonfinite builtin-PBE second reciprocal path direction");
    grad_rho(reciprocal.data(), g2.data(), base.rhopw, cell.tpiba);
    bool finite_gradients = true;
    bool smooth = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        const double absolute = std::abs(base.rho[0][ir] + base.rho_core[ir]);
        const double sigma0 = g0[ir].norm2();
        const double sigma1 = 2.0 * (g0[ir] * g1[ir]);
        const double sigma2 = 2.0 * (g1[ir].norm2() + g0[ir] * g2[ir]);
        finite_gradients = finite_gradients && finite_vector(g0[ir]) && finite_vector(g1[ir])
            && finite_vector(g2[ir]) && std::isfinite(sigma0) && std::isfinite(sigma1) && std::isfinite(sigma2);
        smooth = smooth && absolute != 1e-10 && absolute != 1e-6
            && !(absolute > 1e-6 && sigma0 == 1e-10);
    }
    require_pool(finite_gradients, "Nonfinite builtin-PBE second-path gradients or sigma jet");
    require_pool(smooth, "Builtin-PBE second path does not support an exact cutoff boundary");
    ModuleBase::matrix first(1, base.nrxx);
    ModuleBase::matrix second(1, base.nrxx);
    std::vector<ModuleBase::Vector3<double>> flux1(base.nrxx);
    std::vector<ModuleBase::Vector3<double>> flux2(base.nrxx);
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        const double density = base.rho[0][ir] + base.rho_core[ir];
        const double absolute = std::abs(density);
        const double sign = density < 0.0 ? -1.0 : 1.0;
        const Jet2 n(absolute, sign * rho1[ir], sign * rho2[ir]);
        if (absolute > 1e-10)
        {
            const Jet2 local = lda_potential(n);
            first(0, ir) = ModuleBase::e2 * local.first;
            second(0, ir) = ModuleBase::e2 * local.second;
        }
        const double sigma0 = g0[ir].norm2();
        if (absolute > 1e-6 && sigma0 >= 1e-10)
        {
            const double sigma1 = 2.0 * (g0[ir] * g1[ir]);
            const double sigma2 = 2.0 * (g1[ir].norm2() + g0[ir] * g2[ir]);
            const Jet2 sigma(sigma0, sigma1, sigma2);
            Jet2 v1x(0.0);
            Jet2 v2x(0.0);
            Jet2 v1c(0.0);
            Jet2 v2c(0.0);
            pbex0(n, sigma, v1x, v2x);
            pbec0(n, sigma, v1c, v2c);
            const Jet2 v1 = v1x + v1c;
            const Jet2 v2 = v2x + v2c;
            first(0, ir) += ModuleBase::e2 * v1.first;
            second(0, ir) += ModuleBase::e2 * v1.second;
            flux1[ir] = ModuleBase::e2 * (v2.first * g0[ir] + v2.value * g1[ir]);
            flux2[ir] = ModuleBase::e2
                * (v2.second * g0[ir] + 2.0 * v2.first * g1[ir] + v2.value * g2[ir]);
        }
    }
    bool finite_flux = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        finite_flux = finite_flux && std::isfinite(first(0, ir)) && std::isfinite(second(0, ir))
            && finite_vector(flux1[ir]) && finite_vector(flux2[ir]);
    }
    require_pool(finite_flux, "Nonfinite builtin-PBE first/second local potential or flux");
    std::vector<double> divergence1(base.nrxx);
    std::vector<double> divergence2(base.nrxx);
    grad_dot(flux1.data(), divergence1.data(), base.rhopw, cell.tpiba);
    grad_dot(flux2.data(), divergence2.data(), base.rhopw, cell.tpiba);
    bool finite_output = true;
    for (int ir = 0; ir < base.nrxx; ++ir)
    {
        first(0, ir) -= divergence1[ir];
        second(0, ir) -= divergence2[ir];
        finite_output = finite_output && std::isfinite(first(0, ir)) && std::isfinite(second(0, ir));
    }
    require_pool(finite_output, "Nonfinite builtin-PBE first/second XC path output");
    return std::make_pair(std::move(first), std::move(second));
}
