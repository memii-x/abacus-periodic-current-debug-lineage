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

// The expressions/constants below mirror the production Slater/PW(iflag=0),
// PBEx(iflag=0) and PBEc(iflag=0) POTENTIAL routines. In particular PW's rounded
// a=0.031091 is intentionally not replaced by a Libxc parameterization.
void pw0(const Dual rs, Dual& ec, Dual& vc)
{
    const double a = 0.0310910;
    const double b1 = 7.59570;
    const double b2 = 3.58760;
    const double b3 = 1.63820;
    const double b4 = 0.492940;
    const double a1 = 0.213700;
    const Dual rs12 = sqrt(rs);
    const Dual rs32 = rs * rs12;
    const Dual rs2 = rs * rs;
    const Dual om = 2.0 * a * (b1 * rs12 + b2 * rs + b3 * rs32 + b4 * rs2);
    const Dual dom = 2.0 * a * (0.50 * b1 * rs12 + b2 * rs + 1.50 * b3 * rs32 + 2.0 * b4 * rs2);
    const Dual olog = log(1.0 + 1.0 / om);
    ec = -2.0 * a * (1.0 + a1 * rs) * olog;
    vc = -2.0 * a * (1.0 + 2.0 / 3.0 * a1 * rs) * olog
         - 2.0 / 3.0 * a * (1.0 + a1 * rs) * dom / (om * (om + 1.0));
}

Dual lda_potential(const Dual density)
{
    const double third = 1.0 / 3.0;
    const double pi34 = 0.6203504908994;
    const Dual rs = pi34 / pow(density, third);
    const double slater_f = -0.687247939924714;
    const double alpha = 2.0 / 3.0;
    const Dual vx = 4.0 / 3.0 * slater_f * alpha / rs;
    Dual ec(0.0);
    Dual vc(0.0);
    pw0(rs, ec, vc);
    return vx + vc;
}

void pbex0(const Dual density, const Dual sigma, Dual& v1, Dual& v2)
{
    const double third = 1.0 / 3.0;
    const double c1 = 0.750 / ModuleBase::PI;
    const double c2 = 3.0936677262801360;
    const double c5 = 4.0 * third;
    const double k = 0.8040;
    const double mu = 0.2195149727645171;
    const Dual agrho = sqrt(sigma);
    const Dual kf = c2 * pow(density, third);
    const Dual dsg = 0.50 / kf;
    const Dual s1 = agrho * dsg / density;
    const Dual s2 = s1 * s1;
    const Dual ds = -c5 * s1;
    const Dual f1 = s2 * mu / k;
    const Dual f2 = 1.0 + f1;
    const Dual f3 = k / f2;
    const Dual fx = k - f3;
    const Dual exunif = -c1 * kf;
    const Dual sx = exunif * fx;
    const Dual dxunif = exunif * third;
    const Dual dfx1 = f2 * f2;
    const Dual dfx = 2.0 * mu * s1 / dfx1;
    v1 = sx + dxunif * fx + exunif * dfx * ds;
    v2 = exunif * dfx * dsg / agrho;
}

void pbec0(const Dual density, const Dual sigma, Dual& v1, Dual& v2)
{
    const double ga = 0.0310906908696548950;
    const double be = 0.06672455060314922;
    const double third = 1.0 / 3.0;
    const double pi34 = 0.62035049089940;
    const double xkf = 1.9191582926775130;
    const double xks = 1.1283791670955130;
    const Dual rs = pi34 / pow(density, third);
    Dual ec(0.0);
    Dual vc(0.0);
    pw0(rs, ec, vc);
    const Dual kf = xkf / rs;
    const Dual ks = xks * sqrt(kf);
    const Dual t = sqrt(sigma) / (2.0 * ks * density);
    const Dual expe = exp(-ec / ga);
    const Dual af = be / ga * (1.0 / (expe - 1.0));
    const Dual bf = expe * (vc - ec);
    const Dual y = af * t * t;
    const Dual xy = (1.0 + y) / (1.0 + y + y * y);
    const Dual x = 1.0 + y + y * y;
    const Dual qy = y * y * (2.0 + y) / (x * x);
    const Dual s1 = 1.0 + be / ga * t * t * xy;
    const Dual h0 = ga * log(s1);
    const Dual dh0 = be * t * t / s1 * (-7.0 / 3.0 * xy - qy * (af * bf / be - 7.0 / 3.0));
    const Dual ddh0 = be / (2.0 * ks * ks * density) * (xy - qy) / s1;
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
