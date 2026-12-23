#include "xc_functional_ncgga_sf.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_estate/module_charge/charge.h"
#include "xc_functional.h"
#include "xc_ncgga_radial.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace ModuleXC
{
namespace NCGGA_SF_Builtin
{

namespace
{
// Keep FFTs, pool reductions and the summation order outside the worker
// team. Unsupported built-in functionals can throw from their wrappers
// and must use the ordinary serial loop.
template <class Function>
void for_points(int count, bool threaded, const Function& evaluate)
{
#ifdef _OPENMP
    if (threaded)
    {
#pragma omp parallel for schedule(static)
        for (int ir = 0; ir < count; ++ir)
        {
            evaluate(ir);
        }
        return;
    }
#endif
    for (int ir = 0; ir < count; ++ir)
    {
        evaluate(ir);
    }
}

bool is_threadsafe_lda_id(const int id)
{
    return id == XC_LDA_X || id == XC_LDA_C_PZ || id == XC_LDA_C_PW
        || id == XC_GGA_X_PBE || id == XC_GGA_X_PBE_R || id == XC_GGA_X_PBE_SOL
        || id == XC_GGA_X_WC || id == XC_GGA_X_B88 || id == XC_GGA_X_PW91
        || id == XC_GGA_C_PBE || id == XC_GGA_C_PBE_SOL || id == XC_GGA_C_P86
        || id == XC_HYB_GGA_XC_PBEH;
}

bool is_threadsafe_gga_exchange_id(const int id)
{
    return id == XC_GGA_X_PBE || id == XC_GGA_X_PBE_R || id == XC_GGA_X_PBE_SOL
        || id == XC_GGA_X_B88 || id == XC_HYB_GGA_XC_PBEH;
}

bool is_threadsafe_gga_correlation_id(const int id)
{
    return id == XC_GGA_C_PBE || id == XC_GGA_C_PBE_SOL || id == XC_GGA_C_P86;
}

bool is_threadsafe_builtin(const std::vector<int>& ids, const bool is_gga)
{
    if (ids.empty())
    {
        return false;
    }
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        if (!is_threadsafe_lda_id(ids[i]))
        {
            return false;
        }
    }
    if (!is_gga)
    {
        return true;
    }
    if (ids.size() == 1)
    {
        return ids[0] == XC_HYB_GGA_XC_PBEH || is_threadsafe_gga_exchange_id(ids[0])
            || is_threadsafe_gga_correlation_id(ids[0]);
    }
    if (ids.size() == 2)
    {
        if (ids[0] == XC_HYB_GGA_XC_PBEH)
        {
            return true;
        }
        return is_threadsafe_gga_exchange_id(ids[0]) && is_threadsafe_gga_correlation_id(ids[1]);
    }
    return false;
}

void paired_grad_rho_combined(const std::complex<double>* rhog_pair,
                              const ModulePW::PW_Basis* rhopw,
                              const double tpiba,
                              std::vector<std::complex<double>>& fft_buf,
                              ModuleBase::Vector3<double>* gdr_a,
                              ModuleBase::Vector3<double>* gdr_b)
{
    const int npw = rhopw->npw;
    const int nrxx = rhopw->nrxx;
    for (int axis = 0; axis < 3; ++axis)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int ig = 0; ig < npw; ++ig)
        {
            fft_buf[ig] = ModuleBase::IMAG_UNIT * rhog_pair[ig] * rhopw->gcar[ig][axis];
        }
        rhopw->recip2real(fft_buf.data(), fft_buf.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            gdr_a[ir][axis] = fft_buf[ir].real() * tpiba;
            gdr_b[ir][axis] = fft_buf[ir].imag() * tpiba;
        }
    }
}

void paired_real2recip(const double* real_a,
                       const double* real_b,
                       const std::complex<double>* add_real_g,
                       const ModulePW::PW_Basis* rhopw,
                       std::vector<std::complex<double>>& fft_buf,
                       std::vector<std::complex<double>>& out_g)
{
    const int nrxx = rhopw->nrxx;
    const int npw = rhopw->npw;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
    for (int ir = 0; ir < nrxx; ++ir)
    {
        fft_buf[ir] = std::complex<double>(real_a[ir], real_b[ir]);
    }
    rhopw->real2recip(fft_buf.data(), out_g.data());
    if (add_real_g != nullptr)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
        for (int ig = 0; ig < npw; ++ig)
        {
            out_g[ig] += add_real_g[ig];
        }
    }
}
} // namespace

std::tuple<double, double, ModuleBase::matrix> v_xc_ncgga_sf_builtin(const int& nrxx,
                                                                     const double& omega,
                                                                     const double tpiba,
                                                                     const Charge* const chr)
{
    ModuleBase::TITLE("XC_Functional", "v_xc_ncgga_sf_builtin");
    ModuleBase::timer::start("XC_Functional", "v_xc_ncgga_sf_builtin");

    // Regularized projected local-collinear energy: rho_s = N_s(n + rho_core, m),
    // g_s = sum_A J_sA G_h x_A. Reverse the same discrete graph, including
    // both -D_h(sum_s J_sA h_s) and the local Hessian response of N_s.
    ModulePW::PW_Basis* rhopw = chr->rhopw;
    const int npw = rhopw->npw;
    const double e2 = ModuleBase::e2;
    constexpr double vanishing = 1e-10;
    constexpr double epsr = 1e-6;
    const bool is_gga = (XC_Functional::get_func_type() == 2 || XC_Functional::get_func_type() == 4);

    std::vector<NcggaSpinMapPoint> spin_map(nrxx);
    const std::vector<int> ids = XC_Functional::get_func_id();
    const bool threaded = nrxx >= 4096 && is_threadsafe_builtin(ids, is_gga);
    const bool paired_fft = !rhopw->gamma_only && rhopw->nmaxgr >= std::max(nrxx, npw);
    std::vector<double> energies(nrxx, 0.0);

    for_points(nrxx, threaded, [&](int ir) {
        const double total_density = chr->rho[0][ir] + chr->rho_core[ir];
        if (std::fabs(total_density) <= vanishing)
        {
            return;
        }
        const std::array<double, 3> magnetization = {{chr->rho[1][ir], chr->rho[2][ir], chr->rho[3][ir]}};
        const NcggaRadialPoint radial = make_ncgga_radial_point(magnetization, ncgga_lca_radial_eta());
        spin_map[ir] = make_ncgga_spin_map_point(total_density, radial);
    });

    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(4, nrxx);

    for_points(nrxx, threaded, [&](int ir) {
        const double arho = spin_map[ir].absolute_density;
        if (arho <= vanishing)
        {
            return;
        }

        double zeta = spin_map[ir].clipped_magnitude / arho;
        if (std::abs(zeta) > 1.0)
        {
            zeta = (zeta > 0) ? 1.0 : -1.0;
        }
        double exc = 0.0;
        double vxc[2] = {0.0, 0.0};
        XC_Functional::xc_spin(arho, zeta, exc, vxc[0], vxc[1]);

        for (int channel = 0; channel < 4; ++channel)
        {
            v(channel, ir)
                = e2 * (spin_map[ir].jacobian(0, channel) * vxc[0] + spin_map[ir].jacobian(1, channel) * vxc[1]);
        }

        energies[ir] = e2 * exc * arho;
    });

    for (double value : energies)
    {
        etxc += value;
    }

    // Step 4: GGA contribution and variational divergence correction.
    if (is_gga)
    {
        std::vector<std::complex<double>> rhogsum1(npw);
        std::vector<std::complex<double>> fft_buf;
        if (paired_fft)
        {
            fft_buf.resize(rhopw->nmaxgr);
        }

        std::vector<ModuleBase::Vector3<double>> gdr1(nrxx);
        std::vector<ModuleBase::Vector3<double>> gdr2(nrxx);
        std::array<std::vector<ModuleBase::Vector3<double>>, 3> grad_m;
        for (int mu = 0; mu < 3; ++mu)
        {
            grad_m[mu].resize(nrxx);
        }

        if (paired_fft)
        {
            paired_real2recip(chr->rho[0], chr->rho[1], chr->rhog_core, rhopw, fft_buf, rhogsum1);
            paired_grad_rho_combined(rhogsum1.data(), rhopw, tpiba, fft_buf, gdr1.data(), grad_m[0].data());
            for_points(nrxx, threaded, [&](int ir) {
                if (spin_map[ir].absolute_density <= vanishing)
                {
                    return;
                }
                const ModuleBase::Vector3<double> grad0 = gdr1[ir];
                const ModuleBase::Vector3<double>& grad1 = grad_m[0][ir];
                gdr1[ir] = spin_map[ir].jacobian(0, 0) * grad0 + spin_map[ir].jacobian(0, 1) * grad1;
                gdr2[ir] = spin_map[ir].jacobian(1, 0) * grad0 + spin_map[ir].jacobian(1, 1) * grad1;
            });

            paired_real2recip(chr->rho[2], chr->rho[3], nullptr, rhopw, fft_buf, rhogsum1);
            paired_grad_rho_combined(rhogsum1.data(), rhopw, tpiba, fft_buf, grad_m[1].data(), grad_m[2].data());
            for_points(nrxx, threaded, [&](int ir) {
                if (spin_map[ir].absolute_density <= vanishing)
                {
                    return;
                }
                const ModuleBase::Vector3<double>& grad2 = grad_m[1][ir];
                const ModuleBase::Vector3<double>& grad3 = grad_m[2][ir];
                gdr1[ir] += spin_map[ir].jacobian(0, 2) * grad2 + spin_map[ir].jacobian(0, 3) * grad3;
                gdr2[ir] += spin_map[ir].jacobian(1, 2) * grad2 + spin_map[ir].jacobian(1, 3) * grad3;
            });
        }
        else
        {
            std::vector<std::complex<double>> tmp_recip(npw);
            rhopw->real2recip(chr->rho[0], rhogsum1.data());
            for (int ig = 0; ig < npw; ++ig)
            {
                rhogsum1[ig] += chr->rhog_core[ig];
            }
            XC_Functional::grad_rho(rhogsum1.data(), gdr1.data(), rhopw, tpiba);

            for_points(nrxx, threaded, [&](int ir) {
                if (spin_map[ir].absolute_density <= vanishing)
                {
                    return;
                }
                const ModuleBase::Vector3<double> gradient = gdr1[ir];
                gdr1[ir] = spin_map[ir].jacobian(0, 0) * gradient;
                gdr2[ir] = spin_map[ir].jacobian(1, 0) * gradient;
            });
            for (int is = 1; is <= 3; ++is)
            {
                rhopw->real2recip(chr->rho[is], tmp_recip.data());
                std::vector<ModuleBase::Vector3<double>>& gdr_mag = grad_m[is - 1];
                XC_Functional::grad_rho(tmp_recip.data(), gdr_mag.data(), rhopw, tpiba);
                for_points(nrxx, threaded, [&](int ir) {
                    if (spin_map[ir].absolute_density <= vanishing)
                    {
                        return;
                    }
                    gdr1[ir] += spin_map[ir].jacobian(0, is) * gdr_mag[ir];
                    gdr2[ir] += spin_map[ir].jacobian(1, is) * gdr_mag[ir];
                });
            }
        }

        double etxcgc = 0.0;
        std::vector<ModuleBase::Vector3<double>> h1(nrxx);
        std::vector<ModuleBase::Vector3<double>> h2(nrxx);
        for_points(nrxx, threaded, [&](int ir) {
            const double rho_up = spin_map[ir].spin_density[0];
            const double rho_down = spin_map[ir].spin_density[1];
            const double rh = rho_up + rho_down;
            if (rh <= vanishing)
            {
                energies[ir] = 0.0;
                h1[ir] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
                h2[ir] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
                return;
            }

            double sx = 0.0;
            double v1xup = 0.0;
            double v1xdw = 0.0;
            double v2xup = 0.0;
            double v2xdw = 0.0;
            double sc = 0.0;
            double v1cup = 0.0;
            double v1cdw = 0.0;
            double v2c = 0.0;
            const double grho2a = gdr1[ir] * gdr1[ir];
            const double grho2b = gdr2[ir] * gdr2[ir];

            XC_Functional::gcx_spin(rho_up, rho_down, grho2a, grho2b, sx, v1xup, v1xdw, v2xup, v2xdw);

            if (rh > epsr)
            {
                const double zeta_input = std::fabs((rho_up - rho_down) / rh);
                double zeta = zeta_input;
                const double grh2 = (gdr1[ir] + gdr2[ir]) * (gdr1[ir] + gdr2[ir]);
                XC_Functional::gcc_spin(rh, zeta, grh2, sc, v1cup, v1cdw, v2c);
                if (zeta_input > 1.0 - epsr)
                {
                    // gcc_spin evaluates this branch at a fixed clipped zeta.
                    // Reverse that actual branch instead of differentiating
                    // through the discarded input polarization.
                    const double fixed_zeta_density_derivative = 0.5 * ((1.0 + zeta) * v1cup + (1.0 - zeta) * v1cdw);
                    v1cup = fixed_zeta_density_derivative;
                    v1cdw = fixed_zeta_density_derivative;
                }
            }

            const double vup_gga = e2 * (v1xup + v1cup);
            const double vdw_gga = e2 * (v1xdw + v1cdw);
            for (int channel = 0; channel < 4; ++channel)
            {
                v(channel, ir) += spin_map[ir].jacobian(0, channel) * vup_gga
                                  + spin_map[ir].jacobian(1, channel) * vdw_gga;
            }

            const double v2cup = v2c;
            const double v2cdw = v2c;
            const double v2cud = v2c;
            h1[ir] = e2 * ((v2xup + v2cup) * gdr1[ir] + v2cud * gdr2[ir]);
            h2[ir] = e2 * ((v2xdw + v2cdw) * gdr2[ir] + v2cud * gdr1[ir]);

            energies[ir] = e2 * (sx + sc);
        });

        // Exact reverse of g_s=sum_A J_sA G_h(x_A):
        //   v_B = -D_h(sum_s J_sB h_s)
        //         + sum_s,A dJ_sA/dx_B h_s.G_h(x_A).
        if (paired_fft)
        {
            for (int pair = 0; pair < 2; ++pair)
            {
                const int ch_a = 2 * pair;
                const int ch_b = ch_a + 1;
                for (int axis = 0; axis < 3; ++axis)
                {
                    for_points(nrxx, threaded, [&](int ir) {
                        if (spin_map[ir].absolute_density <= vanishing)
                        {
                            fft_buf[ir] = std::complex<double>(0.0, 0.0);
                            return;
                        }
                        const double ha = spin_map[ir].jacobian(0, ch_a) * h1[ir][axis]
                                          + spin_map[ir].jacobian(1, ch_a) * h2[ir][axis];
                        const double hb = spin_map[ir].jacobian(0, ch_b) * h1[ir][axis]
                                          + spin_map[ir].jacobian(1, ch_b) * h2[ir][axis];
                        fft_buf[ir] = std::complex<double>(ha, hb);
                    });
                    rhopw->real2recip(fft_buf.data(), fft_buf.data());
                    if (axis == 0)
                    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            rhogsum1[ig] = ModuleBase::IMAG_UNIT * fft_buf[ig] * rhopw->gcar[ig][axis];
                        }
                    }
                    else
                    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1024)
#endif
                        for (int ig = 0; ig < npw; ++ig)
                        {
                            rhogsum1[ig] += ModuleBase::IMAG_UNIT * fft_buf[ig] * rhopw->gcar[ig][axis];
                        }
                    }
                }
                rhopw->recip2real(rhogsum1.data(), fft_buf.data());

                for_points(nrxx, threaded, [&](int ir) {
                    v(ch_a, ir) -= fft_buf[ir].real() * tpiba;
                    v(ch_b, ir) -= fft_buf[ir].imag() * tpiba;
                    if (spin_map[ir].saturated)
                    {
                        return;
                    }
                    const ModuleBase::Vector3<double> spin_flux = 0.5 * (h1[ir] - h2[ir]);
                    double resp_a = 0.0;
                    double resp_b = 0.0;
                    for (int nu = 0; nu < 3; ++nu)
                    {
                        const double flux_dot = spin_flux * grad_m[nu][ir];
                        if (ch_a > 0)
                        {
                            resp_a += spin_map[ir].radial.jacobian(nu, ch_a - 1) * flux_dot;
                        }
                        resp_b += spin_map[ir].radial.jacobian(nu, ch_b - 1) * flux_dot;
                    }
                    if (ch_a > 0)
                    {
                        v(ch_a, ir) += resp_a;
                    }
                    v(ch_b, ir) += resp_b;
                });
            }
        }
        else
        {
            std::vector<ModuleBase::Vector3<double>> tmp_h(nrxx);
            std::vector<double> dh(nrxx);
            for (int channel = 0; channel < 4; ++channel)
            {
                for_points(nrxx, threaded, [&](int ir) {
                    if (spin_map[ir].absolute_density <= vanishing)
                    {
                        tmp_h[ir] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
                        return;
                    }
                    tmp_h[ir] = spin_map[ir].jacobian(0, channel) * h1[ir]
                                + spin_map[ir].jacobian(1, channel) * h2[ir];
                });
                XC_Functional::grad_dot(tmp_h.data(), dh.data(), rhopw, tpiba);
                for_points(nrxx, threaded, [&](int ir) {
                    v(channel, ir) -= dh[ir];
                    if (channel == 0 || spin_map[ir].saturated)
                    {
                        return;
                    }
                    const ModuleBase::Vector3<double> spin_flux = 0.5 * (h1[ir] - h2[ir]);
                    double local_response = 0.0;
                    for (int nu = 0; nu < 3; ++nu)
                    {
                        local_response += spin_map[ir].radial.jacobian(nu, channel - 1) * (spin_flux * grad_m[nu][ir]);
                    }
                    v(channel, ir) += local_response;
                });
            }
        }

        for (double value : energies)
        {
            etxcgc += value;
        }
        etxc += etxcgc;
    }

    // vtxc uses the same completed four-component potential returned to the
    // caller.  This unifies the bookkeeping for both modes.
    vtxc = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:vtxc) schedule(static) if(threaded)
#endif
    for (int ir = 0; ir < nrxx; ++ir)
    {
        for (int is = 0; is < 4; ++is)
        {
            vtxc += v(is, ir) * chr->rho[is][ir];
        }
    }

#ifdef __MPI
    Parallel_Reduce::reduce_pool(etxc);
    Parallel_Reduce::reduce_pool(vtxc);
#endif
    etxc *= omega / rhopw->nxyz;
    vtxc *= omega / rhopw->nxyz;

    ModuleBase::timer::end("XC_Functional", "v_xc_ncgga_sf_builtin");
    return std::make_tuple(etxc, vtxc, std::move(v));
}

void gradcorr_ncgga_lca_builtin(const Charge* const chr,
                                ModulePW::PW_Basis* rhopw,
                                const double tpiba,
                                std::vector<double>& stress_gga)
{
    stress_gga.assign(9, 0.0);

    const int nrxx = rhopw->nrxx;
    const int npw = rhopw->npw;
    const double e2 = ModuleBase::e2;
    constexpr double epsr = 1.0e-6;

    // Rebuild the same complete local map used by the gga_grad=2 energy:
    //   rho_s = N_s(n + rho_core, m),
    //   g_s   = sum_A dN_s/dx_A G_h x_A.
    // Metric differentiation keeps the real-grid values x_A fixed, so the
    // map Jacobian is unchanged and every G_h x_A transforms covariantly.
    std::vector<NcggaSpinMapPoint> spin_map(nrxx);
    std::array<std::vector<ModuleBase::Vector3<double>>, 4> field_gradient;
    for (int channel = 0; channel < 4; ++channel)
    {
        field_gradient[channel].resize(nrxx);
    }
    std::array<std::vector<ModuleBase::Vector3<double>>, 2> spin_gradient;
    for (int spin = 0; spin < 2; ++spin)
    {
        spin_gradient[spin].resize(nrxx);
    }

    std::vector<std::complex<double>> reciprocal(npw);
    rhopw->real2recip(chr->rho[0], reciprocal.data());
    for (int ig = 0; ig < npw; ++ig)
    {
        reciprocal[ig] += chr->rhog_core[ig];
    }
    XC_Functional::grad_rho(reciprocal.data(), field_gradient[0].data(), rhopw, tpiba);

    for (int channel = 1; channel < 4; ++channel)
    {
        rhopw->real2recip(chr->rho[channel], reciprocal.data());
        XC_Functional::grad_rho(reciprocal.data(), field_gradient[channel].data(), rhopw, tpiba);
    }

    for (int ir = 0; ir < nrxx; ++ir)
    {
        const std::array<double, 3> magnetization = {{chr->rho[1][ir], chr->rho[2][ir], chr->rho[3][ir]}};
        spin_map[ir] = make_ncgga_spin_map_point(chr->rho[0][ir] + chr->rho_core[ir],
                                                 make_ncgga_radial_point(magnetization, ncgga_lca_radial_eta()));
        for (int spin = 0; spin < 2; ++spin)
        {
            for (int channel = 0; channel < 4; ++channel)
            {
                spin_gradient[spin][ir] += spin_map[ir].jacobian(spin, channel) * field_gradient[channel][ir];
            }
        }
    }

    for (int ir = 0; ir < nrxx; ++ir)
    {
        const double rho_up = spin_map[ir].spin_density[0];
        const double rho_down = spin_map[ir].spin_density[1];
        const ModuleBase::Vector3<double>& grad_up = spin_gradient[0][ir];
        const ModuleBase::Vector3<double>& grad_down = spin_gradient[1][ir];

        double sx = 0.0;
        double v1xup = 0.0;
        double v1xdw = 0.0;
        double v2xup = 0.0;
        double v2xdw = 0.0;
        XC_Functional::gcx_spin(rho_up,
                                rho_down,
                                grad_up * grad_up,
                                grad_down * grad_down,
                                sx,
                                v1xup,
                                v1xdw,
                                v2xup,
                                v2xdw);

        double sc = 0.0;
        double v1cup = 0.0;
        double v1cdw = 0.0;
        double v2c = 0.0;
        const double rho = rho_up + rho_down;
        if (rho > epsr)
        {
            double zeta = std::fabs((rho_up - rho_down) / rho);
            const ModuleBase::Vector3<double> grad_rho = grad_up + grad_down;
            XC_Functional::gcc_spin(rho, zeta, grad_rho * grad_rho, sc, v1cup, v1cdw, v2c);
        }

        const ModuleBase::Vector3<double> h_up = e2 * ((v2xup + v2c) * grad_up + v2c * grad_down);
        const ModuleBase::Vector3<double> h_down = e2 * ((v2xdw + v2c) * grad_down + v2c * grad_up);
        const double grad_up_component[3] = {grad_up.x, grad_up.y, grad_up.z};
        const double grad_down_component[3] = {grad_down.x, grad_down.y, grad_down.z};
        const double h_up_component[3] = {h_up.x, h_up.y, h_up.z};
        const double h_down_component[3] = {h_down.x, h_down.y, h_down.z};
        for (int row = 0; row < 3; ++row)
        {
            for (int column = 0; column <= row; ++column)
            {
                stress_gga[row * 3 + column] += h_up_component[row] * grad_up_component[column]
                                                + h_down_component[row] * grad_down_component[column];
            }
        }
    }
}

} // namespace NCGGA_SF_Builtin
} // namespace ModuleXC
