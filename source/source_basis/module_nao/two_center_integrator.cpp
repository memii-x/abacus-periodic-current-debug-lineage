#include "source_basis/module_nao/two_center_integrator.h"

#include "source_base/vector3.h"
#include "source_base/ylm.h"

#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace
{
// Consecutive angular projections of a two-centre integral use the same
// Cartesian displacement. Both Ylm recurrences construct complete degrees
// in ascending order, so smaller degrees are exact prefixes.
struct SolidHarmonics
{
    double coordinate[3] = {};
    int degree = -1;
    std::vector<double> value;
    std::vector<double> gradient;

    void prepare(const ModuleBase::Vector3<double>& r, int requested, bool derivatives)
    {
        const double xyz[3] = {r.x, r.y, r.z};
        if (degree >= requested && std::memcmp(coordinate, xyz, sizeof(xyz)) == 0)
        {
            return;
        }
        degree = -1;
        const int n = (requested + 1) * (requested + 1);
        value.assign(n, 0.0);
        gradient.assign(3 * n, 0.0);
        ModuleBase::Ylm::rl_sph_harm(requested, r.x, r.y, r.z, value);
        if (derivatives)
        {
            ModuleBase::Ylm::grad_rl_sph_harm(requested, r.x, r.y, r.z, value.data(), gradient.data());
        }
        std::memcpy(coordinate, xyz, sizeof(xyz));
        degree = requested;
    }
};

// Retabulation, including construction at a recycled address, must
// invalidate every thread's spline samples. A change to an unrelated
// table can cause an extra miss, never a change to the operator.
std::atomic<unsigned long long> radial_epoch{0};

bool shell_mode()
{
    const char* mode = std::getenv("ABACUS_RT_2C");
    if (mode) { return std::strcmp(mode, "shells") == 0; }
    const char* zone = std::getenv("ABACUS_RT_ZONE");
    return zone && std::strcmp(zone, "auto") == 0;
}

// For one bra shell at one radius, the radial table depends on the
// ket shell and coupling degree, but on neither magnetic quantum number.
// Keep a single short run per thread. Cartesian harmonics and the unit
// vector still use the actual displacement, including its direction.
struct RadialRun
{
    struct Sample
    {
        unsigned long long stamp = 0;
        double value = 0.0;
        double derivative = 0.0;
    };
    std::uintptr_t owner = 0;
    unsigned long long epoch = 0;
    unsigned long long stamp = 0;
    double radius = -1.0;
    int bra = -1;
    int ket = -1;
    int order = -1;
    int shell = -1;
    bool gradients = false;
    Sample samples[4][4][7];

    void prepare(const TwoCenterTable& table, int t1, int l1, int z1, int t2, double r, bool grad)
    {
        const auto current = radial_epoch.load(std::memory_order_relaxed);
        const auto address = reinterpret_cast<std::uintptr_t>(&table);
        if (epoch == current && owner == address && bra == t1 && ket == t2
            && order == l1 && shell == z1 && radius == r && gradients == grad) return;
        epoch = current;
        owner = address;
        bra = t1;
        ket = t2;
        order = l1;
        shell = z1;
        radius = r;
        gradients = grad;
        ++stamp;
    }
};

bool reuse_harmonics()
{
    const char* mode = std::getenv("ABACUS_RT_2C");
    return shell_mode() || (mode && (std::strcmp(mode, "ylm") == 0 || std::strcmp(mode, "sparse") == 0));
}

bool sparse_angular()
{
    const char* mode = std::getenv("ABACUS_RT_2C");
    return shell_mode() || (mode && std::strcmp(mode, "sparse") == 0);
}

// For s through f the coupling list is short. Cache the exact nonzero
// entries of the native table in its original (l,m) summation order.
// Neither the displacement nor the radial operator enters this list.
struct Coupling
{
    int degree;
    int order;
    double signed_value;
};

const std::vector<Coupling>& angular_terms(int l1, int m1, int l2, int m2)
{
    struct Entry
    {
        int extent = -1;
        std::vector<Coupling> terms;
    };
    static thread_local Entry pairs[16][16];
    auto& entry = pairs[l1 * (l1 + 1) + m1][l2 * (l2 + 1) + m2];
    const auto& table = RealGauntTable::instance();
    if (entry.extent != table.lmax())
    {
        entry.terms.clear();
        const int first = std::abs(l1 - l2);
        int sign = (l1 - l2 - first) % 4 == 0 ? 1 : -1;
        for (int l = first; l <= l1 + l2; l += 2)
        {
            for (int m = -l; m <= l; ++m)
            {
                const double g = table(l1, l2, l, m1, m2, m);
                if (g != 0.0) { entry.terms.push_back({l, m, sign * g}); }
            }
            sign = -sign;
        }
        entry.extent = table.lmax();
    }
    return entry.terms;
}

SolidHarmonics& previous_harmonics(bool derivatives)
{
    // grad_rl_sph_harm writes the values too. Keep its results separate
    // from those of the value-only recurrence, even at identical r.
    static thread_local SolidHarmonics previous[2];
    return previous[derivatives ? 1 : 0];
}
} // namespace

TwoCenterIntegrator::TwoCenterIntegrator():
    is_tabulated_(false),
    op_('\0')
{
}

void TwoCenterIntegrator::tabulate(const RadialCollection& bra,
                                   const RadialCollection& ket,
                                   const char op,
                                   const int nr,
                                   const double cutoff)
{
    op_ = op;
    table_.build(bra, ket, op, nr, cutoff);
    RealGauntTable::instance().build(std::max(bra.lmax(), ket.lmax()));
    radial_epoch.fetch_add(1, std::memory_order_relaxed);
    is_tabulated_ = true;
}

void TwoCenterIntegrator::calculate(const int itype1,
                                    const int l1,
                                    const int izeta1,
                                    const int m1,
                                    const int itype2,
                                    const int l2,
                                    const int izeta2,
                                    const int m2,
                                    const ModuleBase::Vector3<double>& vR, // R = R2 - R1
                                    double* out,
                                    double* grad_out,
                                    double* hess_out) const
{
#ifdef __DEBUG
    assert( is_tabulated_ );
    assert( out || grad_out || hess_out );
#endif

    if (out) *out = 0.0;
    if (grad_out) std::fill(grad_out, grad_out + 3, 0.0);
    if (hess_out) std::fill(hess_out, hess_out + 9, 0.0);

    double R = vR.norm();
    if (R > table_.rmax())
    {
        return;
    }

    if (m1 > l1 || m1 < -l1 || m2 > l2 || m2 < -l2)
    {
        ModuleBase::WARNING("TwoCenterIntegrator", "m should be in range [-l, l].");
        return;
    }

    // Check angular momentum limitation for Hessian computation
    if (hess_out && (l1 + l2 > 6))
    {
        ModuleBase::WARNING_QUIT("TwoCenterIntegrator::calculate",
            "Hessian computation not supported for l1+l2 > 6");
    }

    // unit vector along R
    ModuleBase::Vector3<double> uR = (R == 0.0 ? ModuleBase::Vector3<double>(0., 0., 1.) : vR / R);

    static const bool reuse = reuse_harmonics();
    const bool derivatives = grad_out || hess_out;
    const int lmax = l1 + l2;
    SolidHarmonics fresh;
    SolidHarmonics& harmonics = reuse && !hess_out ? previous_harmonics(derivatives) : fresh;
    harmonics.prepare(vR, lmax, derivatives);
    const auto& Rl_Y = harmonics.value;
    const auto& grad_Rl_Y = harmonics.gradient;
    std::vector<std::vector<double>> hess_Rl_Y;
    if (hess_out) ModuleBase::Ylm::hes_rl_sph_harm(l1 + l2, vR[0], vR[1], vR[2], hess_Rl_Y);

    double tmp[3] = {0.0, 0.0, 0.0};
    double* S_by_Rl = tmp;
    double* d_S_by_Rl = (grad_out || hess_out) ? tmp + 1 : nullptr;
    double* d2_S_by_Rl = hess_out ? tmp + 2 : nullptr;

    static const bool sparse = sparse_angular();
    if (sparse && !hess_out && l1 <= 3 && l2 <= 3)
    {
        static const bool reuse_radial = shell_mode();
        static thread_local RadialRun run;
        const bool eligible = reuse_radial && izeta2 >= 0 && izeta2 < 4;
        if (eligible) run.prepare(table_, itype1, l1, izeta1, itype2, R, derivatives);
        int previous = -1;
        for (const auto& term : angular_terms(l1, m1, l2, m2))
        {
            if (term.degree != previous)
            {
                previous = term.degree;
                if (eligible)
                {
                    auto& sample = run.samples[l2][izeta2][previous];
                    if (sample.stamp != run.stamp)
                    {
                        table_.lookup(itype1, l1, izeta1, itype2, l2, izeta2, previous, R,
                                      &sample.value, derivatives ? &sample.derivative : nullptr, nullptr);
                        sample.stamp = run.stamp;
                    }
                    *S_by_Rl = sample.value;
                    if (derivatives) *d_S_by_Rl = sample.derivative;
                }
                else
                {
                    table_.lookup(itype1, l1, izeta1, itype2, l2, izeta2, previous, R, S_by_Rl, d_S_by_Rl, nullptr);
                }
            }
            const int index = ylm_index(term.degree, term.order);
            if (out) { *out += term.signed_value * (*S_by_Rl) * Rl_Y[index]; }
            if (grad_out)
            {
                for (int i = 0; i < 3; ++i)
                {
                    grad_out[i] += term.signed_value * ((*d_S_by_Rl) * uR[i] * Rl_Y[index]
                                                      + (*S_by_Rl) * grad_Rl_Y[index * 3 + i]);
                }
            }
        }
        return;
    }

    // the sign is given by i^(l1-l2-l) = (-1)^((l1-l2-l)/2)
    int sign = (l1 - l2 - std::abs(l1 - l2)) % 4 == 0 ? 1 : -1;
    for (int l = std::abs(l1 - l2); l <= l1 + l2; l += 2)
    {
        // look up S/R^l, (d/dR)(S/R^l), and (d²/dR²)(S/R^l) from the radial table
        table_.lookup(itype1, l1, izeta1, itype2, l2, izeta2, l, R, S_by_Rl, d_S_by_Rl, d2_S_by_Rl);

        for (int m = -l; m <= l; ++m)
        {
            double G = RealGauntTable::instance()(l1, l2, l, m1, m2, m);
            int lm_idx = ylm_index(l, m);

            if (out)
            {
                *out += sign * G * (*S_by_Rl) * Rl_Y[lm_idx];
            }

            if (grad_out)
            {
                for (int i = 0; i < 3; ++i)
                {
                    grad_out[i] += sign * G * ( (*d_S_by_Rl) * uR[i] * Rl_Y[lm_idx]
                                                + (*S_by_Rl) * grad_Rl_Y[lm_idx*3 + i] );
                }
            }

            if (hess_out)
            {
                // Convert 6-element symmetric format to 9-element full matrix
                // hess_Rl_Y[lm_idx] = [H_xx, H_xy, H_xz, H_yy, H_yz, H_zz]
                double H_full[9] = {
                    hess_Rl_Y[lm_idx][0], hess_Rl_Y[lm_idx][1], hess_Rl_Y[lm_idx][2],
                    hess_Rl_Y[lm_idx][1], hess_Rl_Y[lm_idx][3], hess_Rl_Y[lm_idx][4],
                    hess_Rl_Y[lm_idx][2], hess_Rl_Y[lm_idx][4], hess_Rl_Y[lm_idx][5]
                };

                for (int alpha = 0; alpha < 3; ++alpha)
                {
                    for (int beta = 0; beta < 3; ++beta)
                    {
                        int idx = alpha * 3 + beta;

                        // Product rule: d²(f*g)/dα dβ = f''*g + f'*g'_α + f'*g'_β + f*g''
                        double term1 = (*d2_S_by_Rl) * uR[alpha] * uR[beta] * Rl_Y[lm_idx];

                        // Derivative of unit vector: du_α/dR_β = (δ_αβ - u_α*u_β)/R
                        double du_dR = (alpha == beta ? 1.0 : 0.0) - uR[alpha] * uR[beta];
                        if (R > 1e-10) du_dR /= R;
                        else du_dR = 0.0;

                        double term2 = (*d_S_by_Rl) * (du_dR * Rl_Y[lm_idx]
                                                      + uR[alpha] * grad_Rl_Y[lm_idx*3 + beta]
                                                      + uR[beta] * grad_Rl_Y[lm_idx*3 + alpha]);
                        double term3 = (*S_by_Rl) * H_full[idx];

                        hess_out[idx] += sign * G * (term1 + term2 + term3);
                    }
                }
            }
        }
        sign = -sign;
    }
}

void TwoCenterIntegrator::snap(const int itype1, 
                               const int l1, 
                               const int izeta1, 
                               const int m1, 
                               const int itype2,
                               const ModuleBase::Vector3<double>& vR,
                               const bool deriv,
                               std::vector<std::vector<double>>& out) const
{
#ifdef __DEBUG
    assert( is_tabulated_ );
#endif

    out.resize(deriv ? 4 : 1);

    // total number of ket functions (including all m!)
    int num_ket = 0;
    for (int l2 = 0; l2 <= table_.lmax_ket(); ++l2)
    {
        num_ket += (2 * l2 + 1) * table_.nchi_ket(itype2, l2);
    }

    if (num_ket == 0)
    {
        return;
    }

    for(size_t i = 0; i < out.size(); ++i)
    {
        out[i].resize(num_ket);
        std::fill(out[i].begin(), out[i].end(), 0.0);
    }

    int index = 0;
    double tmp[3] = {0.0, 0.0, 0.0};
    for (int l2 = 0; l2 <= table_.lmax_ket(); ++l2)
    {
        for (int izeta2 = 0; izeta2 < table_.nchi_ket(itype2, l2); ++izeta2)
        {
            // NOTE: here the order of m is consistent with the rest of ABACUS
            // i.e., 0, 1, -1, 2, -2, 3, -3, ...
            // whether it should be rearranged to -l, -l+1, ..., l will be studied later
            for (int mm2 = 0; mm2 <= 2*l2; ++mm2)
            {
                int m2 = (mm2 % 2 == 0) ? -mm2 / 2 : (mm2 + 1) / 2;
                calculate(itype1, l1, izeta1, m1, itype2, l2, izeta2, m2, vR, &out[0][index], deriv ? tmp : nullptr);

                if (deriv)
                {
                    out[1][index] = tmp[0];
                    out[2][index] = tmp[1];
                    out[3][index] = tmp[2];
                }

                ++index;
            }
        }
    }
}

int TwoCenterIntegrator::ylm_index(const int l, const int m) const
{
    return l * l + (m > 0 ? 2 * m - 1 : -2 * m);
}
