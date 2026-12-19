#include "source_base/ylm.h"
#include "gint_atom.h"
#include "pauli_panel.h"
#include "source_cell/unitcell.h"
#include "gint_helper.h"
#include <algorithm>
#include <cstdlib>
#include <cstring>

namespace ModuleGint
{
GintAtom::GintAtom(
    const Atom* atom,
    int it, int ia, int iat,
    Vec3i biggrid_idx,
    Vec3i unitcell_idx,
    Vec3d tau_in_biggrid,
    const Numerical_Orbital* orb,
    const UnitCell* ucell)
: atom_(atom), it_(it), ia_(ia), iat_(iat), biggrid_idx_(biggrid_idx),
  unitcell_idx_(unitcell_idx), tau_in_biggrid_(tau_in_biggrid),
  orb_(orb), ucell_(ucell)
{
    p_psi_uniform_.resize(atom_->nw);
    p_dpsi_uniform_.resize(atom_->nw);
    p_ddpsi_uniform_.resize(atom_->nw);
    radial_blocks_.reserve(atom_->nw);
    for (int iw=0; iw < atom_->nw; ++iw)
    {
        if ( atom_->iw2_new[iw] )
        {
            int l = atom_->iw2l[iw];
            int n = atom_->iw2n[iw];
            const auto& phi_ln = orb_->PhiLN(l, n);
            p_psi_uniform_[iw] = phi_ln.psi_uniform.data();
            p_dpsi_uniform_[iw] = phi_ln.dpsi_uniform.data();
            p_ddpsi_uniform_[iw] = phi_ln.ddpsi_uniform.data();

            RadialBlock block;
            block.begin_iw = iw;
            block.size = 2 * l + 1;
            // The first orbital in each radial block always starts from m = 0.
            block.ylm_begin = atom_->iw2_ylm[iw];
            block.psi_uniform = p_psi_uniform_[iw];
            block.dpsi_uniform = p_dpsi_uniform_[iw];
            radial_blocks_.push_back(block);
        }
    }
}

template <typename T>
void GintAtom::set_phi(const std::vector<Vec3d>& coords, const int stride, T* phi) const
{
    const int num_mgrids = coords.size();

    // orb_ does not have the member variable dr_uniform
    const double dr_uniform = orb_->PhiLN(0, 0).dr_uniform;

    // store the spherical harmonics
    // it's outside the loop to reduce the vector allocation overhead
    std::vector<double> ylma;
    const auto* blocks = radial_blocks_.data();
    const int num_blocks = radial_blocks_.size();

    for(int im = 0; im < num_mgrids; im++)
    {
        const Vec3d& coord = coords[im];
        // 1e-9 is to avoid division by zero
        const double dist = coord.norm() < 1e-9 ? 1e-9 : coord.norm();
        if(dist > orb_->getRcut())
        {   
            // if the distance is larger than the cutoff radius,
            // the wave function values are all zeros
            ModuleBase::GlobalFunc::ZEROS(phi + im * stride, atom_->nw);
        }
        else
        {
            // spherical harmonics
            // TODO: vectorize the sph_harm function, 
            // the vectorized function can be called once for all meshgrids in a biggrid
            ModuleBase::Ylm::sph_harm(atom_->nwl, coord.x/dist, coord.y/dist, coord.z/dist, ylma);
            // interpolation

            // these parameters are related to interpolation
            // because once the distance from atom to grid point is known,
            // we can obtain the parameters for interpolation and
            // store them first! these operations can save lots of efforts.
            const double position = dist / dr_uniform;
            const int ip = static_cast<int>(position);
            const double dx = position - ip;
            const double dx2 = dx * dx;
            const double dx3 = dx2 * dx;

            const double c3 = 3.0 * dx2 - 2.0 * dx3;
            const double c1 = 1.0 - c3;
            const double c2 = (dx - 2.0 * dx2 + dx3) * dr_uniform;
            const double c4 = (dx3 - dx2) * dr_uniform;

            T* phi_row = phi + im * stride;
            for (int ib = 0; ib < num_blocks; ++ib)
            {
                const auto& block = blocks[ib];
                const double* psi_uniform = block.psi_uniform;
                const double* dpsi_uniform = block.dpsi_uniform;
                const double psi = c1 * psi_uniform[ip] + c2 * dpsi_uniform[ip]
                    + c3 * psi_uniform[ip + 1] + c4 * dpsi_uniform[ip + 1];

                const int begin_iw = block.begin_iw;
                const int end_iw = begin_iw + block.size;
                // Within one (L, N) block, m runs consecutively, so we can walk
                // the Ylm buffer linearly instead of reading atom_->iw2_ylm[iw]
                // for every orbital in the hot loop.
                int idx_lm = block.ylm_begin;
                for (int iw = begin_iw; iw < end_iw; ++iw, ++idx_lm)
                {
                    phi_row[iw] = psi * ylma[idx_lm];
                }
            }
        }
    }
}

template <typename T>
void GintAtom::set_phi_dphi(
    const std::vector<Vec3d>& coords, const int stride,
    T* phi, T* dphi_x, T* dphi_y, T* dphi_z) const
{
    set_phi_dphi_impl<T, false>(coords, stride, phi, dphi_x, dphi_y, dphi_z);
}

namespace
{
bool direct_gradients()
{
    const char* mode = std::getenv("ABACUS_RT_DPHI");
    if (mode) { return std::strcmp(mode, "direct") == 0; }
    const char* zone = std::getenv("ABACUS_RT_ZONE");
    return zone && std::strcmp(zone, "auto") == 0;
}

// The force uses the same four-point stencil for the radial value and
// its tabulated derivative. The Hermite branch stays in the generic path.
template<int Lmax>
struct ForcePoint
{
    static constexpr int harmonics = (Lmax + 1) * (Lmax + 1);
    double y[harmonics];
    double grad[3 * harmonics];
    double r;
    int ip;
    double x0;
    double x1;
    double x2;
    double x3;
    double x12;
    double x03;

    void prepare(const Vec3d& point, double distance, double dr)
    {
        ModuleBase::Ylm::grad_rl_sph_harm(Lmax, point.x, point.y, point.z, y, grad);
        set_stencil(distance, dr);
    }

    void set_stencil(double distance, double dr)
    {
        r = distance;
        const double position = r / dr;
        ip = static_cast<int>(position);
        x0 = position - ip;
        x1 = 1.0 - x0;
        x2 = 2.0 - x0;
        x3 = 3.0 - x0;
        x12 = x1 * x2 / 6;
        x03 = x0 * x3 / 2;
    }

    double interpolate(const double* f) const
    {
        return x12 * (f[ip] * x3 + f[ip + 3] * x0)
             + x03 * (f[ip + 1] * x2 - f[ip + 2] * x1);
    }

    template<int L>
    void fill(const GintAtom::RadialBlock& shell, const Vec3d& point,
              double* phi, double* dx, double* dy, double* dz) const
    {
        const double f = interpolate(shell.psi_uniform);
        const double df = interpolate(shell.dpsi_uniform);
        const double power = pow_int(r, L);
        const double scale = f / power;
        const double radial = (df - f * L / r) / power;
        const int first = shell.begin_iw;
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int m = 0; m < 2 * L + 1; ++m)
        {
            const int lm = L * L + m;
            const int iw = first + m;
            const double dr = radial * y[lm] / r;
            phi[iw] = scale * y[lm];
            dx[iw] = dr * point.x + scale * grad[3 * lm];
            dy[iw] = dr * point.y + scale * grad[3 * lm + 1];
            dz[iw] = dr * point.z + scale * grad[3 * lm + 2];
        }
    }
};

template<int Lmax, int ns, int np, int nd>
void force_rows(const std::vector<Vec3d>& coords, int stride, const GintAtom::RadialBlock* shells,
                double dr, double cutoff, double* phi, double* dx, double* dy, double* dz)
{
    // Atom::set_index orders complete shells by (L, N, m).
    constexpr int width = ns + 3 * np + 5 * nd + (Lmax == 3 ? 7 : 0);
    ForcePoint<Lmax> sample;
    for (std::size_t row = 0; row < coords.size(); ++row)
    {
        const auto& p = coords[row];
        const double length = p.norm();
        const double r = length < 1e-9 ? 1e-9 : length;
        const std::size_t offset = row * stride;
        double* value = phi + offset;
        double* gx = dx + offset;
        double* gy = dy + offset;
        double* gz = dz + offset;
        if (r > cutoff)
        {
            std::fill_n(value, width, 0.0);
            std::fill_n(gx, width, 0.0);
            std::fill_n(gy, width, 0.0);
            std::fill_n(gz, width, 0.0);
            continue;
        }
        sample.prepare(p, r, dr);
        for (int n = 0; n < ns; ++n)
        {
            sample.template fill<0>(shells[n], p, value, gx, gy, gz);
        }
        for (int n = 0; n < np; ++n)
        {
            sample.template fill<1>(shells[ns + n], p, value, gx, gy, gz);
        }
        for (int n = 0; n < nd; ++n)
        {
            sample.template fill<2>(shells[ns + np + n], p, value, gx, gy, gz);
        }
        if (Lmax == 3)
        {
            sample.template fill<3>(shells[ns + np + nd], p, value, gx, gy, gz);
        }
    }
}
} // namespace

bool GintAtom::has_spd_force_shells() const
{
    const auto& n = atom_->l_nchi;
    return atom_->nwl == 2 && atom_->nw == 13 && n[0] == 2 && n[1] == 2 && n[2] == 1
        && !orb_->PhiLN(0, 0).has_spline_grid();
}

void GintAtom::set_spd_force(const std::vector<Vec3d>& coords, const double* weights,
                             double* phi, SpdGradient* gradients) const
{
    const double dr = orb_->PhiLN(0, 0).dr_uniform;
    const double cutoff = orb_->getRcut();
    ForcePoint<2> point;
    for (std::size_t m = 0; m < coords.size(); ++m)
    {
        const auto& coord = coords[m];
        const double r = std::max(coord.norm(), 1.e-9);
        double* row = phi + 13 * m;
        if (r > cutoff)
        {
            std::fill_n(row, 13, 0.0);
            gradients[m] = SpdGradient{};
            continue;
        }
        point.set_stencil(r, dr);
        double f[5];
        double df[5];
        for (int h = 0; h < 5; ++h)
        {
            f[h] = point.interpolate(radial_blocks_[h].psi_uniform);
            df[h] = point.interpolate(radial_blocks_[h].dpsi_uniform);
        }
        gradients[m].prepare(coord.x, coord.y, coord.z, r, f, df, weights[m], row);
    }
}

void GintAtom::set_phi_dphi_shells(const std::vector<Vec3d>& coords, int stride,
                                    double* phi, double* dx, double* dy, double* dz) const
{
    static const bool direct = direct_gradients();
    if (direct && phi && !orb_->PhiLN(0, 0).has_spline_grid())
    {
        const auto& n = atom_->l_nchi;
        const auto* shells = radial_blocks_.data();
        const double dr = orb_->PhiLN(0, 0).dr_uniform;
        const double cutoff = orb_->getRcut();
        if (atom_->nwl == 2 && n[0] == 2 && n[1] == 2 && n[2] == 1)
        {
            force_rows<2, 2, 2, 1>(coords, stride, shells, dr, cutoff, phi, dx, dy, dz);
            return;
        }
        if (atom_->nwl == 2 && n[0] == 3 && n[1] == 3 && n[2] == 2)
        {
            force_rows<2, 3, 3, 2>(coords, stride, shells, dr, cutoff, phi, dx, dy, dz);
            return;
        }
        if (atom_->nwl == 2 && n[0] == 6 && n[1] == 6 && n[2] == 2)
        {
            force_rows<2, 6, 6, 2>(coords, stride, shells, dr, cutoff, phi, dx, dy, dz);
            return;
        }
        if (atom_->nwl == 3 && n[0] == 4 && n[1] == 2 && n[2] == 2 && n[3] == 1)
        {
            force_rows<3, 4, 2, 2>(coords, stride, shells, dr, cutoff, phi, dx, dy, dz);
            return;
        }
    }
    set_phi_dphi_impl<double, true>(coords, stride, phi, dx, dy, dz);
}

template <typename T, bool ByShell>
void GintAtom::set_phi_dphi_impl(const std::vector<Vec3d>& coords, int stride,
                                 T* phi, T* dphi_x, T* dphi_y, T* dphi_z) const
{
    const int num_mgrids = coords.size();
    
    // orb_ does not have the member variable dr_uniform
    const double dr_uniform = orb_->PhiLN(0, 0).dr_uniform;
    
    const int nylm = std::pow(atom_->nwl + 1, 2);
    const bool spline_grid = orb_->PhiLN(0, 0).has_spline_grid();
    std::vector<double> rly(nylm);
    std::vector<double> grly(nylm * 3);
    
    for(int im = 0; im < num_mgrids; im++)
    {
        const Vec3d& coord = coords[im];
        // 1e-9 is to avoid division by zero
        const double dist = coord.norm() < 1e-9 ? 1e-9 : coord.norm();

        if(dist > orb_->getRcut())
        {
            // if the distance is larger than the cutoff radius,
            // the wave function values are all zeros
            if(phi != nullptr)
            {
                ModuleBase::GlobalFunc::ZEROS(phi + im * stride, atom_->nw);
            }
            ModuleBase::GlobalFunc::ZEROS(dphi_x + im * stride, atom_->nw);
            ModuleBase::GlobalFunc::ZEROS(dphi_y + im * stride, atom_->nw);
            ModuleBase::GlobalFunc::ZEROS(dphi_z + im * stride, atom_->nw);
        }
        else
        {
            // spherical harmonics
            // TODO: vectorize the sph_harm function, 
            // the vectorized function can be called once for all meshgrids in a biggrid
            ModuleBase::Ylm::grad_rl_sph_harm(atom_->nwl, coord.x, coord.y, coord.z, rly.data(), grly.data());

            // interpolation
            const double position = dist / dr_uniform;
            const int ip = static_cast<int>(position);
            const double x0 = position - ip;
            const double x1 = 1.0 - x0;
            const double x2 = 2.0 - x0;
            const double x3 = 3.0 - x0;
            const double x12 = x1 * x2 / 6;
            const double x03 = x0 * x3 / 2;

            double tmp = 0.0;
            double dtmp = 0.0;
            for (int iw = 0; iw < atom_->nw;)
            {
                if (atom_->iw2_new[iw])
                {
                    auto psi_uniform = p_psi_uniform_[iw];
                    auto dpsi_uniform = p_dpsi_uniform_[iw];
                    if (spline_grid)
                    {
                        // Differentiate the very same Hermite polynomial as set_phi.
                        const double f0 = psi_uniform[ip];
                        const double f1 = psi_uniform[ip + 1];
                        const double g0 = dpsi_uniform[ip];
                        const double g1 = dpsi_uniform[ip + 1];
                        const double q = x0 * x0 * (3.0 - 2.0 * x0);
                        tmp = (1.0 - q) * f0 + q * f1 + dr_uniform * x0 * x1 * (x1 * g0 - x0 * g1);
                        dtmp = 6.0 * x0 * x1 * (f1 - f0) / dr_uniform
                               + x1 * (1.0 - 3.0 * x0) * g0 + x0 * (3.0 * x0 - 2.0) * g1;
                    }
                    else
                    {
                        tmp = x12 * (psi_uniform[ip] * x3 + psi_uniform[ip + 3] * x0)
                            + x03 * (psi_uniform[ip + 1] * x2 - psi_uniform[ip + 2] * x1);
                        dtmp = x12 * (dpsi_uniform[ip] * x3 + dpsi_uniform[ip + 3] * x0)
                            + x03 * (dpsi_uniform[ip + 1] * x2 - dpsi_uniform[ip + 2] * x1);
                    }
                }

                // Atom::set_index lays out (L,N) shells with consecutive m.
                // Keep multiplication by rly before the final division by dist.
                const int ll = atom_->iw2l[iw];
                const int end = ByShell ? iw + 2 * ll + 1 : iw + 1;
                const double rl = pow_int(dist, ll);
                const double tmprl = tmp / rl;
                const double radial = (dtmp - tmp * ll / dist) / rl;
                for (; iw < end; ++iw)
                {
                    const int idx_lm = atom_->iw2_ylm[iw];
                    const int p = im * stride + iw;
                    if (phi)
                    {
                        phi[p] = tmprl * rly[idx_lm];
                    }
                    const double tmpdphi_rly = radial * rly[idx_lm] / dist;
                    dphi_x[p] = tmpdphi_rly * coord.x + tmprl * grly[idx_lm * 3];
                    dphi_y[p] = tmpdphi_rly * coord.y + tmprl * grly[idx_lm * 3 + 1];
                    dphi_z[p] = tmpdphi_rly * coord.z + tmprl * grly[idx_lm * 3 + 2];
                }
            }
        }
    }
}

// explicit instantiation
template void GintAtom::set_phi(const std::vector<Vec3d>& coords, const int stride, float* phi) const;
template void GintAtom::set_phi(const std::vector<Vec3d>& coords, const int stride, double* phi) const;
template void GintAtom::set_phi(const std::vector<Vec3d>& coords, const int stride, std::complex<double>* phi) const;
template void GintAtom::set_phi_dphi(const std::vector<Vec3d>& coords, const int stride, float* phi, float* dphi_x, float* dphi_y, float* dphi_z) const;
template void GintAtom::set_phi_dphi(const std::vector<Vec3d>& coords, const int stride, double* phi, double* dphi_x, double* dphi_y, double* dphi_z) const;
}
