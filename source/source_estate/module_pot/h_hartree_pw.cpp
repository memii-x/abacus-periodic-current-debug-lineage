#include "source_estate/module_charge/xc_grid_share.h"
#include "h_hartree_pw.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_base/parallel_reduce.h"

namespace elecstate
{

double H_Hartree_pw::hartree_energy = 0.0;

//--------------------------------------------------------------------
// Transform charge density to hartree potential.
//--------------------------------------------------------------------
ModuleBase::matrix H_Hartree_pw::v_hartree(const UnitCell &cell,
                                           ModulePW::PW_Basis *rho_basis,
                                           const int &nspin,
                                           const double *const *const rho)
{
    ModuleBase::TITLE("H_Hartree_pw", "v_hartree");
    ModuleBase::timer::start("H_Hartree_pw", "v_hartree");

    //  Hartree potential VH(r) from n(r)
    std::vector<std::complex<double>> Porter(rho_basis->nmaxgr);
    const int nspin0 = (nspin == 2) ? 2 : 1;
    for (int is = 0; is < nspin0; is++)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 256)
#endif
        for (int ir = 0; ir < rho_basis->nrxx; ir++)
            Porter[ir] += std::complex<double>(rho[is][ir], 0.0);
    }
    //=============================
    //  bring rho (aux) to G space
    //=============================
    // Same non-Gamma, scalar forward FFT as gradcorr_prepare_rho. Write it
    // directly to Charge only during the matching calculation of V_eff.
    auto* grid = module_charge::XCGridScope::current();
    auto* transformed = Porter.data();
    if (grid)
    {
        auto* target = grid->hartree_target(rho_basis, &cell, rho[0], nspin);
        if (target) { transformed = target; }
    }
    rho_basis->real2recip(Porter.data(), transformed);

    //=======================================================
    // calculate hartree potential in G-space (NB: V(G=0)=0 )
    //=======================================================

    double ehart = 0.0;

    std::vector<std::complex<double>> vh_g(rho_basis->npw);
    const int ig0 = rho_basis->ig_gge0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:ehart)
#endif
    for (int ig = 0; ig < rho_basis->npw; ig++)
    {
        if (ig == ig0) 
        {
            continue; // skip G=0
        }
        const double fac = ModuleBase::e2 * ModuleBase::FOUR_PI / (cell.tpiba2 * rho_basis->gg[ig]);
        ehart += (conj(transformed[ig]) * transformed[ig]).real() * fac;
        vh_g[ig] = fac * transformed[ig];
        
    }

    Parallel_Reduce::reduce_pool(ehart);
    ehart *= 0.5 * cell.omega;
    // std::cout << " ehart=" << ehart << std::endl;
    H_Hartree_pw::hartree_energy = ehart;

    //==========================================
    // transform hartree potential to real space
    //==========================================
    // The first call still needs the round-tripped core transform. Once it
    // exists, the imaginary channel can return the z derivative for PBE.
    const std::complex<double>* core = nullptr;
    auto* pair = grid ? grid->hartree_pair(transformed, core) : nullptr;
    if (!pair || pair->check) { rho_basis->recip2real(vh_g.data(), Porter.data()); }
    if (pair)
    {
        auto* work = pair->check ? pair->field.data() : Porter.data();
#pragma omp parallel for schedule(static)
        for (int g = 0; g < rho_basis->npw; ++g)
        {
            vh_g[g] -= rho_basis->gcar[g].z * (transformed[g] + core[g]);
        }
        rho_basis->recip2real(vh_g.data(), work);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < rho_basis->nrxx; ++i) { pair->z[i] = work[i].imag(); }
        if (pair->check)
        {
            for (int i = 0; i < rho_basis->nrxx; ++i) { pair->compare(0, work[i].real(), Porter[i].real()); }
        }
        pair->z_ready = true;
        ++pair->hartree;
    }

    //==========================================
    // Add hartree potential to the xc potential
    //==========================================
    ModuleBase::matrix v(nspin, rho_basis->nrxx);
    if (nspin == 4)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 512)
#endif
        for (int ir = 0; ir < rho_basis->nrxx; ir++)
            v(0, ir) = Porter[ir].real();
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static, 512)
#endif
        for (int is = 0; is < nspin; is++)
            for (int ir = 0; ir < rho_basis->nrxx; ir++)
                v(is, ir) = Porter[ir].real();
    }

    ModuleBase::timer::end("H_Hartree_pw", "v_hartree");
    return v;
} // end subroutine v_h

PotHartree::PotHartree(const ModulePW::PW_Basis* rho_basis_in)
{
    this->rho_basis_ = rho_basis_in;
    this->dynamic_mode = true;
    this->fixed_mode = false;
}

void PotHartree::cal_v_eff(const Charge*const chg, const UnitCell*const ucell, ModuleBase::matrix& v_eff)
{
    v_eff += H_Hartree_pw::v_hartree(*ucell, const_cast<ModulePW::PW_Basis*>(this->rho_basis_), v_eff.nr, chg->rho);
    return;
}

} // namespace elecstate
