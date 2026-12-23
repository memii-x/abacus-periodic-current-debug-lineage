#include "source_estate/module_charge/xc_grid_share.h"
#include "source_base/spatial_kernel_scope.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "elecstate.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_estate/write_init.h"

namespace elecstate
{
namespace
{
void plan_real_fields(const ModulePW::PW_Basis& pw, module_charge::XCGridScope& scope)
{
    const char* option = std::getenv("ABACUS_RT_FFT");
    const bool supported = pw.nx == pw.fftnx && pw.ny == pw.fftny && pw.nz == pw.fftnz
        && pw.ig2isz && pw.is2fftixy && pw.gdirect && pw.nmaxgr >= std::max(pw.nrxx, pw.npw)
        && pw.nxy > 0 && pw.nxy <= std::numeric_limits<int>::max() / 3;
    // Pair real fields on elongated slabs where transform work dominates.
    // The collective support check below also rejects Nyquist holes.
    const bool elongated = pw.nz / 2 >= pw.nx && pw.nz / 2 >= pw.ny;
    const bool pair = option ? std::strcmp(option, "pair") == 0
                             : elongated && ModuleBase::SpatialKernelScope::enabled();
    int missing[] = {!(supported && pair),
                     !(supported && option && std::strcmp(option, "check") == 0)};
#ifdef __MPI
    Parallel_Reduce::reduce_all(missing, 2);
#endif
    if (missing[0] && missing[1]) { return; }
    std::vector<int> sticks(3 * pw.nxy, 0);
    for (int g = 0; g < pw.npw; ++g)
    {
        const int xy = pw.is2fftixy[pw.ig2isz[g] / pw.nz];
        const int z = static_cast<int>(pw.gdirect[g].z);
        int* band = sticks.data() + 3*xy;
        band[1] = band[0] ? std::min(band[1], z) : z;
        band[2] = band[0] ? std::max(band[2], z) : z;
        ++band[0];
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(sticks.data(), static_cast<int>(sticks.size()));
#endif
    if (module_charge::PairedFields::closed(pw.nx, pw.ny, pw.nz, sticks))
    {
        scope.configure_pairs(pw.nmaxgr, !missing[1]);
    }
    else { std::fprintf(stderr, "RT_FFT_PAIR inactive=asymmetric_support\n"); }
}
} // namespace

void init_scf(const UnitCell& ucell,
              const Parallel_Grid& pgrid,
              const ModuleBase::ComplexMatrix& strucfac, 
              const bool* numeric,
              const int istep,
              const std::string& out_dir,
              const Input_para& inp,
              ElecState* pelec,
              const bool exact_exchange)
{
    //! core correction potential.
    module_charge::set_rho_core(ucell,
                              strucfac,
                              numeric,
                              pelec->charge->rho_core,
                              pelec->charge->rhog_core,
                              *pelec->charge->rhopw);

    auto* grid = module_charge::XCGridScope::current();
    if (grid)
    {
        const bool semilocal = module_rt::zone_policy::semilocal_operator(
            XC_Functional::get_func_type(),
            exact_exchange,
            XC_Functional::get_ked_flag(),
            XC_Functional::get_need_laplacian(),
            inp.mixing_tau);
        // Real-space XC grid scoping depends only on real-space semilocal
        // operator properties, not on k-point symmetry or fixed-sewing-frame choices.
        const bool supported_u = !inp.dft_plus_u
            || module_rt::zone_policy::static_onsite_u(inp.dft_plus_u, inp.yukawa_potential,
                                                       inp.uramping_eV, inp.occ_mat_ctrl, inp.mixing_dftu);
        const bool scalar = inp.esolver_type == "tddft" && inp.basis_type == "lcao"
                            && inp.calculation == "md" && inp.mdp.md_type == "nve"
                            && inp.device == "cpu" && inp.precision == "double"
                            && semilocal && inp.nspin == 1 && inp.gga_grad == 0
                            && inp.td_stype == 2
                            && !inp.shg_imag_time && !inp.cal_stress && supported_u && !inp.deepks_scf
                            && !inp.imp_sol && inp.kpar == 1 && inp.bndpar == 1;
        int use = 0;
        if (scalar)
        {
            const auto* basis = pelec->charge->rhopw;
            const char* option = std::getenv("ABACUS_RT_XC");
            const bool allow_grid = ModuleBase::SpatialKernelScope::use(option, "grid")
                                    || ModuleBase::SpatialKernelScope::use_fixed(option, "grid");
            use = allow_grid && !basis->gamma_only
                  && basis->npw > 0 && basis->nrxx > 0 && basis->nrxx == pelec->charge->nrxx;
#ifdef __MPI
            Parallel_Reduce::reduce_min(use);
#endif
        }
        grid->reset(pelec->charge, &ucell, use == 1);
        if (use == 1) { plan_real_fields(*pelec->charge->rhopw, *grid); }
    }

    //! renormalize the charge density
    if(PARAM.inp.init_chg != "dm_no_renormalize")
    {
        pelec->charge->renormalize_rho(inp.nelec, ucell.omega);
    }

    //! initialize the potential
    pelec->pot->init_pot(pelec->charge);

    //! output the initial potential
    ModuleIO::write_pot_init(ucell, pgrid, pelec, istep, out_dir, inp, PARAM.globalv.two_fermi);
}

} // namespace elecstate
