#include "source_estate/module_charge/xc_grid_share.h"
#include "source_base/parallel_reduce.h"
#include "elecstate.h"
#include "source_estate/module_charge/chg_tools.h"
#include "source_estate/write_init.h"

namespace elecstate
{

void init_scf(const UnitCell& ucell,
              const Parallel_Grid& pgrid,
              const ModuleBase::ComplexMatrix& strucfac, 
              const bool* numeric,
              const int istep,
              const std::string& out_dir,
              const Input_para& inp,
              ElecState* pelec)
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
        const bool scalar = inp.esolver_type == "tddft" && inp.basis_type == "lcao"
                            && inp.calculation == "md" && inp.mdp.md_type == "nve"
                            && inp.device == "cpu" && inp.precision == "double"
                            && inp.dft_functional == "pbe" && inp.nspin == 1 && inp.gga_grad == 0
                            && inp.td_stype == 2 && !inp.td_kpoint_symmetry && !inp.td_fixed_sewing_frame
                            && !inp.shg_imag_time && !inp.cal_stress && !inp.dft_plus_u && !inp.deepks_scf
                            && !inp.imp_sol && inp.kpar == 1 && inp.bndpar == 1;
        int use = 0;
        if (scalar)
        {
            const auto* basis = pelec->charge->rhopw;
            const char* option = std::getenv("ABACUS_RT_XC");
            use = option && std::strcmp(option, "grid") == 0 && !basis->gamma_only
                  && basis->npw > 0 && basis->nrxx > 0 && basis->nrxx == pelec->charge->nrxx;
#ifdef __MPI
            Parallel_Reduce::reduce_min(use);
#endif
        }
        grid->reset(pelec->charge, &ucell, use == 1);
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
