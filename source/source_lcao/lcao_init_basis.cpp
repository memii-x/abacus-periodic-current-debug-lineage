#include "lcao_domain.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/parallel_comm.h"
#include "lcao_nonlocal_info.h"

namespace LCAO_domain
{

void init_basis_lcao(Parallel_Orbitals& pv,
        const double &onsite_radius,
        const double &lcao_ecut,
        const double &lcao_dk,
        const double &lcao_dr,
        const double &lcao_rmax,
        UnitCell& ucell,
        TwoCenterBundle& two_center_bundle,
        LCAO_Orbitals& orb
)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "init_basis_lcao");

    const int nlocal = PARAM.globalv.nlocal;

    // * reading the localized orbitals/projectors
    // * construct the interpolation tables.

    two_center_bundle.build_orb(ucell.ntype, ucell.orbital_fn.data(), PARAM.inp.orbital_dir);
    two_center_bundle.build_alpha(PARAM.globalv.deepks_setorb, &ucell.descriptor_file);
    two_center_bundle.build_orb_onsite(onsite_radius);
    // currently deepks only use one descriptor file, so cast bool to int is
    // fine

    // TODO Due to the omnipresence of LCAO_Orbitals, we still have to rely
    // on the old interface for now.
    two_center_bundle.to_LCAO_Orbitals(orb, lcao_ecut, lcao_dk, lcao_dr, lcao_rmax,
                                       PARAM.inp.out_element_info, PARAM.inp.cal_force);

    if (PARAM.inp.vnl_in_h)
    {
        auto* lcao_nl = new LCAONonlocalInfo();
        lcao_nl->setupNonlocal(ucell.ntype, ucell.atoms, GlobalV::ofs_running, orb,
                               PARAM.inp.basis_type, PARAM.inp.out_element_info,
                               PARAM.inp.lspinorb, PARAM.inp.nspin, GlobalV::MY_RANK);
        ucell.infoNL.reset(lcao_nl);
        two_center_bundle.build_beta(ucell.ntype, lcao_nl->get_nonlocal().get_Beta_data());
    }

#ifdef __FFT_TWO_CENTER
    two_center_bundle.tabulate();
#else
    two_center_bundle.tabulate(lcao_ecut, lcao_dk, lcao_dr, lcao_rmax);
#endif

    // setup_2d_division
#ifdef __MPI
    if (!pv.init_lcao_grid(nlocal, PARAM.inp.nbands, PARAM.inp.nb2d, PARAM.inp.nspin,
                           DIAG_WORLD, GlobalV::ofs_running, GlobalV::ofs_warning))
    {
        ModuleBase::WARNING_QUIT("init_basis_lcao",
            "Too few orbital or band blocks for the LCAO process grid. Use fewer MPI processes.");
    }
#else
    pv.set_serial(nlocal, nlocal);
    pv.nrow_bands = nlocal;
    pv.ncol_bands = PARAM.inp.nbands;
    // Zhang Xiaoyang enable the serial version of LCAO and recovered this function usage. 2024-07-06
#endif

    pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, nlocal);

    return;
}

}
