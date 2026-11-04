#ifndef MODULE_RT_NATIVE_RESTART_CONTRACT_H
#define MODULE_RT_NATIVE_RESTART_CONTRACT_H

#include "source_io/module_parameter/input_parameter.h"

#include <cctype>
#include <string>

namespace ModuleRT
{
// Native binary WFC/Restart_td IO is connected only for this fixed-ion,
// semilocal subset. Geometry and NC pseudopotentials are checked against the
// actual UnitCell at solver initialization, not guessed from input flags.
inline bool native_fixed_frame_io_supported(const Input_para& input)
{
    if (input.device != "cpu" || input.precision != "double" || input.gint_precision != "double"
        || input.basis_type != "lcao" || input.esolver_type != "tddft" || input.calculation != "md"
        || input.td_stype != 2 || !input.td_fixed_sewing_frame || input.nspin != 1
        || input.kpar != 1 || input.bndpar != 1 || input.symmetry != "1"
        || input.propagator != 3 || !input.td_orthonormalize || input.td_orthonormalize_every != 1
        || input.init_vecpot_file || input.init_chg != "atomic" || input.restart_load || input.restart_save
        || input.dft_plus_u || input.imp_sol || input.sc_mag_switch || input.deepks_scf || input.rdmft
        || input.cal_stress || input.ocp || input.lspinorb || input.noncolin
        || input.efield_flag || input.dip_cor_flag || input.gate_flag || input.assume_isolated != "none"
        || input.vdw_method != "none" || input.mdp.md_type == "npt" || input.mdp.md_type == "msst"
        || (input.chg_extrap != "none" && input.chg_extrap != "first-order"))
    {
        return false;
    }
    if (input.ks_solver != "genelpa" && input.ks_solver != "elpa"
        && input.ks_solver != "scalapack_gvx" && input.ks_solver != "lapack")
    {
        return false;
    }
    std::string functional = input.dft_functional;
    for (char& letter : functional)
    {
        letter = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));
    }
    return functional == "pbe" || functional == "pbesol" || functional == "lda"
        || functional == "pz" || functional == "pw";
}

inline bool native_fixed_frame_restart(const Input_para& input)
{
    return native_fixed_frame_io_supported(input) && input.mdp.md_restart
        && input.init_wfc == "file" && input.init_wfc_file_format == "binary";
}
}
#endif
