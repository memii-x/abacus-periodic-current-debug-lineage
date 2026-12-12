#ifndef MODULE_RT_NATIVE_RESTART_CONTRACT_H
#define MODULE_RT_NATIVE_RESTART_CONTRACT_H

#include "source_io/module_parameter/input_parameter.h"

#include <cctype>
#include <string>

namespace ModuleRT
{
inline bool native_fixed_frame_charge_extrapolation_supported(const std::string& method)
{
    return method == "none" || method == "first-order" || method == "second-order";
}

inline bool static_onsite_u_supported(const Input_para& input)
{
    return input.dft_plus_u == 1 && input.td_stype == 2 && input.nspin == 4 && input.lspinorb
        && !input.yukawa_potential && input.uramping_eV <= 0.0 && input.occ_mat_ctrl == 0
        && !input.mixing_dftu && input.out_current != 1;
}

inline bool fixed_frame_onsite_dftu_supported(const Input_para& input)
{
    return input.td_fixed_sewing_frame && !input.cal_force && !input.mdp.dump_force
           && static_onsite_u_supported(input);
}

// The mobile seed path also supplies a full-zone DMR. Rebuild U at the
// accepted endpoint rather than carrying an SCF trial into the next MD step.
inline bool uses_onsite_u_endpoint(const Input_para& input)
{
    return fixed_frame_onsite_dftu_supported(input)
           || (input.shg_imag_time && !input.td_fixed_sewing_frame && static_onsite_u_supported(input));
}

inline bool native_lcao_io_layout(const Input_para& input)
{
    if (input.device != "cpu" || input.precision != "double" || input.gint_precision != "double"
        || input.basis_type != "lcao" || input.esolver_type != "tddft" || input.calculation != "md"
        || input.td_stype != 2 || (input.nspin != 1 && input.nspin != 4)
        || input.kpar != 1 || input.bndpar != 1
        || input.propagator != 3 || !input.td_orthonormalize || input.td_orthonormalize_every != 1
        || input.init_vecpot_file || input.init_chg != "atomic" || input.restart_load || input.restart_save
        || input.imp_sol || input.sc_mag_switch || input.deepks_scf || input.rdmft
        || input.cal_stress || input.ocp || (input.nspin == 1 && (input.lspinorb || input.noncolin))
        || input.efield_flag || input.dip_cor_flag || input.gate_flag || input.assume_isolated != "none"
        || input.vdw_method != "none" || input.mdp.md_type == "npt" || input.mdp.md_type == "msst"
        || !native_fixed_frame_charge_extrapolation_supported(input.chg_extrap))
    {
        return false;
    }
    if (input.ks_solver != "genelpa" && input.ks_solver != "elpa"
        && input.ks_solver != "scalapack_gvx" && input.ks_solver != "lapack")
    {
        return false;
    }
    return true;
}

inline bool native_fixed_frame_io_supported(const Input_para& input)
{
    if (!input.td_fixed_sewing_frame || input.symmetry != "1" || !native_lcao_io_layout(input)
        || (input.dft_plus_u && !fixed_frame_onsite_dftu_supported(input)))
    {
        return false;
    }
    std::string functional = input.dft_functional;
    for (char& letter : functional)
    {
        letter = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));
    }
    const bool semilocal = functional == "pbe" || functional == "pbesol" || functional == "lda"
        || functional == "pz" || functional == "pw";
    const bool hse = functional == "hse" && input.exx_real_number != "1"
        && !input.cal_force && !input.mdp.dump_force;
    return semilocal || (hse && !input.dft_plus_u);
}

inline bool native_fixed_frame_restart(const Input_para& input)
{
    return native_fixed_frame_io_supported(input) && input.mdp.md_restart
        && input.init_wfc == "file" && input.init_wfc_file_format == "binary";
}

// First-start WFC loading is independent of the fixed-frame H/S restart.
// A pulse is allowed only if the actual q=0 field still matches the seed.
inline bool native_imaginary_seed(const Input_para& input)
{
    if (!input.shg_imag_time || input.mdp.md_restart
        || input.init_wfc != "file" || input.init_wfc_file_format != "binary" || input.td_kpoint_symmetry
        || input.nspin != 4 || input.out_wfc_lcao != 2 || input.out_app_flag || input.out_freq_td <= 0
        || input.td_tstart != 0 || input.estep_per_md != 1 || input.td_tend < input.mdp.md_nstep - 1
        || !input.td_vext || input.td_ttype.empty())
    {
        return false;
    }
    if (input.td_fixed_sewing_frame)
    {
        if (!native_fixed_frame_io_supported(input)) { return false; }
    }
    else if (!native_lcao_io_layout(input) || input.symmetry != "-1" || input.fixed_atoms
             || !input.cal_force || input.mdp.md_type != "nve" || input.dft_functional != "pbe"
             || !static_onsite_u_supported(input))
    {
        return false;
    }
    std::size_t bias = 0;
    for (const int type : input.td_ttype)
    {
        if (type == 0) { continue; }
        if (type != 3 || bias >= input.td_heavi_t0.size()
            || input.td_heavi_t0[bias] <= input.mdp.md_nstep - 1)
        {
            return false;
        }
        ++bias;
    }
    return bias > 0 && bias == input.td_heavi_t0.size();
}

inline bool native_fixed_frame_imaginary_seed(const Input_para& input)
{
    return input.td_fixed_sewing_frame && native_imaginary_seed(input);
}
}
#endif
