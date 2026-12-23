#ifndef MODULE_RT_SPINOR_POLICY_H
#define MODULE_RT_SPINOR_POLICY_H

namespace module_rt
{
namespace spinor_policy
{
// Narrow per-mechanism spinor gates. These helpers take only the live
// representation and operator facts each mechanism depends on, never an
// Input_para bundle, restart contract, or unrelated observable switch.

inline bool magnetized_spinor(int nspin, bool spin_orbit, bool noncollinear)
{
    return nspin == 4 && (spin_orbit || noncollinear);
}

// PauliGrid accelerates DM(R)->rho[0..3] and v_eff[0..3]->H_vl(R) on CPU fp64.
// Independent of functional names, Berry phase, Mulliken, DMK, current, and restarts.
inline bool pauli_grid(bool automatic, bool custom_grid, bool magnetized,
                       bool cpu_double, bool gamma_only,
                       bool exact_exchange, bool tau_operator)
{
    return automatic && !custom_grid && magnetized && cpu_double
        && !gamma_only && !exact_exchange && !tau_operator;
}

// Position matrix sharing between TD_pot_hybrid and out_current=2 on one geometry.
inline bool position_sharing(bool automatic, bool custom_position, bool magnetized,
                             bool complex_tr, bool even_block, bool gamma_only,
                             bool exact_exchange)
{
    return automatic && !custom_position && magnetized && complex_tr
        && even_block && !gamma_only && !exact_exchange;
}

// Fixed-geometry spinor DensityPredictor extrapolates closed state (DMR, rho[0..3]).
// Orthogonal to Berry phase, out_mul, out_dmk, out_wfc_lcao, out_current, and cal_force.
inline bool density_predictor(bool magnetized, int estep_max, bool split,
                              bool closed_scf_state, bool scf_os_stop,
                              int out_chg0, int out_pot0)
{
    return magnetized && !split && estep_max >= 4 && closed_scf_state
        && !scf_os_stop && out_chg0 != 2 && out_pot0 != 3;
}

// Ordinary full-BZ spinor ZoneStep propagation (CN + sHG + Lowdin occupied prefix).
// Independent of Berry phase, out_mul, out_dmk, out_wfc_lcao, out_current, and cal_force.
inline bool zone_propagation(bool magnetized, bool ordinary_full_bz, bool cpu_double,
                             bool shg_cn_ortho, bool fixed_occupations,
                             bool semilocal_closed_operator)
{
    return magnetized && ordinary_full_bz && cpu_double && shg_cn_ortho
        && fixed_occupations && semilocal_closed_operator;
}

// Spinor commutator current readout (out_current=2 via zone_readout).
// Independent of functional names, Berry phase, out_mul, out_dmk, and MD thermostat.
inline bool zone_readout(bool magnetized, bool complex_tr, bool column_major,
                         bool ordinary_full_bz, bool no_hubbard)
{
    return magnetized && complex_tr && column_major && ordinary_full_bz && no_hubbard;
}

// Per-step host DMK demand: only due output steps (out_freq_td==0 or periodic_due),
// final_substep (forces/next geometry), or checkpoint/DeepKS saves need host DMK.
inline bool host_dmk_due(int out_freq_td, bool periodic_due, bool out_mul, bool out_dmk,
                         bool deepks_labels, bool restart_save, bool transient,
                         bool final_substep)
{
    const bool ctrl_scf_due = (out_freq_td == 0) || periodic_due;
    return (ctrl_scf_due && (out_mul || out_dmk)) || deepks_labels || restart_save
        || !transient || final_substep;
}

inline bool defer_host_dmk(bool ordinary, bool fast_handoff, bool save_next,
                           bool current_ready_or_absent, bool dmk_needed)
{
    return ordinary && fast_handoff && save_next && current_ready_or_absent && !dmk_needed;
}
} // namespace spinor_policy
} // namespace module_rt

#endif
