#ifndef MODULE_RT_ZONE_POLICY_H
#define MODULE_RT_ZONE_POLICY_H

#include <cctype>
#include <cstdlib>
#include <cstring>
#include <string>

namespace module_rt
{
namespace zone_policy
{
enum class Path { Host, Check, Feedback };
enum class Motion { Disabled, Exact, Predict };
enum class Reuse { None, Fold, Right, Series, Plane, Both, Invalid };
Reuse interval_request(const char* setting, bool automatic);
const char* interval_name(Reuse mode);
enum class Reason { None, Frame, TrialDensity, Conflict, Operator, Layout, Occupations };

struct Decision
{
    Path path;
    Reason reason;
};

// The entries are summed across ranks before selecting a propagation path.
enum Vote { Host, Check, Feedback, Automatic, Invalid, Representatives, Full, Ordinary,
            TrialDensity, Conflict, Operator, Layout, Occupations, Weighted, Count };

inline std::string lower_ascii(std::string value)
{
    for (char& letter : value)
    {
        letter = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));
    }
    return value;
}

// Audited semilocal LDA/GGA functionals that share functional-independent
// propagation, grid, matrix, readout, prediction and fixed-frame contracts
// (no exact exchange, no meta-GGA tau, no density Laplacian, no PP fallback).
inline bool semilocal_functional(const std::string& dft_functional)
{
    const std::string functional = lower_ascii(dft_functional);
    return functional == "pbe" || functional == "pbesol" || functional == "lda"
        || functional == "pz" || functional == "pwlda";
}

// Live semilocal operator capability reported by XC_Functional (1=LDA, 2=GGA)
// without exact exchange, kinetic energy density (tau), density Laplacian, or
// tau mixing. Used by generic compute/grid/propagation/readout gates so
// equivalent XC names (e.g. PBE vs SLAPWPBXPBC or UPF-resolved defaults) take
// the same path while untagged checkpoints and PBE-specific formulas stay separate.
inline bool semilocal_operator(int func_type, bool exact_exchange, bool ked,
                               bool need_laplacian, bool mixing_tau)
{
    return (func_type == 1 || func_type == 2) && !exact_exchange
        && !ked && !need_laplacian && !mixing_tau;
}

// Static onsite DFT+U (dft_plus_u==1) projects DMR directly inside
// DFTU_onsite::contributeHR and never reads trial DMK in SCF or
// finish_dftu_lcao. Legacy dft_plus_u==2, occupation mixing, occ_mat_ctrl!=0,
// Yukawa screening, and U-ramping remain strictly excluded.
inline bool static_onsite_u(int dft_plus_u, bool yukawa, double uramping_eV,
                            int occ_mat_ctrl, bool mixing_dftu)
{
    return dft_plus_u == 1 && !yukawa && uramping_eV <= 0.0
        && occ_mat_ctrl == 0 && !mixing_dftu;
}

template<class Input>
bool hg_spinor_u(const Input& in)
{
    return in.nspin == 4 && in.dft_plus_u == 1
        && (in.scf_algorithm == "hg_it" || in.scf_algorithm == "hg_rt");
}

template<class Input>
bool hg_spinor_u_mixing_dmr(const Input& in)
{
    return hg_spinor_u(in) && in.mixing_restart > 0 && in.mixing_dmr;
}

Decision select(const int (&votes)[Count]);
inline bool automatic()
{
    const char* mode = std::getenv("ABACUS_RT_ZONE");
    return mode && std::strcmp(mode, "auto") == 0;
}
// Explicit symmetry chooses the representation, independently of MPI ownership.
template<class Input>
bool ordinary_grid(const Input& in)
{
    return !in.td_kpoint_symmetry && !in.td_fixed_sewing_frame;
}

template<class Input>
bool fixed_scalar(const Input& in)
{
    return in.td_fixed_sewing_frame && in.fixed_atoms && in.nspin == 1 && !in.dft_plus_u;
}

template<class Input>
bool automatic_frame(const Input& in)
{
    return fixed_scalar(in) && in.kpar == 1 && in.bndpar == 1
        && semilocal_functional(in.dft_functional) && !in.mixing_tau
        && in.smearing_method == "fixed" && !in.ocp && !in.td_sewing_diagnostics && !in.shg_imag_time
        && !in.cal_stress && in.td_orthonormalize_every == 1 && !in.deepks_scf;
}

template<class Input>
bool standard_grid_outputs(const Input& in)
{
    return in.out_pchg.empty() && in.out_wfc_norm.empty() && in.out_wfc_re_im.empty()
        && !in.out_ldos[0] && !in.out_mat_dh[0] && !in.out_mat_dh_vl[0]
        && !in.out_mat_dh_vh[0] && !in.out_mat_dh_vxc[0];
}

template<class Input>
bool needs_matrix_output(const Input& in)
{
    return in.out_hsk[0] || in.out_hsr[0] || in.out_dmk[0] || in.out_dmr[0] || in.out_dm_npz;
}

// The wave writer consumes columns. Only observers of the operator or
// the accepted full-grid endpoint can require a dense generation.
template<class Input>
bool scalar_endpoint(const Input& in, bool exact_exchange, bool response)
{
    return in.nspin == 1 && in.td_stype == 2 && semilocal_functional(in.dft_functional)
        && !in.dft_plus_u && !in.shg_imag_time && !in.deepks_scf && !in.berry_phase
        && !in.td_sewing_diagnostics && !exact_exchange && !response;
}

template<class Input>
bool fixed_current_endpoint(const Input& in, int current, bool per_k)
{
    return in.td_fixed_sewing_frame && in.fixed_atoms && in.device == "cpu" && current == 1 && !per_k;
}

enum class History { Dense, Scalar, Fixed };

template<class Input>
History history_layout(const Input& in, int current, bool per_k, int step)
{
    if (in.out_hsk[0] || in.out_hsr[0]) { return History::Dense; }
    if (fixed_current_endpoint(in, current, per_k)) { return History::Fixed; }
    if (!ordinary_grid(in)) { return History::Dense; }
    const bool writing = in.out_freq_td > 0 && step % in.out_freq_td == 0;
    return writing && needs_matrix_output(in) ? History::Dense : History::Scalar;
}

struct ScalarWork
{
    bool fixed_right;
    bool track_changes;
};

// Uniform active columns make 2 S_mid C_left reusable. The direct scalar
// backend has workspace for it. Keep the measured crossover for auto mode,
// independently of how H is communicated or whether tracking allocates.
inline ScalarWork scalar_work(bool uniform, bool direct, int local_k, int elements, bool automatic, bool explicit_bank)
{
    // An empty owner has no local right side to prepare. Its AO rows can
    // still contribute to H exchange, even when no local solve is needed.
    const bool worthwhile = automatic && elements >= 65536;
    const bool right = uniform && (direct || local_k == 0);
    return {right && worthwhile, direct && worthwhile && !explicit_bank};
}

// A scalar field must be large enough to pay for keeping three local
// matrices. This launch preference never inspects an observed residual.
inline bool local_field_budget(int points, double threshold, int steps, int iterations)
{
    return points >= 262144 && threshold > 1.e-7 && threshold <= 1.e-6 && steps >= 3 && iterations >= 3;
}

// The grid, restoration and force consumers share this input contract.
// Check per-step observers, validity of historical banks and layout locally.
template<class Input>
bool fixed_defaults(const Input& in)
{
    return automatic() && automatic_frame(in) && in.esolver_type == "tddft" && in.basis_type == "lcao"
        && in.calculation == "md" && in.mdp.md_type == "nve" && in.td_stype == 2 && in.propagator == 3
        && in.device == "cpu" && in.precision == "double" && in.gint_precision == "double"
        && in.td_orthonormalize && !in.td_orthonormalize_diagnostics && !in.imp_sol
        && !in.mixing_tau && !in.deepks_out_labels && standard_grid_outputs(in);
}

// A supplied request, including "off", always takes priority. Callers
// still check the physical layout and collectively admit shared operations.
inline bool selected(const char* request, const char* name, bool implicit)
{
    return request ? std::strcmp(request, name) == 0 : implicit;
}

// In the hybrid gauge the overlap term consumes the physical DMK.
inline bool unused_edm(int spin, bool stress)
{
    return spin == 1 || ((spin == 2 || spin == 4) && !stress);
}

inline bool gaussian_smearing(const std::string& method)
{
    return method == "gauss" || method == "gaussian";
}

// Non-negative smearing methods whose frozen RT weights can be validated
// directly against the live weight matrix (prefix / weighted_columns).
// Methfessel-Paxton (mp/methfessel-paxton/mp2) is excluded because it can
// produce negative occupation weights.
inline bool nonnegative_smearing(const std::string& method)
{
    const std::string name = lower_ascii(method);
    return name == "gauss" || name == "gaussian"
        || name == "fd" || name == "fermi-dirac"
        || name == "mv" || name == "cold" || name == "marzari-vanderbilt";
}

// The accepted weights, including fractional ones, are validated before
// each propagation. A ground-state calculation and a file can both supply them.
inline bool frozen_gaussian(const std::string& smearing, int spin, bool orthogonalize, bool captured)
{
    return spin == 1 && orthogonalize && captured && gaussian_smearing(smearing);
}

inline bool frozen_positive_smearing(const std::string& smearing, int spin, bool orthogonalize, bool captured)
{
    return spin == 1 && orthogonalize && captured && nonnegative_smearing(smearing);
}

inline bool host_trial_occupations(const std::string& smearing, bool split, bool frozen_drift)
{
    const bool fixed_split = split && smearing == "fixed";
    return fixed_split || frozen_drift;
}

// The physical and representation limits also apply when an RTD companion
// is read by the host propagator. Backend selection must not hide a file.
template<class Input>
bool spatial_input(const Input& in)
{
    return in.esolver_type == "tddft" && in.basis_type == "lcao" && in.calculation == "md"
        && in.mdp.md_type == "nve" && (in.nspin == 1 || in.nspin == 2) && in.td_stype == 2 && in.device == "cpu"
        && in.precision == "double" && in.gint_precision == "double"
        && semilocal_functional(in.dft_functional) && !in.mixing_tau
        && in.kpar == 1 && in.bndpar == 1 && !in.shg_imag_time && ordinary_grid(in)
        && !in.td_orthonormalize_diagnostics && !in.td_sewing_diagnostics
        && !in.dft_plus_u && !in.deepks_scf && !in.cal_stress && !in.imp_sol;
}

template<class Input>
bool spatial_layout(const Input& in)
{
    return spatial_input(in) && automatic();
}

// Moving-generation density checkpoints (RT_PBE_1 / Restart_density_*.bin)
// carry no functional tag in their headers; keep this persistence contract
// scoped to PBE until a functional-tagged checkpoint generation exists.
template<class Input>
bool density_checkpoint(const Input& in)
{
    const bool fixed = in.smearing_method == "fixed";
    const bool gaussian = gaussian_smearing(in.smearing_method);
    const bool supported = in.nspin == 1 ? fixed || gaussian : fixed && !in.noncolin && !in.lspinorb;
    return supported && spatial_input(in) && lower_ascii(in.dft_functional) == "pbe"
        && in.cal_force && in.symmetry == "-1"
        && !in.mixing_dmr && !in.mixing_tau && !in.ocp;
}

template<class Input>
bool spatial_defaults(const Input& in)
{
    return in.nspin == 1 && spatial_layout(in);
}

inline bool share_position(const char* request, bool moving, bool prepared, bool automatic_mode)
{
    // Manual sharing predates moving substeps. Only the automatic path
    // can consume a new position bank inside a just-prepared drift.
    return request ? !moving && std::strcmp(request, "shared") == 0
                   : automatic_mode && (!moving || prepared);
}
Motion motion(bool moving, bool automatic_mode, const char* prediction);
// In a loose scalar SCF the force correction can still resolve the
// residual. Keep the original mixer unless the user explicitly selects a fit.
inline bool conservative_fit(bool gaussian_seed, int spin, double threshold)
{
    return gaussian_seed || (spin == 1 && threshold > 1.e-8);
}

// Compare one dense complex AO block with one real grid field. This is a
// performance crossover only. Actual grid coverage is checked collectively.
inline bool prefer_grid_response(int orbitals, int points)
{
    return points > 0 && 8LL * orbitals * orbitals >= points;
}

// Schedule another low-cost proposal only while the preceding residual
// is well outside the convergence region. Acceptance itself uses scf_thr.
// The sampled update pays for one full anchor and the interpolation
// workspace. Try it only in the calibrated precision range on grids with
// at least 2 MiB per global real field. The last available trial stays full.
inline int interior_budget(int points, double threshold, int limit)
{
    if (points < 262144 || !(threshold >= 1.e-9 && threshold <= 1.e-8) || limit < 3)
    {
        return 0;
    }
    return limit >= 4 ? 2 : 1;
}

inline bool interior_work(int iteration, int budget, double residual, double threshold)
{
    if (iteration < 1 || iteration > budget || threshold <= 0.0) { return false; }
    // Allow the second full map to finish a short trajectory when the
    // first residual is already small. Re-evaluate after each proposal.
    const double reserve = iteration == 1 ? 80.0 : 20.0;
    return residual > reserve * threshold;
}

inline bool early_residual_trial(double residual, double threshold)
{
    // Reserve three orders of magnitude for a possible rapid reduction
    // on trial two. This affects the choice of work, never acceptance.
    return threshold > 0.0 && residual > 1000.0 * threshold;
}

inline bool host_trial(double residual, double threshold)
{
    return threshold > 0.0 && residual > 8.0 * threshold;
}

inline bool drift_fit(bool prepared, const char* scf, const char* prediction, bool conservative)
{
    return prepared && selected(scf, "drift", !conservative) && motion(true, true, prediction) == Motion::Predict;
}
const char* description(Reason reason);
} // namespace zone_policy
} // namespace module_rt

#endif
