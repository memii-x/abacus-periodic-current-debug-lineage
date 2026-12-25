#include "zone_step.h"
#include "trial_plan.h"
#include "weighted_columns.h"
#ifdef __MPI
#include "band_energy.h"
#include "native_restart_contract.h"
#include "spinor_policy.h"
#include "zone_policy.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace module_rt
{
namespace
{
bool active(const RunOption& option)
{
    return option.get() && !option.is("") && !option.is("off");
}

bool conflicting_request(const RunOption& owner, const RunOption& fold)
{
    return prints_band_energy_matrix() || active(owner) || active(fold);
}

bool supported_extent(const Parallel_Orbitals& layout)
{
    const int n = layout.get_global_row_size();
    return n > 0 && n <= std::numeric_limits<int>::max() / 7 / n;
}
} // namespace

int ZoneStep::prefix(const ModuleBase::matrix& weights, int first, int nk)
{
    if (nk < 1 || first < 0 || first + nk > weights.nr || weights.nc < 1)
    {
        return 0;
    }
    int b = 0;
    while (b < weights.nc && weights(first, b) > 0)
    {
        ++b;
    }
    for (int k = first; k < first + nk; ++k)
    {
        for (int j = 0; j < weights.nc; ++j)
        {
            const double w = weights(k, j);
            if (!std::isfinite(w) || (j < b ? w <= 0 || w != weights(k, 0) : w != 0))
            {
                return 0;
            }
        }
    }
    return b;
}

bool ZoneStep::collinear_layout(int spins, const std::vector<int>& isk, const ModuleBase::matrix& weights)
{
    if ((spins != 1 && spins != 2) || weights.nr < spins || weights.nr % spins != 0
        || static_cast<int>(isk.size()) < weights.nr)
    {
        return false;
    }
    const int nk = weights.nr / spins;
    for (int spin = 0; spin < spins; ++spin)
    {
        if (!prefix(weights, spin * nk, nk))
        {
            return false;
        }
        for (int k = spin * nk; k < (spin + 1) * nk; ++k)
        {
            if (isk[k] != spin)
            {
                return false;
            }
        }
    }
    return true;
}

// This local check precedes the collective interval policy. An unavailable
// spinor owner must not discard the host's previous endpoint.
bool ZoneStep::permits_handoff(const ModuleBase::matrix& weights, const Parallel_Orbitals& layout)
{
    if (!supported_extent(layout)) { return false; }
    const int occupied = prefix(weights, 0, weights.nr);
    return ZoneWave::supports(layout, weights.nr, weights.nc, occupied);
}

// A readout can gather its own columns when the current endpoint was
// loaded from a checkpoint or when propagation did not transfer them.
bool ZoneStep::automatic_readout(const Input_para& input, const ModuleBase::matrix& weights,
                                 const Parallel_Orbitals& layout, const std::vector<int>& isk, Readout consumer,
                                 const bool exact_exchange, const bool tau, const bool semilocal_xc)
{
    // The non-TD host force driver has no TD solver context.
    const RunOption owner("ABACUS_RT_K_OWNER");
    const RunOption fold("ABACUS_RT_FOLD");
    return automatic_readout(input, weights, layout, isk, consumer, zone_policy::automatic(),
                             conflicting_request(owner, fold), exact_exchange, tau, semilocal_xc);
}

bool ZoneStep::automatic_readout(const Input_para& input, const ModuleBase::matrix& weights,
                                 const Parallel_Orbitals& layout, const std::vector<int>& isk,
                                 Readout consumer, const ExecutionOptions& options,
                                 const bool exact_exchange, const bool tau, const bool semilocal_xc)
{
    return automatic_readout(input, weights, layout, isk, consumer, options.automatic,
                             conflicting_request(options.k_owner, options.fold), exact_exchange, tau, semilocal_xc);
}

bool ZoneStep::automatic_readout(const Input_para& input, const ModuleBase::matrix& weights,
                                 const Parallel_Orbitals& layout, const std::vector<int>& isk,
                                 Readout consumer, bool automatic, bool conflict,
                                 const bool exact_exchange, const bool tau, const bool semilocal_xc)
{
    // The scalar overlap force and derivative trace both read each accepted
    // column's actual weight. Only the redistribution uses a common width.
    const bool scalar_force = consumer == Readout::Force && input.nspin == 1;
    const bool frozen_positive = zone_policy::nonnegative_smearing(input.smearing_method)
        && input.td_orthonormalize && input.td_orthonormalize_every == 1;
    const bool weighted_readout = input.nspin == 1 && frozen_positive;
    const bool operator_blocked = input.mixing_tau || exact_exchange || tau;
    if (input.esolver_type != "tddft" || !automatic || conflict || input.device != "cpu"
        || input.td_stype != 2 || input.propagator != 3 || input.td_fixed_sewing_frame
        || input.td_kpoint_symmetry || input.gamma_only || input.cal_stress
        || input.td_orthonormalize_diagnostics || input.td_sewing_diagnostics
        || input.ocp || input.deepks_scf || input.deepks_out_labels || operator_blocked
        || (!scalar_force && !frozen_positive && input.smearing_method != "fixed")
        || input.kpar != 1 || input.bndpar != 1)
    {
        return false;
    }
    const bool supported_u = !input.dft_plus_u
        || zone_policy::static_onsite_u(input.dft_plus_u, input.yukawa_potential,
                                        input.uramping_eV, input.occ_mat_ctrl, input.mixing_dftu);
    const bool spinor_hg_u = input.nspin == 4 && input.dft_plus_u == 1
        && (input.scf_algorithm == "hg_it" || input.scf_algorithm == "hg_rt");
    const bool spinor_hg_u_mixing_dmr = spinor_hg_u && input.mixing_restart > 0 && input.mixing_dmr;
    if (input.nspin == 4)
    {
        const bool spinor_basis = spinor_policy::spinor_wavefunction(input.nspin, input.lspinorb, input.noncolin);
        const bool ordinary_full_bz = !input.shg_imag_time && input.symmetry == "-1";
        const bool cpu_double = input.precision == "double" && input.gint_precision == "double";
        const bool shg_cn_ortho = input.basis_type == "lcao" && input.calculation == "md"
            && input.td_orthonormalize && input.td_orthonormalize_every == 1;
        const bool fixed_occupations = !input.ocp && (input.smearing_method == "fixed" || frozen_positive);
        const bool semilocal_closed = supported_u && !spinor_hg_u_mixing_dmr && !input.sc_mag_switch
            && !input.imp_sol && !input.rdmft && semilocal_xc;
        const bool ordinary_spinor = spinor_policy::zone_propagation(
            spinor_basis, ordinary_full_bz, cpu_double, shg_cn_ortho, fixed_occupations, semilocal_closed);
        return (ordinary_spinor
                || (ModuleRT::mobile_imaginary_rt(input) && ModuleRT::imaginary_rt_layout(input)))
            && permits_handoff(weights, layout);
    }
    if (!supported_u || !supported_extent(layout))
    {
        return false;
    }
    if (weighted_readout)
    {
        const int width = weighted_columns(weights, nullptr);
        return ZoneWave::supports(layout, weights.nr, weights.nc, width)
            && isk.size() >= static_cast<std::size_t>(weights.nr)
            && std::all_of(isk.begin(), isk.begin() + weights.nr, [](int s) { return s == 0; });
    }
    if (!collinear_layout(input.nspin, isk, weights)) { return false; }
    const int nk = weights.nr / input.nspin;
    for (int spin = 0; spin < input.nspin; ++spin)
    {
        const int occupied = prefix(weights, spin * nk, nk);
        if (!ZoneWave::supports(layout, nk, weights.nc, occupied)) { return false; }
    }
    return true;
}

namespace
{
using Request = ZoneStep::Request;
using Frame = ZoneStep::Frame;

Frame representation(const Request& facts)
{
    if (zone_policy::fixed_scalar(facts.input))
    {
        if (facts.input.td_kpoint_symmetry && !facts.identity && facts.complete_stars)
        {
            return Frame::Representatives;
        }
        if (facts.identity && !facts.input.td_kpoint_symmetry) { return Frame::Full; }
    }
    return Frame::None;
}

bool weighted_solver(const Request& facts)
{
    const auto& in = facts.input;
    const auto requested = zone_policy::interval_request(facts.options.interval.get(), false);
    const bool fold = requested == zone_policy::Reuse::None || requested == zone_policy::Reuse::Fold;
    return fold && facts.moving && in.estep_per_md > 1 && facts.options.automatic && facts.options.spatial
        && in.symmetry == "-1" && !in.ocp && in.td_orthonormalize_every == 1
        && zone_policy::frozen_positive_smearing(in.smearing_method, in.nspin, in.td_orthonormalize, facts.frozen)
        && facts.spin.size() >= static_cast<std::size_t>(facts.local_k)
        && std::all_of(facts.spin.begin(), facts.spin.begin() + facts.local_k, [](int spin) { return spin == 0; });
}

bool available(const Request& facts, Frame frame)
{
    const auto& in = facts.input;
    if (facts.exchange || facts.tau || in.mixing_tau || facts.dense_solver
        || in.td_orthonormalize_diagnostics || in.deepks_out_labels
        || facts.local_k != facts.total_k || !facts.column_major || !facts.field_ready)
    {
        return false;
    }
    const bool local = facts.local_k == facts.weights.nr;
    const bool supported_u = !in.dft_plus_u
        || zone_policy::static_onsite_u(in.dft_plus_u, in.yukawa_potential,
                                        in.uramping_eV, in.occ_mat_ctrl, in.mixing_dftu);
    const bool spinor_hg_u = in.nspin == 4 && in.dft_plus_u == 1
        && (in.scf_algorithm == "hg_it" || in.scf_algorithm == "hg_rt");
    const bool spinor_hg_u_mixing_dmr = spinor_hg_u && in.mixing_restart > 0 && in.mixing_dmr;
    if (!facts.scalar)
    {
        const bool spinor_basis = spinor_policy::spinor_wavefunction(in.nspin, in.lspinorb, in.noncolin);
        const bool ordinary_full_bz = facts.options.ordinary && !in.shg_imag_time && !in.gamma_only
            && in.symmetry == "-1" && in.kpar == 1 && in.bndpar == 1;
        const bool cpu_double = facts.cpu && in.precision == "double" && in.gint_precision == "double";
        const bool shg_cn_ortho = in.basis_type == "lcao" && in.esolver_type == "tddft"
            && in.calculation == "md" && in.td_stype == 2 && in.propagator == 3
            && facts.orthonormalize && in.td_orthonormalize_every == 1 && !in.td_sewing_diagnostics;
        const bool fixed_occupations = !in.ocp
            && (in.smearing_method == "fixed"
                || (zone_policy::nonnegative_smearing(in.smearing_method)
                    && facts.orthonormalize && facts.frozen));
        const bool semilocal_closed = supported_u && !spinor_hg_u_mixing_dmr && !in.deepks_scf && !in.sc_mag_switch
            && !in.cal_stress && !in.imp_sol && !in.rdmft
            && facts.semilocal_xc;
        const bool ordinary_spinor = spinor_policy::zone_propagation(
            spinor_basis, ordinary_full_bz, cpu_double, shg_cn_ortho, fixed_occupations, semilocal_closed);
        return (facts.options.native_soc && !spinor_hg_u_mixing_dmr) || (ordinary_spinor && local);
    }
    const bool fixed = frame != Frame::None && (!facts.options.automatic || zone_policy::automatic_frame(in));
    return facts.cpu && local && supported_u && in.propagator == 3 && facts.orthonormalize
        && (facts.options.ordinary || fixed)
        && (weighted_solver(facts) || ZoneStep::collinear_layout(in.nspin, facts.spin, facts.weights));
}
} // namespace

std::unique_ptr<ZoneStep> ZoneStep::request(ac::Result& owner, int step, const Request& facts,
                                            std::string& last_route)
{
    namespace policy = zone_policy;
    const auto& input = facts.input;
    const auto& weights = facts.weights;
    const auto& layout = facts.layout;
    const int spins = input.nspin;
    const Frame frame = representation(facts);
    const bool compatible = available(facts, frame);
    const bool allow_native = facts.scalar;
    // Legacy U, mixing_dmr-restarted spinor HG+U and DeePKS read DMK before accepted columns return.
    const bool spinor_hg_u = input.nspin == 4 && input.dft_plus_u == 1
        && (input.scf_algorithm == "hg_it" || input.scf_algorithm == "hg_rt");
    const bool spinor_hg_u_mixing_dmr = spinor_hg_u && input.mixing_restart > 0 && input.mixing_dmr;
    const bool needs_trial_dmk = (input.dft_plus_u == 2 && input.occ_mat_ctrl != 2)
        || spinor_hg_u_mixing_dmr || input.deepks_scf;
    const auto& options = facts.options;
    const char* option = options.zone.get();
    const std::string mode = option ? option : "off";
    const bool off = mode.empty() || mode == "off";
    const bool check = mode == "check";
    const bool feedback = mode == "feedback";
    const bool automatic = options.automatic;

    // In check mode the host already constructs DMK on every trial.
    const bool supported_u = !input.dft_plus_u
        || policy::static_onsite_u(input.dft_plus_u, input.yukawa_potential,
                                   input.uramping_eV, input.occ_mat_ctrl, input.mixing_dftu);
    const bool unsupported_u = input.dft_plus_u && !needs_trial_dmk && !supported_u
        && (facts.scalar || !ModuleRT::uses_onsite_u_endpoint(input));
    const bool operator_unsupported = facts.exchange || facts.tau || input.mixing_tau
        || unsupported_u || (!facts.scalar && !facts.semilocal_xc);
    const bool native = feedback && allow_native && (!compatible || needs_trial_dmk);
    const bool representatives = frame == Frame::Representatives;
    const bool selected = !off && !native;
    const bool conflict = selected && conflicting_request(options.k_owner, options.fold);
    int votes[policy::Count] = {};
    votes[policy::Host] = off || native;
    votes[policy::Check] = check;
    votes[policy::Feedback] = feedback && !native;
    votes[policy::Automatic] = automatic;
    votes[policy::Representatives] = selected && representatives;
    votes[policy::Full] = selected && frame == Frame::Full;
    votes[policy::Ordinary] = selected && frame == Frame::None;
    const bool invalid_manual_spinor = !facts.scalar && !permits_handoff(weights, layout);
    votes[policy::Invalid] = selected && !automatic
        && (!compatible || invalid_manual_spinor || conflict || !(check || feedback));
    if (automatic)
    {
        votes[policy::TrialDensity] = needs_trial_dmk;
        votes[policy::Conflict] = conflict;
        votes[policy::Operator] = operator_unsupported;
        votes[policy::Layout] = !compatible && !operator_unsupported;
        if (compatible)
        {
            const int channels = spins == 2 ? 2 : 1;
            const int nk = weights.nr / channels;
            votes[policy::Layout] = !supported_extent(layout) || weights.nr % channels != 0;
            for (int spin = 0; spin < channels; ++spin)
            {
                int occupied = prefix(weights, spin * nk, nk);
                if (!occupied && spins == 1 && frame == Frame::None)
                {
                    occupied = weighted_columns(weights, nullptr);
                    votes[policy::Weighted] = occupied > 0;
                }
                if (!occupied) { votes[policy::Occupations] = 1; }
                else if (!ZoneWave::supports(layout, nk, weights.nc, occupied)) { votes[policy::Layout] = 1; }
            }
        }
    }
    Parallel_Reduce::reduce_all(votes, policy::Count);
    const bool weighted = votes[policy::Weighted] > 0;
    if (weighted && votes[policy::Weighted] != votes[policy::Automatic]) { votes[policy::Layout] = 1; }
    const auto decision = policy::select(votes);
    // Report the effective path and fallback again when it changes.
    const char* path = decision.path == policy::Path::Feedback ? "feedback"
        : decision.path == policy::Path::Check ? "check" : "host";
    const char* basis = representatives ? "representatives" : (frame == Frame::Full ? "full" : "ordinary");
    const char* reason = policy::description(decision.reason);
    if (native)
    {
        reason = needs_trial_dmk ? "trial_dmk" : (operator_unsupported ? "unsupported_operator" : "incompatible_layout");
    }
    if (off) { reason = "disabled"; }
    const std::string route = std::string(path) + "/" + reason + "/" + basis + (weighted ? "/weighted" : "");
    if (last_route != route)
    {
        const char* event = automatic ? "RT_ZONE_AUTO" : "RT_ZONE_REQUEST";
        std::cout << event << " path=" << path << " reason=" << reason
                  << " frame=" << basis << " step=" << step << " k_rows=" << weights.nr
                  << (weighted && decision.path == policy::Path::Feedback ? " band_weights=per_k" : "") << '\n';
        last_route = route;
    }
    if (decision.path == policy::Path::Host)
    {
        return nullptr;
    }
    // The interval cache holds physical operators, not fixed-frame operators.
    Reuse reuse = frame == Frame::None ? interval_mode(options) : Reuse::None;
    // A variable positive prefix can share folded overlap and left H.
    // Neither an equal-weight Lowdin series nor a padded right side applies.
    if (weighted && reuse != Reuse::None) { reuse = Reuse::Fold; }
    const bool compare = decision.path == policy::Path::Check;
    const bool need_spinor_u = spinor_hg_u && supported_u && !spinor_hg_u_mixing_dmr;
    return std::unique_ptr<ZoneStep>(new ZoneStep(owner, options, step, compare, reuse, representatives, need_spinor_u));
}

ZoneStep::Reuse ZoneStep::interval_mode(const ExecutionOptions& options)
{
    const char* setting = options.interval.get();
    const auto requested = zone_policy::interval_request(setting, options.automatic);
    constexpr int invalid = static_cast<int>(Reuse::Invalid);
    int choices[invalid + 1] = {};
    choices[static_cast<int>(requested)] = 1;
    Parallel_Reduce::reduce_all(choices, invalid + 1);
    Reuse reuse = Reuse::None;
    int selected = 0;
    for (int i = 0; i < invalid; ++i)
    {
        if (choices[i])
        {
            ++selected;
            reuse = static_cast<Reuse>(i);
        }
    }
    if (choices[invalid] || selected != 1)
    {
        throw std::invalid_argument("Inconsistent or unknown zone interval rule");
    }
    return reuse;
}
} // namespace module_rt
#endif
