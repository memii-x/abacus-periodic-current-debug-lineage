#include "trial_plan.h"
#include "source_io/module_restart/td_generation.h"
#include "source_hamilt/module_gint/panel_response.h"
#include "source_io/module_ctrl/scf_output.h"
#include "zone_policy.h"
#include "native_restart_contract.h"

#include "source_estate/module_charge/direct_density.h"
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace module_rt
{
RunOption::RunOption(const char* key)
{
    const char* value = std::getenv(key);
    supplied_ = value != nullptr;
    if (supplied_) { value_ = value; }
}

ExecutionOptions::ExecutionOptions(const Input_para& input)
{
    ordinary = zone_policy::ordinary_grid(input);
    spatial = zone_policy::spatial_input(input);
    ordinary_soc = ModuleRT::ordinary_soc_layout(input);
    native_soc = ModuleRT::mobile_imaginary_rt(input) && ModuleRT::imaginary_rt_layout(input);
    const bool fixed = input.td_fixed_sewing_frame && input.fixed_atoms;
    const bool semilocal = zone_policy::semilocal_functional(input.dft_functional);
    mixing_supported = (ordinary || fixed) && input.calculation == "md" && input.esolver_type == "tddft"
        && input.device == "cpu" && input.precision == "double" && input.gint_precision == "double"
        && !input.imp_sol && !input.sc_mag_switch && input.td_stype == 2 && input.propagator == 3
        && input.td_orthonormalize && input.td_orthonormalize_every == 1 && !input.td_sewing_diagnostics
        && semilocal && !input.deepks_scf && !input.ocp
        && input.kpar == 1 && input.bndpar == 1 && input.scf_thr_type == 2
        && input.mixing_mode == "broyden" && input.mixing_restart == 0 && !input.mixing_tau;

    automatic = zone.is("auto");
    explicit_bank = std::getenv("ABACUS_RT_BANK") != nullptr;
    position_timing = std::getenv("ABACUS_RT_POS_PAIRS") != nullptr;
    post_trace = std::getenv("ABACUS_RT_ADJ") != nullptr;
    const RunOption trace("ABACUS_RT_FINAL_TRACE");
    final_trace = trace.is("1");
    const char* first = std::getenv("ABACUS_RT_PLATEAU_WFC_FIRST");
    const char* stride = std::getenv("ABACUS_RT_PLATEAU_WFC_STRIDE");
    plateau_first = first ? std::stoi(first) : -1;
    plateau_stride = stride ? std::stoi(stride) : 1;
    if (plateau_stride < 1) { throw std::invalid_argument("Plateau wavefunction stride must be positive"); }
    // A fresh ordinary DMR is completely overwritten by the first map.
    // The producer and the following geometry must agree on this fact.
    replace_dmr = automatic && spatial && input.nspin == 1 && !zone_policy::needs_matrix_output(input)
        && !input.mixing_dmr && !input.mixing_tau && input.symmetry == "-1"
        && !input.berry_phase && !input.ocp && !input.rdmft && !input.sc_mag_switch && !input.fixed_atoms;
    grid = grid_mode.get() != nullptr;
    slab = std::getenv("ABACUS_RT_SLAB") != nullptr;
    rho = std::getenv("ABACUS_RT_RHO") != nullptr;
    rhog = std::getenv("ABACUS_RT_RHOG") != nullptr;
    drift_trace = std::getenv("ABACUS_RT_DRIFT_TRACE") != nullptr;
    const char* wfc = std::getenv("ABACUS_RT_WFC");
    archive = wfc && std::strcmp(wfc, "tar") == 0;

    const auto motion = zone_policy::motion(true, automatic, predict.get());
    local_field_supported = automatic && spatial && input.nspin == 1
        && zone_policy::gaussian_smearing(input.smearing_method) && motion == zone_policy::Motion::Predict
        && !input.berry_phase && !input.scf_os_stop && !zone_policy::needs_matrix_output(input)
        && !custom_grid() && !rho;
}

void ElectronicStep::validate(int previous) const
{
    if (expected_step < 0 || previous != expected_step - 1 || index < 0 || index >= count
        || (final() && (defer_fixed || next_overwrites)))
    {
        throw std::logic_error("Invalid or repeated TD electronic arrival");
    }
}

EndpointReaders EndpointReaders::plan(const Input_para& input, const Step& step)
{
    EndpointReaders readers;
    readers.periodic = ModuleIO::td_output_due(step.q, input.out_freq_td);
    readers.final_substep = step.last;
    readers.two_spins = input.nspin == 2;
    readers.mobile_spinor = ModuleRT::mobile_imaginary_rt(input);
    readers.native_history = readers.mobile_spinor
        || (input.td_fixed_sewing_frame && (input.nspin == 4 || step.exchange));
    readers.replay = step.q == step.shift && (ModuleRT::native_fixed_frame_restart(input)
        || (readers.mobile_spinor && input.mdp.md_restart));
    readers.save_native = readers.native_history && readers.periodic;
    readers.onsite = ModuleRT::uses_onsite_u_endpoint(input);
    readers.capture_scc = input.td_sewing_diagnostics && input.cal_force;
    readers.native_scc = readers.native_history && input.cal_force && !readers.transient();
    readers.defer_fixed = step.defer && !step.last && step.q > 0 && readers.transient();
    readers.skip_host_dmk = step.next_overwrites && step.moving && !step.last && !step.response
        && !step.exchange && readers.transient() && !readers.periodic && input.out_freq_td > 0
        && input.nspin == 1 && !input.deepks_out_labels && !input.restart_save;

    // Ordinary PBE checkpoints restore the SCF input, not the native
    // spinor H/S. A replay must never schedule a replacement companion.
    if (step.q > 0 && step.moving && !step.exchange && !step.response
        && zone_policy::density_checkpoint(input))
    {
        const int stride = input.estep_per_md;
        const int interval = input.mdp.md_restartfreq;
        if (input.mdp.md_restart && step.q == step.shift)
        {
            readers.density = Density::Replay;
        }
        else if (readers.periodic && input.out_wfc_lcao == 2 && !input.out_app_flag
                 && stride > 0 && interval > 0 && step.q % stride == 0
                 && (step.q / stride) % interval == 0)
        {
            readers.density = Density::Save;
        }
    }
    return readers;
}

TrialVotes::TrialVotes()
{
    std::fill_n(veto, Count, 1);
}

void TrialVotes::offer(Candidate candidate, bool available)
{
    veto[candidate] = !available;
}

TrialPlan TrialPlan::resolve(const TrialVotes& votes)
{
    using V = TrialVotes;
    TrialPlan plan;
    const auto* veto = votes.veto;
    if (!veto[V::TimeSeed])
    {
        plan.mixer = Mixer::TimeSeed;
        if (!veto[V::MatchingSlab])
        {
            plan.interior = !veto[V::TwoInterior] ? 2 : !veto[V::OneInterior] ? 1 : 0;
        }
    }
    else if (!veto[V::HostTrials]) { plan.mixer = Mixer::HostTrials; }
    else if (!veto[V::ReuseDrift]) { plan.mixer = Mixer::ReuseDrift; }
    else if (!veto[V::Drift]) { plan.mixer = Mixer::Drift; }
    else if (!veto[V::Contracting]) { plan.mixer = Mixer::Contracting; }
    else if (!veto[V::Cumulative]) { plan.mixer = Mixer::Cumulative; }
    else if (!veto[V::RecycleChannels]) { plan.mixer = Mixer::RecycleChannels; }
    else if (!veto[V::Recycle]) { plan.mixer = Mixer::Recycle; }
    else if (!veto[V::Channels]) { plan.mixer = Mixer::Channels; }
    else if (!veto[V::Start]) { plan.mixer = Mixer::Start; }
    else if (!veto[V::Spectral]) { plan.mixer = Mixer::Spectral; }
    else if (!veto[V::Secant]) { plan.mixer = Mixer::Secant; }
    else if (!veto[V::Direct]) { plan.mixer = Mixer::Direct; }
    return plan;
}

bool TrialPlan::recycle() const
{
    return mixer == Mixer::Recycle || mixer == Mixer::RecycleChannels || mixer == Mixer::ReuseDrift;
}

bool TrialPlan::channels() const
{
    return contracting() || cumulative() || mixer == Mixer::Channels || mixer == Mixer::RecycleChannels;
}

const char* TrialPlan::name(int spin) const
{
    if (drift()) { return spin == 4 ? "drift_soc" : spin == 2 ? "drift_spin" : "drift"; }
    if (contracting()) { return "contracting"; }
    if (cumulative()) { return "cumulative"; }
    if (recycle()) { return channels() ? "recycle_channels" : "recycle"; }
    if (channels()) { return "channels"; }
    if (start()) { return "spectral_start"; }
    if (spectral()) { return "spectral"; }
    if (fit()) { return "secant"; }
    return direct() ? "direct" : host_trials() ? "host_trials" : "host";
}

FieldMode TrialPlan::local_field(bool advancing, bool anchor, bool panel, bool exact_exchange) const
{
    if (panel || exact_exchange) { return FieldMode::Off; }
    if (advancing && time_seed()) { return FieldMode::Advance; }
    return anchor ? FieldMode::Rebuild : FieldMode::Off;
}

TrialAction classify_trial(bool field, bool field_usable, bool panel, bool panel_complete)
{
    if (field) { return field_usable ? TrialAction::Field : TrialAction::Retry; }
    if (panel) { return panel_complete ? TrialAction::Panel : TrialAction::Retry; }
    return TrialAction::Full;
}

void TrialSchedule::reserve_readers(const Input_para& input, int limit)
{
    // The energy breakdown is due even without band and charge files.
    // The per-rank restart consumes rho on every completed iteration.
    const ModuleIO::ScfOutput output(input);
    first_reader = std::min(limit, output.first_report());
    if (input.restart_save) { first_reader = 1; }
#ifdef __MLALGO
    if (input.deepks_out_labels > 0 && input.deepks_out_freq_elec > 0)
    {
        first_reader = std::min(first_reader, input.deepks_out_freq_elec);
    }
#endif
}

bool TrialSchedule::preview(int iteration, int limit, bool fallback) const
{
    return ready && permits_proposal(iteration) && iteration < full_at && iteration < limit && !fallback;
}

Evaluation TrialSchedule::request(int iteration, int limit, bool fallback, bool field_ready) const
{
    if (preview(iteration, limit, fallback))
    {
        const bool panel = ModuleGint::PanelResponse::use_increment(iteration, limit, sequence);
        return panel ? Evaluation::Panel : Evaluation::Anchor;
    }
    if (field_ready && iteration == 1 && permits_proposal(iteration) && !fallback)
    {
        return Evaluation::Field;
    }
    return Evaluation::Full;
}

bool TrialSchedule::continue_after(const TrialPlan& plan, int iteration, double residual,
                                   double threshold, bool separate_history) const
{
    if (interior) { return zone_policy::interior_work(iteration, interior, residual, threshold); }
    if (separate_history) { return iteration == 1 && zone_policy::early_residual_trial(residual, threshold); }
    return plan.host_trials() ? zone_policy::host_trial(residual, threshold) : residual > threshold;
}

void TrialSchedule::advance(int iteration, bool more, bool early, bool second)
{
    if (interior && iteration == 1)
    {
        sequence = second;
        if (!sequence) { interior = 1; }
    }
    ready = more && !early;
    if (adaptive && more && early) { full_at = iteration + 1; }
}

module_charge::DirectDensity* TrialSchedule::update_for(
    TrialAction action, const TrialPlan& plan, module_charge::DirectDensity& regular,
    module_charge::DirectDensity& guess) const
{
    if (action == TrialAction::Retry) { throw std::logic_error("A rejected map cannot update the density"); }
    if (action == TrialAction::Field)
    {
        if (guess.permits_acceptance()) { throw std::logic_error("Missing isolated field guess"); }
        return &guess;
    }
    const bool sampled = action == TrialAction::Panel;
    if (sequence) { regular.set_sequence_proposal(sampled); }
    else { regular.set_proposal(sampled); }
    return sampled || plan.direct() ? &regular : nullptr;
}
} // namespace module_rt
