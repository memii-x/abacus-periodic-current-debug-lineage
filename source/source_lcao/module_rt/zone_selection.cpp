#include "zone_step.h"
#include "weighted_columns.h"
#ifdef __MPI
#include "band_energy.h"
#include "native_restart_contract.h"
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
bool inactive(const char* key)
{
    const char* value = std::getenv(key);
    return !value || !value[0] || std::string(value) == "off";
}

bool conflicting_request()
{
    return prints_band_energy_matrix() || !inactive("ABACUS_RT_K_OWNER") || !inactive("ABACUS_RT_FOLD");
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
    if (conflicting_request() || !supported_extent(layout)) { return false; }
    const int occupied = prefix(weights, 0, weights.nr);
    return ZoneWave::supports(layout, weights.nr, weights.nc, occupied);
}

// A readout can gather its own columns when the current endpoint was
// loaded from a checkpoint or when propagation did not transfer them.
bool ZoneStep::automatic_readout(const Input_para& input, const ModuleBase::matrix& weights,
                                 const Parallel_Orbitals& layout, const std::vector<int>& isk, Readout consumer)
{
    // The scalar overlap force and derivative trace both read each accepted
    // column's actual weight. Only the redistribution uses a common width.
    const bool scalar_force = consumer == Readout::Force && input.nspin == 1;
    const bool weighted_readout = input.nspin == 1
        && (input.smearing_method == "gaussian" || input.smearing_method == "gauss")
        && input.td_orthonormalize && input.td_orthonormalize_every == 1;
    if (input.esolver_type != "tddft" || !zone_policy::automatic() || input.device != "cpu"
        || input.td_stype != 2 || input.propagator != 3 || input.td_fixed_sewing_frame
        || input.td_kpoint_symmetry || input.gamma_only || input.cal_stress
        || input.td_orthonormalize_diagnostics || input.td_sewing_diagnostics
        || input.ocp || input.deepks_scf || input.deepks_out_labels
        || (!scalar_force && !weighted_readout && input.smearing_method != "fixed")
        || input.kpar != 1 || input.bndpar != 1 || input.dft_functional != "pbe")
    {
        return false;
    }
    if (input.nspin == 4)
    {
        return (ModuleRT::ordinary_soc_layout(input)
                || (ModuleRT::mobile_imaginary_rt(input) && ModuleRT::imaginary_rt_layout(input)))
            && permits_handoff(weights, layout);
    }
    if (input.dft_plus_u || conflicting_request() || !supported_extent(layout))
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

std::unique_ptr<ZoneStep> ZoneStep::request(int step, bool report, bool compatible, bool allow_native,
                                            bool needs_trial_dmk, Frame frame, int spins,
                                            const ModuleBase::matrix& weights, const Parallel_Orbitals& layout)
{
    namespace policy = zone_policy;
    const char* option = std::getenv("ABACUS_RT_ZONE");
    const std::string mode = option ? option : "off";
    const bool off = mode.empty() || mode == "off";
    const bool check = mode == "check";
    const bool feedback = mode == "feedback";
    const bool automatic = mode == "auto";

    // In check mode the host already constructs DMK on every trial.
    const bool native = feedback && allow_native && (!compatible || needs_trial_dmk);
    const bool representatives = frame == Frame::Representatives;
    const bool selected = !off && !native;
    const bool conflict = selected && conflicting_request();
    int votes[policy::Count] = {};
    votes[policy::Host] = off || native;
    votes[policy::Check] = check;
    votes[policy::Feedback] = feedback && !native;
    votes[policy::Automatic] = automatic;
    votes[policy::Representatives] = selected && representatives;
    votes[policy::Full] = selected && frame == Frame::Full;
    votes[policy::Ordinary] = selected && frame == Frame::None;
    votes[policy::Invalid] = selected && !automatic && (!compatible || conflict || !(check || feedback));
    if (automatic)
    {
        votes[policy::TrialDensity] = needs_trial_dmk;
        votes[policy::Conflict] = conflict;
        votes[policy::Layout] = !compatible;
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
    if (automatic && report)
    {
        const char* path = decision.path == policy::Path::Feedback ? "feedback" : "host";
        const char* representation = representatives ? "representatives" : (frame == Frame::Full ? "full" : "ordinary");
        std::cout << "RT_ZONE_AUTO path=" << path << " reason=" << policy::description(decision.reason)
                  << " frame=" << representation << " step=" << step << " k_rows=" << weights.nr
                  << (weighted && decision.path == policy::Path::Feedback ? " band_weights=per_k" : "") << '\n';
    }
    if (decision.path == policy::Path::Host)
    {
        if (native && step == 1)
        {
            const char* reason = needs_trial_dmk ? "trial DMK required" : "scalar layout or occupation";
            std::cout << "RT_ZONE using host propagation: " << reason << std::endl;
        }
        return nullptr;
    }
    // The interval cache holds physical operators, not fixed-frame operators.
    Reuse reuse = frame == Frame::None ? interval_mode(automatic) : Reuse::None;
    // A variable positive prefix can share folded overlap and left H.
    // Neither an equal-weight Lowdin series nor a padded right side applies.
    if (weighted && reuse != Reuse::None) { reuse = Reuse::Fold; }
    const bool compare = decision.path == policy::Path::Check;
    return std::unique_ptr<ZoneStep>(new ZoneStep(step, compare, reuse, representatives));
}

ZoneStep::Reuse ZoneStep::interval_mode(bool automatic)
{
    const char* setting = std::getenv("ABACUS_RT_INTERVAL");
    if (automatic && !setting) { setting = "planes_series"; }
    const std::string interval = setting ? setting : "";
    const bool fold = interval == "fold";
    const bool right = interval == "rhs";
    const bool full = interval.empty() || interval == "off";
    const bool series = interval == "series";
    const bool planes = interval == "planes";
    const bool both = interval == "planes_series";
    int choices[] = {full, fold, right, series, planes, both, !(full || fold || right || series || planes || both)};
    Parallel_Reduce::reduce_all(choices, 7);
    const Reuse modes[] = {Reuse::None, Reuse::Fold, Reuse::Right, Reuse::Series, Reuse::Plane, Reuse::Both};
    Reuse reuse = Reuse::None;
    int selected = 0;
    for (int i = 0; i < 6; ++i)
    {
        if (choices[i])
        {
            ++selected;
            reuse = modes[i];
        }
    }
    if (choices[6] || selected != 1)
    {
        throw std::invalid_argument("Inconsistent or unknown zone interval rule");
    }
    return reuse;
}
} // namespace module_rt
#endif
