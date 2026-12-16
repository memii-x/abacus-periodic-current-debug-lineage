#include "zone_step.h"
#ifdef __MPI
#include "band_energy.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include <cmath>
#include <cstdlib>
#include <iostream>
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

std::unique_ptr<ZoneStep> ZoneStep::request(int step, bool compatible, bool allow_native,
                                            bool needs_trial_dmk, Frame frame)
{
    const char* option = std::getenv("ABACUS_RT_ZONE");
    const std::string mode = option ? option : "off";
    const bool off = mode.empty() || mode == "off";
    const bool check = mode == "check";
    const bool feedback = mode == "feedback";

    // In check mode the host already constructs DMK on every trial.
    const bool native = feedback && allow_native && (!compatible || needs_trial_dmk);
    const bool allowed = off || native || (compatible && !prints_band_energy_matrix()
                                  && inactive("ABACUS_RT_K_OWNER") && inactive("ABACUS_RT_FOLD"));
    const bool representatives = frame == Frame::Representatives;
    const bool selected = !off && !native;
    int flags[] = {off || native, check, feedback && !native, !allowed || !(off || check || feedback),
                   selected && representatives, selected && !representatives};
    Parallel_Reduce::reduce_all(flags, 6);
    if (flags[3] || (flags[4] && flags[5]) || (flags[0] > 0) + (flags[1] > 0) + (flags[2] > 0) != 1)
    {
        throw std::invalid_argument("ABACUS_RT_ZONE requires one compatible CPU propagation mode");
    }
    if (off || native)
    {
        if (native && step == 1)
        {
            const char* reason = needs_trial_dmk ? "trial DMK required" : "scalar layout or occupation";
            std::cout << "RT_ZONE using host propagation: " << reason << std::endl;
        }
        return nullptr;
    }
    // The interval cache holds physical operators, not fixed-frame operators.
    const Reuse reuse = frame == Frame::None ? interval_mode() : Reuse::None;
    return std::unique_ptr<ZoneStep>(new ZoneStep(step, check, reuse, representatives));
}

ZoneStep::Reuse ZoneStep::interval_mode()
{
    const char* setting = std::getenv("ABACUS_RT_INTERVAL");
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
