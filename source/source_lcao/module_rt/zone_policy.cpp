#include "zone_policy.h"

#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace module_rt
{
namespace zone_policy
{
bool automatic()
{
    const char* mode = std::getenv("ABACUS_RT_ZONE");
    return mode && std::strcmp(mode, "auto") == 0;
}

Motion motion(bool moving, bool automatic_mode, const char* prediction)
{
    if (!moving) { return Motion::Disabled; }
    if (!prediction)
    {
        return automatic_mode ? Motion::Predict : Motion::Disabled;
    }
    if (std::strcmp(prediction, "motion") == 0) { return Motion::Predict; }
    if (std::strcmp(prediction, "motion_exact") == 0
        || (automatic_mode && std::strcmp(prediction, "off") == 0))
    {
        return Motion::Exact;
    }
    return Motion::Disabled;
}

Decision select(const int (&votes)[Count])
{
    const int requests = (votes[Host] > 0) + (votes[Check] > 0)
                       + (votes[Feedback] > 0) + (votes[Automatic] > 0);
    const int frames = (votes[Representatives] > 0) + (votes[Full] > 0) + (votes[Ordinary] > 0);
    if (requests != 1 || votes[Invalid] || frames > 1)
    {
        throw std::invalid_argument("ABACUS_RT_ZONE requires one compatible CPU propagation mode");
    }
    if (votes[Automatic])
    {
        // The ordinary host path can still supply all trial observables.
        // A representative frame has separate reconstruction requirements.
        if (!votes[Ordinary]) { return {Path::Host, Reason::Frame}; }
        if (votes[TrialDensity]) { return {Path::Host, Reason::TrialDensity}; }
        if (votes[Conflict]) { return {Path::Host, Reason::Conflict}; }
        if (votes[Layout]) { return {Path::Host, Reason::Layout}; }
        if (votes[Occupations]) { return {Path::Host, Reason::Occupations}; }
        return {Path::Feedback, Reason::None};
    }
    if (votes[Check]) { return {Path::Check, Reason::None}; }
    if (votes[Feedback]) { return {Path::Feedback, Reason::None}; }
    return {Path::Host, Reason::None};
}

const char* description(Reason reason)
{
    switch (reason)
    {
    case Reason::None: return "compatible";
    case Reason::Frame: return "fixed_frame";
    case Reason::TrialDensity: return "trial_dmk";
    case Reason::Conflict: return "explicit_owner_fold_or_band_output";
    case Reason::Layout: return "incompatible_layout";
    case Reason::Occupations: return "unsupported_occupations";
    }
    throw std::logic_error("Unknown zone policy decision");
}
} // namespace zone_policy
} // namespace module_rt
