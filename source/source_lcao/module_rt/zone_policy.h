#ifndef MODULE_RT_ZONE_POLICY_H
#define MODULE_RT_ZONE_POLICY_H

#include <cstdlib>
#include <cstring>

namespace module_rt
{
namespace zone_policy
{
enum class Path { Host, Check, Feedback };
enum class Motion { Disabled, Exact, Predict };
enum class Reason { None, Frame, TrialDensity, Conflict, Layout, Occupations };

struct Decision
{
    Path path;
    Reason reason;
};

// The entries are summed across ranks before selecting a propagation path.
enum Vote { Host, Check, Feedback, Automatic, Invalid, Representatives, Full, Ordinary,
            TrialDensity, Conflict, Layout, Occupations, Count };

Decision select(const int (&votes)[Count]);
inline bool automatic()
{
    const char* mode = std::getenv("ABACUS_RT_ZONE");
    return mode && std::strcmp(mode, "auto") == 0;
}
Motion motion(bool moving, bool automatic_mode, const char* prediction);
const char* description(Reason reason);
} // namespace zone_policy
} // namespace module_rt

#endif
