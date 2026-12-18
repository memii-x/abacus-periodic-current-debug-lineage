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
// A supplied request, including "off", always takes priority. Callers
// still check the physical layout and collectively admit shared operations.
inline bool selected(const char* request, const char* name, bool implicit)
{
    return request ? std::strcmp(request, name) == 0 : implicit;
}

inline bool share_position(const char* request, bool moving, bool prepared, bool automatic_mode)
{
    // Manual sharing predates moving substeps. Only the automatic path
    // can consume a new position bank inside a just-prepared drift.
    return request ? !moving && std::strcmp(request, "shared") == 0
                   : automatic_mode && (!moving || prepared);
}
Motion motion(bool moving, bool automatic_mode, const char* prediction);
const char* description(Reason reason);
} // namespace zone_policy
} // namespace module_rt

#endif
