#ifndef LCAO_RT_FORCE_POLICY_H
#define LCAO_RT_FORCE_POLICY_H

#include "module_rt/zone_policy.h"
#include "source_io/module_parameter/input_parameter.h"

#include <cstring>
#include <stdexcept>

namespace LCAO_domain
{
// Defer errors until every rank has voted, including ranks with malformed input.
inline int raw_force_request(const char* value)
{
    if (!value || std::strcmp(value, "0") == 0) { return 0; }
    return std::strcmp(value, "1") == 0 ? 1 : -1;
}

struct RTForcePolicy
{
    bool keep_raw;
    bool remove_mean;
};

inline RTForcePolicy rt_force_policy(const Input_para& input, bool mobile, int lowest, int highest)
{
    if (lowest != highest || lowest < 0)
    {
        throw std::invalid_argument("ABACUS_RT_KEEP_RAW_FORCE must be 0 or 1 and agree across ranks");
    }
    if (lowest == 0) { return {false, !input.gate_flag && !input.efield_flag}; }
    if (input.fixed_atoms || !mobile || input.shg_imag_time || !module_rt::zone_policy::ordinary_grid(input))
    {
        throw std::invalid_argument("ABACUS_RT_KEEP_RAW_FORCE=1 requires ordinary mobile RT-MD");
    }
    return {true, false};
}

// The default can also keep the mean in an external field. Preserve the
// requested convention and its effective action independently.
inline int checkpoint_force_mode(const Input_para& input, const char* request)
{
    const int raw = raw_force_request(request);
    if (raw < 0) { return -1; }
    const auto policy = rt_force_policy(input, true, raw, raw);
    if (policy.keep_raw) { return 1; }
    return policy.remove_mean ? 0 : 2;
}
} // namespace LCAO_domain

#endif
