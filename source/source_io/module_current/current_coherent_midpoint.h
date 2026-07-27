#ifndef CURRENT_COHERENT_MIDPOINT_H
#define CURRENT_COHERENT_MIDPOINT_H

#include "source_base/vector3.h"

#include <complex>

namespace ModuleIO
{
namespace CurrentCoherentMidpoint
{

inline bool is_enabled(const int out_current,
                       const bool out_current_k,
                       const int td_stype,
                       const bool output_components)
{
    return out_current == 1 && !out_current_k && td_stype == 2 && output_components;
}

inline std::complex<double> coefficient(const std::complex<double>& previous,
                                        const std::complex<double>& endpoint)
{
    return 0.5 * (previous + endpoint);
}

inline ModuleBase::Vector3<double> cartesian_vector_potential(
    const ModuleBase::Vector3<double>& previous,
    const ModuleBase::Vector3<double>& endpoint)
{
    return ModuleBase::Vector3<double>(0.5 * (previous.x + endpoint.x),
                                       0.5 * (previous.y + endpoint.y),
                                       0.5 * (previous.z + endpoint.z));
}

} // namespace CurrentCoherentMidpoint
} // namespace ModuleIO

#endif // CURRENT_COHERENT_MIDPOINT_H
