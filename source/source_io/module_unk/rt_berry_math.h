#ifndef MODULE_IO_RT_BERRY_MATH_H
#define MODULE_IO_RT_BERRY_MATH_H

#include "source_base/vector3.h"
#include <cmath>
#include <complex>

namespace ModuleIO
{
inline std::complex<double> rt_berry_link_phase(const double bloch_angle, const double field_angle)
{
    const double angle = bloch_angle + field_angle;
    return {std::cos(angle), std::sin(angle)};
}

// Reduced phases multiply direct lattice vectors, not reciprocal directions.
inline ModuleBase::Vector3<double> rt_berry_cartesian(
    const double* phase, const ModuleBase::Vector3<double>* lattice, const double lat0, const double volume)
{
    ModuleBase::Vector3<double> result;
    for (int axis = 0; axis < 3; ++axis)
    {
        result += lattice[axis] * (phase[axis] * lat0 / volume);
    }
    return result;
}
}
#endif
