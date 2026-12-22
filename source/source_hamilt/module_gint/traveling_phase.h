#ifndef MODULE_GINT_TRAVELING_PHASE_H
#define MODULE_GINT_TRAVELING_PHASE_H
#include "source_base/vector3.h"
#include <array>
#include <complex>

namespace ModuleGint
{
struct TravelingRate
{
    ModuleBase::Vector3<double> velocity;
    ModuleBase::Vector3<double> acceleration;
    ModuleBase::Vector3<double> center_velocity;
    ModuleBase::Vector3<double> offset;
};

struct TravelingPhase
{
    std::complex<double> value;
    std::complex<double> increment;
    std::array<std::complex<double>, 3> gradient;
    std::complex<double> time_derivative;
};

// Full exponent and fixed-space derivatives; Hartree atomic units.
TravelingPhase traveling_phase(const ModuleBase::Vector3<double>& relative, const TravelingRate& rate);
}
#endif
