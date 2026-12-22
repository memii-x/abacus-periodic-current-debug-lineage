#include "traveling_phase.h"
#include <cmath>

namespace ModuleGint
{
TravelingPhase traveling_phase(const ModuleBase::Vector3<double>& relative, const TravelingRate& rate)
{
    const double angle = rate.velocity * relative;
    const double sine = std::sin(0.5 * angle);
    TravelingPhase result;
    result.increment = std::complex<double>(-2.0 * sine * sine, std::sin(angle));
    result.value = std::complex<double>(1.0, 0.0) + result.increment;
    const std::complex<double> imaginary(0.0, 1.0);
    for (int d = 0; d < 3; ++d) { result.gradient[d] = imaginary * rate.velocity[d] * result.value; }
    const double derivative = rate.acceleration * relative - rate.velocity * rate.center_velocity;
    result.time_derivative = imaginary * derivative * result.value;
    return result;
}
}
