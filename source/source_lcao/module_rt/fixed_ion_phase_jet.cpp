#include "fixed_ion_phase_jet.h"

#include <cmath>
#include <stdexcept>

namespace module_rt
{
std::array<std::complex<double>, 4> fixed_ion_phase_jet(
    const double kR_argument, const std::array<double, 3>& displacement,
    const std::array<double, 3>& a, const std::array<double, 3>& e,
    const std::array<double, 3>& edot, const std::array<double, 3>& eddot)
{
    double angle = kR_argument;
    double x = 0.0;
    double xdot = 0.0;
    double xddot = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(displacement[i]) || !std::isfinite(a[i]) || !std::isfinite(e[i])
            || !std::isfinite(edot[i]) || !std::isfinite(eddot[i]))
        {
            throw std::runtime_error("Nonfinite fixed-ion phase-jet input");
        }
        angle += a[i] * displacement[i];
        x += e[i] * displacement[i];
        xdot += edot[i] * displacement[i];
        xddot += eddot[i] * displacement[i];
    }
    if (!std::isfinite(angle) || !std::isfinite(x) || !std::isfinite(xdot) || !std::isfinite(xddot))
    {
        throw std::runtime_error("Fixed-ion phase-jet contraction overflow");
    }
    using Complex = std::complex<double>;
    const Complex phase = std::polar(1.0, angle);
    const Complex first(0.0, -x);
    const Complex second(-x * x, -xdot);
    const Complex third(-3 * x * xdot, x * x * x - xddot);
    const std::array<Complex, 4> result = {{phase, phase * first, phase * second, phase * third}};
    for (const Complex& value : result)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::runtime_error("Fixed-ion phase-jet derivative overflow");
        }
    }
    return result;
}
}
