#ifndef MODULE_RT_FIXED_ION_PHASE_JET_H
#define MODULE_RT_FIXED_ION_PHASE_JET_H

#include <array>
#include <complex>

namespace module_rt
{
// exp(i(kR_argument+A dot Rcart)), and first THREE TIME derivatives.
// A_dot=-E; Rcart already includes lattice scale. All field derivatives use
// the same time unit. This is only a fixed-ion/fixed-real-space-block phase
// primitive, not an HContainer/distributed folding or moving-ion provider.
std::array<std::complex<double>, 4> fixed_ion_phase_jet(
    double kR_argument,
    const std::array<double, 3>& displacement_cartesian,
    const std::array<double, 3>& vector_potential,
    const std::array<double, 3>& electric_field,
    const std::array<double, 3>& field_derivative,
    const std::array<double, 3>& field_second_derivative);
}

#endif
