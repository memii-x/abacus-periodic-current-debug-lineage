#ifndef MODULE_RT_PHYSICAL_GENERATOR_JET_H
#define MODULE_RT_PHYSICAL_GENERATOR_JET_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
struct PhysicalGeneratorJet
{
    std::array<std::vector<std::complex<double>>, 3> physical_derivatives;
    std::array<std::vector<std::complex<double>>, 3> inverse_root_derivatives;
    std::vector<std::complex<double>> coefficient_generator;
    std::array<double, 3> compatibility_residuals;
    std::array<double, 3> antihermitian_residuals;
    std::array<double, 3> inverse_derivative_residuals;
};

// Pure column-major global-dense reference. R[0..3] are positive-root true
// time jets; B[0..2] are TOTAL folded Hamiltonian true time jets in HARTREE,
// including the existing sHG connection. Same frame/time units throughout.
// F=-i R^-1 B R^-1+Rdot R^-1 and its first two derivatives.
// Checks continuous compatibility at all three time orders and F anti-Herm;
// throws without repairing or mutating input. Not an SCF/history provider.
PhysicalGeneratorJet physical_generator_jet(int basis_size,
    const std::array<std::vector<std::complex<double>>, 4>& root_derivatives,
    const std::vector<std::complex<double>>& inverse_root,
    const std::array<std::vector<std::complex<double>>, 3>& hamiltonian_derivatives_ha,
    double tolerance);
}

#endif
