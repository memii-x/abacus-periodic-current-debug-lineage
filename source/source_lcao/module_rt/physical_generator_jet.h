#ifndef MODULE_RT_PHYSICAL_GENERATOR_JET_H
#define MODULE_RT_PHYSICAL_GENERATOR_JET_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
// True derivatives of U=R^-1 with respect to one common real parameter.
// Owned output; no Hamiltonian, SCF state, or physical-generator construction
// is required to obtain the geometry for a candidate-density direction.
struct InverseMetricRootJet
{
    std::array<std::vector<std::complex<double>>, 3> derivatives;
    std::array<double, 3> residuals;
};

// R0 must be positive Hermitian, R1/R2 Hermitian, and U0 its supplied inverse.
// root_second and derivatives[2] are true second derivatives, not Taylor coefficients.
// Checks shape, finiteness, positivity, and the differentiated R*U=I identities.
// No symmetry repair, normalization, input mutation, or B-dependent work occurs.
InverseMetricRootJet inverse_metric_root_jet(int basis_size,
    const std::vector<std::complex<double>>& root_value,
    const std::vector<std::complex<double>>& root_first,
    const std::vector<std::complex<double>>& root_second,
    const std::vector<std::complex<double>>& inverse_root,
    double tolerance);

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
// The same product-rule algebra also applies to a specified smooth directional
// B(t+s,Q+s*f0) path with geometric R(t+s). physical_derivatives[2] is then a
// path derivative, not the total second time derivative along the true solution;
// callers must keep that distinction in their packet and acceptance metadata.
PhysicalGeneratorJet physical_generator_jet(int basis_size,
    const std::array<std::vector<std::complex<double>>, 4>& root_derivatives,
    const std::vector<std::complex<double>>& inverse_root,
    const std::array<std::vector<std::complex<double>>, 3>& hamiltonian_derivatives_ha,
    double tolerance);
}

#endif
