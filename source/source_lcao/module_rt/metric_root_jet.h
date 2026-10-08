#ifndef MODULE_RT_METRIC_ROOT_JET_H
#define MODULE_RT_METRIC_ROOT_JET_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
struct MetricRootJetSettings
{
    double eigenvalue_floor = 1.0e-12;
    double hermitian_tolerance = 1.0e-10;
    double residual_tolerance = 1.0e-10;
};

struct MetricRootJet
{
    std::array<std::vector<std::complex<double>>, 4> derivatives;
    std::vector<std::complex<double>> inverse_root;
    std::array<double, 4> reconstruction_residuals;
    double inverse_residual = 0.0;
    int eigensolves = 0;
};

// Column-major global-dense pure reference. Input is S, Sdot, Sddot, S''' in
// one frame/time unit, NOT Taylor coefficients. One eigensolve, three Sylvester
// solves. Throws on invalid/non-Hermitian/indefinite input or reconstruction
// failure; never repairs inputs or infers physical derivative provenance.
MetricRootJet metric_root_jet(int basis_size,
    const std::array<std::vector<std::complex<double>>, 4>& overlap_derivatives,
    const MetricRootJetSettings& settings);
}

#endif
