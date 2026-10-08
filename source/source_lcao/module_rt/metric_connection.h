#ifndef MODULE_RT_METRIC_CONNECTION_H
#define MODULE_RT_METRIC_CONNECTION_H

#include <complex>
#include <vector>

namespace module_rt
{
struct MetricConnectionSettings
{
    double eigenvalue_floor = 1.0e-12;
    double hermitian_tolerance = 1.0e-10;
    double residual_tolerance = 1.0e-10;
};

struct MetricConnection
{
    std::vector<std::complex<double>> root;
    std::vector<std::complex<double>> inverse_root;
    std::vector<std::complex<double>> root_derivative;
    std::vector<std::complex<double>> physical_generator;
    double smallest_eigenvalue = 0.0;
    double largest_eigenvalue = 0.0;
    double root_residual = 0.0;
    double sylvester_residual = 0.0;
    double compatibility_residual = 0.0;
    double antihermitian_residual = 0.0;
};

// Exploratory CPU/global-dense provider; column-major matrices. Input time
// derivatives and L_C use the SAME physical time unit and coordinate frame.
// R=S^(1/2), R Rdot+Rdot R=Sdot, F=R L_C R^-1+Rdot R^-1.
// Throws on invalid/incompatible data; never repairs F or mutates inputs.
// No INPUT/runtime caller, automatic differentiation or history ownership.
MetricConnection metric_connection(
    int basis_size,
    const std::vector<std::complex<double>>& metric,
    const std::vector<std::complex<double>>& metric_derivative,
    const std::vector<std::complex<double>>& coefficient_generator,
    const MetricConnectionSettings& settings);
}

#endif
