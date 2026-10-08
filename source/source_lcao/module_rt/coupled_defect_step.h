#ifndef MODULE_RT_COUPLED_DEFECT_STEP_H
#define MODULE_RT_COUPLED_DEFECT_STEP_H

#include <complex>
#include <vector>

namespace module_rt
{
enum class CoupledDefectSolver
{
    DenseReference,
    LowRank
};

struct CoupledDefectSettings
{
    CoupledDefectSolver solver = CoupledDefectSolver::DenseReference;
    int max_iterations = 200;
    double relative_tolerance = 2.0e-14;
    double relaxation = 0.5;
    double gram_floor = 1.0e-12;
    double gram_tolerance = 1.0e-10;
    double antihermitian_tolerance = 1.0e-10;
};

struct CoupledDefectStep
{
    std::vector<std::complex<double>> endpoint;
    int iterations = 0;
    double closure_residual = 0.0;
    double endpoint_gram_error = 0.0;
    int full_factorizations = 0;
    int small_factorizations = 0;
};

// Exploratory CPU/global-dense kernel. All matrices are column-major and in
// ONE ORTHONORMAL frame. Occupied columns are already packed, equally weighted,
// and orthonormal. L and K are anti-Hermitian. Moving-metric endpoint maps and
// the physical connection must be supplied by a future caller, not inferred.
// Failed solves throw without modifying any input or accepted history.
CoupledDefectStep coupled_defect_step(
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left,
    const std::vector<std::complex<double>>& generator,
    const std::vector<std::complex<double>>& defect,
    double timestep,
    const CoupledDefectSettings& settings);
}

#endif
