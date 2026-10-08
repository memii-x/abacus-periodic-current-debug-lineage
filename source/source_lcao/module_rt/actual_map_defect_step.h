#ifndef MODULE_RT_ACTUAL_MAP_DEFECT_STEP_H
#define MODULE_RT_ACTUAL_MAP_DEFECT_STEP_H

#include <complex>
#include <vector>

namespace module_rt
{
enum class ActualMapDefectSolver
{
    DenseReference,
    LowRank
};

struct ActualMapFrames
{
    std::vector<std::complex<double>> left_root;
    std::vector<std::complex<double>> left_inverse_root;
    std::vector<std::complex<double>> right_root;
    std::vector<std::complex<double>> right_inverse_root;
    std::vector<std::complex<double>> stage_root;
    std::vector<std::complex<double>> stage_inverse_root;
};

struct ActualMapDefectSettings
{
    ActualMapDefectSolver solver = ActualMapDefectSolver::DenseReference;
    int max_iterations = 200;
    double relative_tolerance = 2.0e-14;
    double relaxation = 0.5;
    double gram_floor = 1.0e-12;
    double gram_tolerance = 1.0e-10;
    double frame_tolerance = 1.0e-10;
    double linear_tolerance = 2.0e-12;
};

struct ActualMapDefectStep
{
    std::vector<std::complex<double>> endpoint;
    int iterations = 0;
    double closure_residual = 0.0;
    double endpoint_gram_error = 0.0;
    double max_cn_backward_error = 0.0;
    int full_cn_factorizations = 0;
    int small_factorizations = 0;
    int root_cholesky_checks = 0;
};

// Exploratory CPU/global-dense, column-major, equal packed occupied states.
// Input/output Q are physical orthonormal coordinates. Lc is the existing
// coefficient-space stage generator; K is the raw-map PHYSICAL cubic defect
// and need not be anti-Hermitian. Neither is silently symmetrized.
// Same raw map: normalize(Rright Cayley(h Lc) Rleft^-1 Qleft).
// Inject h^3 Rs^-1 X Rs inside that same coefficient Cayley, recomputing X
// from the corrected candidate midpoint until returned-endpoint closure.
// Root pairs must be finite, Hermitian positive, mutually inverse. Failed
// calls throw without modifying inputs/history; physical SCF is NOT solved.
ActualMapDefectStep actual_map_defect_step(
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left_q,
    const std::vector<std::complex<double>>& coefficient_generator,
    const std::vector<std::complex<double>>& physical_defect,
    const ActualMapFrames& frames,
    double timestep,
    const ActualMapDefectSettings& settings);
}

#endif
