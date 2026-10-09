#ifndef MODULE_RT_COMMON_PHASE_STAGE_JET_H
#define MODULE_RT_COMMON_PHASE_STAGE_JET_H

#include <complex>
#include <vector>

namespace module_rt
{
struct CommonPhaseStageInput
{
    // Global-dense column-major, same true-midpoint frame/time unit.
    std::vector<std::complex<double>> overlap;
    std::vector<std::complex<double>> inverse_overlap;
    std::vector<std::complex<double>> hamiltonian_ha;
    // alpha is ONLY the independent folding phase, not all physical A
    // dependencies inside saved HR. These are SUM_j Edot_j d/dalpha_j.
    std::vector<std::complex<double>> overlap_phase_shift;
    std::vector<std::complex<double>> hamiltonian_phase_shift;
    // Second TIME derivative of saved blocks folded at FROZEN alpha.
    // Includes explicit endpoint field curvature, e.g. Eddot B_E.
    // NOT the second derivative of the fully time-dependent folded B(t).
    std::vector<std::complex<double>> fixed_phase_hamiltonian_second_derivative;
};

struct CommonPhaseStageJet
{
    std::vector<std::complex<double>> coefficient_generator;
    std::vector<std::complex<double>> stage_quadratic_coefficient;
    double inverse_residual = 0.0;
};

// Fixed-ion reference for arithmetic endpoints refolded at their common
// A_s=(A_left+A_right)/2. L_s=L0+h^2 L2+O(h^4), Adot=-E, B in HARTREE.
// No physical derivative provider, SCF/history, INPUT or runtime wiring.
// Throws on invalid inputs/metric/inverse; never repairs or mutates input.
CommonPhaseStageJet common_phase_stage_jet(int basis_size,
    const CommonPhaseStageInput& input, double tolerance);
}

#endif
