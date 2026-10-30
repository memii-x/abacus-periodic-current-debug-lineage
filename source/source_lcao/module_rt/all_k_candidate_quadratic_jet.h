#ifndef MODULE_RT_ALL_K_CANDIDATE_QUADRATIC_JET_H
#define MODULE_RT_ALL_K_CANDIDATE_QUADRATIC_JET_H

#include <array>
#include <complex>
#include <functional>
#include <vector>

class Parallel_Orbitals;
namespace ModuleBase { class matrix; }
namespace module_rt
{
using CandidateCoefficientBlocks = std::vector<std::vector<std::complex<double>>>;
// The map is synchronous, collective, quadratic, raw and uses frozen full wg.
// Its real output may be rho, or adjacent real/imag components of complex DMK.
// The evaluator validates k/layout metadata at the first (original C0) call.
using CandidateRawQuadraticMap = std::function<std::vector<double>(const CandidateCoefficientBlocks&)>;

struct CandidateQuadraticDiagnostics
{
    std::array<double, 3> coefficient_max{{0, 0, 0}};
    std::array<double, 2> raw_linf{{0, 0}};
    std::array<double, 2> reconstruction_linf{{0, 0}};
    std::array<double, 2> signal_fraction{{0, 0}};
    int evaluations = 0;
};
struct CandidateQuadraticJet
{
    std::vector<double> first;
    std::vector<double> second;
    // Units are those of the supplied evaluator. DMK diagnostics must not be
    // presented as real-density diagnostics; cancellation is still present.
    CandidateQuadraticDiagnostics diagnostics;
};

// Shared exact quadratic-polarization graph and conservative conditioning
// domain. Strict zero-wg columns alone are cleared in auxiliary probes;
// positive small weights are retained or the normal-double domain rejects.
// Nonzero restoration underflow, overflow and unknown output shape fail closed.
// Known inputs are checked collectively; arbitrary backend failure recovery is
// not promised. C2 denotes the actual second derivative of the supplied curve.
CandidateQuadraticJet evaluate_all_k_candidate_quadratic_jet(
    const Parallel_Orbitals& layout, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1,
    const CandidateCoefficientBlocks& c2, const CandidateRawQuadraticMap& evaluate);
}
#endif
