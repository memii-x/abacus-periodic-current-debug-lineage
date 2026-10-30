#ifndef MODULE_RT_ALL_K_CANDIDATE_DENSITY_JET_H
#define MODULE_RT_ALL_K_CANDIDATE_DENSITY_JET_H

#include "all_k_candidate_density.h"
#include <array>

namespace module_rt
{
// Value-owned base and signed local valence-density derivatives. The borrowed
// PW/layout/cell/grid lifetime and fixed-S/A0 scope are those of the factory.
// Only base.charge carries the fixed rho_core; its first/second derivatives
// are ZERO, not copies of core. base Psi/DMK/DMR retain raw production values
// even when the requested policy normalizes the private real base density.
struct AllKCandidateDensityJet
{
    AllKCandidateDensity base;
    std::vector<double> rho1;
    std::vector<double> rho2;
    std::array<double, 3> raw_integrals{{0.0, 0.0, 0.0}};
    std::array<double, 3> final_integrals{{0.0, 0.0, 0.0}};
    std::array<double, 3> coefficient_max{{0.0, 0.0, 0.0}};
    // Raw signal versus absolute reconstruction terms. Tiny signal_fraction
    // flags cancellation; it does not certify relative accuracy.
    std::array<double, 2> raw_linf{{0.0, 0.0}};
    std::array<double, 2> reconstruction_linf{{0.0, 0.0}};
    std::array<double, 2> signal_fraction{{0.0, 0.0}};
    int raw_evaluations = 0;
};

// Finish an independently assembled RAW real-density jet once. This preserves
// native Psi/DMK/DMR and applies only the common density-policy chain, without
// global stream IO. The supplied direction vectors must match base's local PW.
// Precondition: a supported factory's raw base with live Charge/PW owners,
// not already finalized. This mutates only private real rho and is not an
// idempotent conversion to be repeatedly applied to an already-normalized jet.
void finalize_all_k_candidate_density_jet(
    AllKCandidateDensity& base, std::vector<double>& rho1, std::vector<double>& rho2,
    const UnitCell& cell, CandidateDensityPolicy policy, double target_nelec,
    std::array<double, 3>& raw_integrals, std::array<double, 3>& final_integrals);

// C(s)=C0+s*C1+s^2*C2/2: C2 and rho2 are actual SECOND derivatives.
// All k points, frozen full wg and the same fixed frame are supplied together.
// This is the full supplied joint list, with no star/sewing/charge symmetry
// recovery. An irreducible runtime list needs its existing recovery path.
// Every Q evaluation uses UnnormalizedCandidate. With Q the production
// quadratic C->rho map, rho1=Cross(C0,C1), rho2=2Q(C1)+Cross(C0,C2).
// Cross is the exact balanced polarization identity, not a finite difference
// along the quartic Q(C(s)). Max scales use WORLD real/imaginary components in
// strictly positive-wg columns. Zero-wg columns contribute nothing and are
// cleared only in auxiliary probes, not in inputs/base. Only a WORLD-exact
// zero contributing operand skips a pair. Auxiliary owners are released
// one at a time; the retained base is always evaluated at the original C0.
//
// Polarization has no step-size truncation, but still has subtraction roundoff.
// Signed products are restored by exponent scaling; nonfinite/underflowed
// nonzero recovery or nonfinite assembled jets are collectively rejected.
// Conditioned probes with nonzero weighted products outside the normal-double
// range are rejected, not truncated. This is a bounded conditioning domain,
// not a stability proof for all finite C/wg or allocation/backend exceptions.
// Legacy applies the full N/I chain to these shared raw jets, never separately
// to k contributions, directions, or auxiliary Q maps. It has the existing
// finite raw/target integral >0.1 domain and no global log-stream side effects.
AllKCandidateDensityJet build_all_k_candidate_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const std::vector<std::vector<std::complex<double>>>& c0,
    const std::vector<std::vector<std::complex<double>>>& c1,
    const std::vector<std::vector<std::complex<double>>>& c2,
    bool metric_is_fixed, const ModuleBase::Vector3<double>& a_ha,
    CandidateDensityPolicy policy, double target_nelec);
}
#endif
