#ifndef MODULE_RT_ALL_K_CANDIDATE_PHASE_DENSITY_JET_H
#define MODULE_RT_ALL_K_CANDIDATE_PHASE_DENSITY_JET_H

#include "all_k_candidate_density.h"
#include "all_k_candidate_quadratic_jet.h"
#include "hybrid_translation_phase_jet.h"

namespace module_rt
{
using CandidateDmkBlocks = std::vector<std::vector<std::complex<double>>>;
enum class CandidatePhaseDensityOrder { First = 1, Second = 2 };

// Borrowed only within one candidate evaluation with unchanged grid/basis.
// raw_rho is the pre-normalization output paired with base's own DMR.
struct CandidatePrimalDensityView
{
    const AllKCandidateDensity* base = nullptr;
    const std::vector<double>* raw_rho = nullptr;
    const ModuleGint::GintInfo* grid = nullptr;
};

struct AllKCandidatePhaseDensityJet
{
    AllKCandidatePhaseDensityJet();
    ~AllKCandidatePhaseDensityJet();
    AllKCandidatePhaseDensityJet(AllKCandidatePhaseDensityJet&& other) noexcept;
    AllKCandidatePhaseDensityJet& operator=(AllKCandidatePhaseDensityJet&& other) noexcept;
    AllKCandidatePhaseDensityJet(const AllKCandidatePhaseDensityJet&) = delete;
    AllKCandidatePhaseDensityJet& operator=(const AllKCandidatePhaseDensityJet&) = delete;

    AllKCandidateDensity base;
    // All local k blocks retain complex conj-first column-major DMK until
    // phase folding. Real DMR derivatives are raw even for Legacy rho policy.
    std::array<CandidateDmkBlocks, 2> dmk_derivatives;
    std::array<std::unique_ptr<hamilt::HContainer<double>>, 2> dmr_derivatives;
    std::vector<double> rho1;
    std::vector<double> rho2;
    std::array<double, 3> raw_integrals{{0, 0, 0}};
    std::array<double, 3> final_integrals{{0, 0, 0}};
    HybridTranslationPhaseJet phases;
    // These bounds are in native DMK-component units, NOT real-rho units.
    CandidateQuadraticDiagnostics dmk_diagnostics;
    int phase_folds = 0;
    int gint_evaluations = 0;
    bool reused_primal_density = false;
};

// Actual finite-A PRIMAL graph only: private Psi/DMK, one complete-map fold,
// and one unnormalized Gint density. Then the explicit policy acts once on
// the real density. No coefficient derivatives or response evaluations are
// requested; only phase0 is consumed from the shared complete-map preparer.
AllKCandidateDensity build_all_k_candidate_phase_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& coefficients, const ModuleBase::Vector3<double>& a_ha,
    CandidateDensityPolicy policy, double target_nelec);

// The optional output receives raw rho BEFORE the requested normalization.
// Its storage and the returned density must remain unchanged while borrowed.
AllKCandidateDensity build_all_k_candidate_phase_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& coefficients, const ModuleBase::Vector3<double>& a_ha,
    CandidateDensityPolicy policy, double target_nelec, std::vector<double>* raw_rho);

// Given C(s)=C0+s*C1+s^2*C2/2 in the same native physical-coefficient frame
// as the supplied A path. The encoded -A'/ -A'' equal physical E/Edot only
// along a clock path; fixed-time directions use zero phase derivatives even
// when the Hamiltonian field value is nonzero. This consumes C jets; it does not construct
// U/Q packets, infer time layers, compute trajectory acceleration, or transport
// a moving metric. Those frame/stamp responsibilities remain with the caller.
// Fixed ions/cell, CPU fp64 NCPP/PBE, nspin=1, kpar=bndpar=1 only; all supplied
// k are combined with frozen full wg once. No symmetry/star reconstruction.
// Six complete-map scratch folds form D0p0, D1p0+D0p1 and
// D2p0+2D1p1+D0p2. Only then three Gint evaluations form real rho0/1/2.
// Optional Legacy normalization acts on the shared real jet afterward, never
// on DMK/DMR or an individual direction/k term. Core directions are zero.
// All output owners are independent; borrowed PW/grid/cell/layout outlive them.
// Known invalid input/map domains reject collectively before distributed work;
// general allocation/backend exception recovery is not claimed.
AllKCandidatePhaseDensityJet build_all_k_candidate_phase_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1,
    const CandidateCoefficientBlocks& c2, const HybridFieldJet& field,
    CandidateDensityPolicy policy, double target_nelec);

// All ranks request the same order. First returns rho0/rho1 and empty second
// derivatives. A reuse hint is consumed only after exact local DMR and raw
// payload checks pass on EVERY rank; otherwise all ranks run ordinary Gint.
// The borrowed hint is not retained. Returned Charge/DMR owners are independent.
AllKCandidatePhaseDensityJet build_all_k_candidate_phase_density_jet(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const CandidateCoefficientBlocks& c0, const CandidateCoefficientBlocks& c1,
    const CandidateCoefficientBlocks& c2, const HybridFieldJet& field,
    CandidateDensityPolicy policy, double target_nelec, CandidatePhaseDensityOrder order,
    const CandidatePrimalDensityView* primal);
}
#endif
