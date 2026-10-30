#ifndef MODULE_RT_ALL_K_CANDIDATE_DENSITY_H
#define MODULE_RT_ALL_K_CANDIDATE_DENSITY_H

#include "source_base/vector3.h"
#include <complex>
#include <memory>
#include <vector>

class Charge;
class Input_para;
class UnitCell;
class Parallel_Orbitals;
namespace ModuleBase { class matrix; }
namespace ModuleGint { class GintInfo; }
namespace hamilt { template <typename T> class HContainer; }
namespace module_dm { template <typename TK, typename TR> class DensityMatrix; }
namespace psi { template <typename T, typename Device> class Psi; }
namespace base_device { struct DEVICE_CPU; }

namespace module_rt
{
enum class CandidateDensityPolicy { UnnormalizedCandidate, LegacyNormalized };

// WORLD-uniform policy/target preflight; no density or stream state is changed.
void validate_candidate_density_policy(CandidateDensityPolicy policy, double target_nelec);

// Owned coefficient storage, DMK/DMR and real Charge. PW FFT, fixed-cell grid
// and Parallel_Orbitals are borrowed and must outlive this owner AND any
// downstream snapshot using it. No active Psi cursor, DM, Charge or history is
// aliased. The returned Psi's cursor belongs to this private object only.
struct AllKCandidateDensity
{
    AllKCandidateDensity();
    ~AllKCandidateDensity();
    AllKCandidateDensity(AllKCandidateDensity&& other) noexcept;
    AllKCandidateDensity& operator=(AllKCandidateDensity&& other) noexcept;
    AllKCandidateDensity(const AllKCandidateDensity&) = delete;
    AllKCandidateDensity& operator=(const AllKCandidateDensity&) = delete;

    std::unique_ptr<psi::Psi<std::complex<double>, base_device::DEVICE_CPU>> orbitals;
    std::unique_ptr<module_dm::DensityMatrix<std::complex<double>, double>> density;
    std::unique_ptr<Charge> charge;
    double raw_electron_count = 0.0;
    double final_electron_count = 0.0;
    double normalization_factor = 1.0;
};

// Exploratory CPU fp64 NCPP/PBE nspin=1 fixed-cell/fixed-metric A=0 gate.
// The bridge's existing WORLD/grid/layout/IJR support checks are reused before
// any distributed GEMM or Gint. Every WORLD rank supplies ALL k points in the
// same order, the same full global wg(nk,nbands), policy, target and frame.
// ALL means the entire supplied joint list, not automatic full-BZ recovery.
// No star/sewing/charge symmetrization is performed. Irreducible input needs
// its established recovery path; multiplicity weights alone do not supply it.
// wg ALREADY contains the complete occupation and k weights: it is used once
// by production dm_from_psi, never multiplied by a second wk or spin factor.
//
// coefficient_blocks[k] is a deep-copied local band-major block with
// layout.ncol_bands * layout.nrow complex entries, in production Psi storage.
// A valid established wavefunction descriptor on this orbital layout is
// required, with nonempty local basis and local band columns. Empty local
// band-column PBLAS paths have not been verified and are rejected collectively.
// The explicit metric_is_fixed assertion is a caller frame contract; the
// factory does not prove it from a single C or implement moving-S transport.
// Nonzero a_ha is rejected, not silently ignored. This is not an sHG/PT runtime.
//
// reference Charge supplies only the borrowed PW and copied real core. DMR is
// independently initialized from reference_hr's validated native R topology.
// Raw preserves its actual integral (including off-nelec/zero candidates).
// Legacy applies the production N/I(rho) formula only to private real rho,
// with finite raw/target integrals >0.1 (production sum_rho domain), without
// invoking its global warning-stream side effects. No clip/abs/mix is added.
// Neither policy orthogonalizes C or changes its occupations/DMK/DMR.
AllKCandidateDensity build_all_k_candidate_density(
    const Input_para& input, const UnitCell& cell, const Charge& reference_charge,
    const hamilt::HContainer<double>& reference_hr, const ModuleGint::GintInfo* grid,
    const Parallel_Orbitals& layout,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d, const ModuleBase::matrix& wg,
    const std::vector<std::vector<std::complex<double>>>& coefficient_blocks,
    bool metric_is_fixed, const ModuleBase::Vector3<double>& a_ha,
    CandidateDensityPolicy policy, double target_nelec);
}
#endif
