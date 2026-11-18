#ifndef MODULE_RT_ALL_K_CANDIDATE_STAGE_H
#define MODULE_RT_ALL_K_CANDIDATE_STAGE_H

#include "all_k_candidate_density.h"
#include "metric_root_jet.h"
#include "pt_affine_action_jet.h"
#include "source_base/matrix.h"
#include <array>
#include <functional>

namespace elecstate { class InputDensityPotentialSnapshot; }
namespace hamilt { struct ShgFieldCacheSnapshot; }

namespace module_rt
{
using CandidateStageMatrix = std::vector<std::complex<double>>;

// Read-only borrow bundle: caller keeps already frozen source owners live and
// unchanged throughout a collective evaluation. Neither labels nor pointer
// identities prove a synchronous production Href/rho/V capture by themselves.
// That producer binding remains the caller's responsibility. All supplied k
// form one complete joint density list; no star/sewing restoration is inferred.
struct FrozenAllKCandidateReference
{
    explicit FrozenAllKCandidateReference(CandidateDensityPolicy policy) : density_policy(policy) {}
    const Input_para* input = nullptr;
    const UnitCell* cell = nullptr;
    const ModuleGint::GintInfo* grid = nullptr;
    const Parallel_Orbitals* layout = nullptr;
    const elecstate::InputDensityPotentialSnapshot* source = nullptr;
    const hamilt::HContainer<double>* h_reference_ry = nullptr;
    const hamilt::HContainer<double>* overlap_r = nullptr;
    std::array<const hamilt::HContainer<double>*,3> field_connection{{nullptr,nullptr,nullptr}};
    const hamilt::ShgFieldCacheSnapshot* field_cache = nullptr;
    const void* captured_hr_source = nullptr;
    std::vector<ModuleBase::Vector3<double>> k_direct;
    ModuleBase::matrix full_weights;
    // Exactly all and only full_weights(k,band)>0, in the packed Q column order.
    // Equal positive weights within each k; different k weights are allowed.
    // Every k must have 0<selected_count<=basis_size; empty rows are rejected.
    std::vector<std::vector<int>> selected;
    CandidateDensityPolicy density_policy;
    double target_nelec = 0.0;
};

struct AllKCandidateStagePoint
{
    double time_ha = 0.0;
    ModuleBase::Vector3<double> vector_potential_ha{0,0,0};
    ModuleBase::Vector3<double> electric_field_ha{0,0,0};
    ModuleBase::Vector3<double> field_first_ha{0,0,0};
    ModuleBase::Vector3<double> field_second_ha{0,0,0};
};

struct AllKCandidateStageSettings
{
    MetricRootJetSettings metric;
    PtAffineActionSettings affine;
    double generator_tolerance = 1e-10;
    double consistency_tolerance = 1e-10;
    double tangent_tolerance = 1e-10;
};

struct AllKCandidateStageReport
{
    double primal_clock_density_residual = 0.0;
    double primal_fixed_density_residual = 0.0;
    double primal_clock_generator_residual = 0.0;
    double geometry_residual = 0.0;
    std::vector<double> defect_tangent_residual;
    std::vector<double> modified_tangent_residual;
    std::vector<PtAffineActionReport> primal_affine;
    std::vector<PtAffineActionReport> clock_affine;
    std::vector<PtAffineActionReport> fixed_time_affine;
    int matrix_replications = 0;
    int density_integrations = 0;
    int potential_integrations = 0;
};

struct AllKCandidateStageResult
{
    // Replicated global column-major n by selected_count(k) values. No repair,
    // normalization or projection of a/Ja/D occurs. modified=f-h_au^2*defect.
    std::vector<CandidateStageMatrix> f;
    std::vector<CandidateStageMatrix> a;
    std::vector<CandidateStageMatrix> b;
    std::vector<CandidateStageMatrix> ja;
    std::vector<CandidateStageMatrix> defect;
    std::vector<CandidateStageMatrix> modified;
    std::vector<MetricRootJet> metric;
    // Native full-NBands local band-major storage. Every unselected column is
    // ZERO. C2 is a true derivative along (t+s,Q+s*f), with Q2=0.
    std::vector<CandidateStageMatrix> full_c0;
    std::vector<CandidateStageMatrix> full_clock_c1;
    std::vector<CandidateStageMatrix> full_clock_c2;
    std::vector<CandidateStageMatrix> full_fixed_time_c1;
    // U1*Q+U0*(f-h^2*D). The clock jets ABOVE continue to use unmodified f.
    std::vector<CandidateStageMatrix> full_corrected_c1;
    AllKCandidateDensity density;
    AllKCandidateStageReport report;
};

#ifdef __MPI
// MPI-enabled CPU fp64 builtin-PBE/nspin1/NCPP, fixed ions/cell, same nonempty
// PW/Gint slabs, kpar=bndpar=1 and established full BLACS grid. Native H/S/D
// are DOUBLE, unshifted/unfolded R blocks. Existing complex production paths
// are not changed or silently routed into this exploratory evaluator.
//
// Every rank supplies the same full global Q replicas and metadata. Q is full
// rank but NOT normalized. Owner replication explicitly checks Q agreement;
// all density/PBE/Gint calls remain joint all-rank calls, never root callbacks.
// h_au>0; first_call_index reserves a bounded ordered range of gather tags.
// Both density policies are explicit and applied consistently to primal,
// clock and fixed-time paths, including the complete shared N/I derivative
// chain. The physical B0 retains actual E and Rdot*U in the fixed-time path.
//
// This evaluates one stage only: no nonlinear solve, INPUT, live Potential,
// accepted history or material acceptance. The returned full_c0 belongs to
// THIS candidate/time, not an endpoint. Form endpoint C only after Qplus and
// its right-time inverse root are supplied. Borrowed PW/grid/layout owners
// must outlive the returned private density. Known failures are collective
// before the next backend call; arbitrary allocation/backend recovery is not
// promised, and all caller-owned inputs remain unchanged.
AllKCandidateStageResult evaluate_all_k_candidate_stage(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const std::vector<CandidateStageMatrix>& global_q, double h_au,
    int first_call_index, const AllKCandidateStageSettings& settings);

// Same candidate-dependent PBE primal as the full stage, without its response jets.
using AllKCandidatePrimal = std::function<std::vector<CandidateStageMatrix>(
    const std::vector<CandidateStageMatrix>&)>;

// The borrowed reference must remain frozen for the callable's lifetime.
// Overlap factors depend only on this reference and point. Density and Hxc
// are recalculated even if a solver asks to verify the same midpoint twice.
AllKCandidatePrimal prepare_all_k_candidate_primal(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    double h_au, int first_call_index, const AllKCandidateStageSettings& settings);

// One full Hermitian orbital Hamiltonian (Hartree) per k in the common
// Q=S^(1/2) C frame. Each call reconstructs the PBE potential from all trial
// orbitals. Only the metric factors at this frozen time and reference are reused.
using AllKOrbitalHamiltonian = std::function<std::vector<CandidateStageMatrix>(
    const std::vector<CandidateStageMatrix>&)>;
AllKOrbitalHamiltonian prepare_all_k_orbital_hamiltonian(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    double h_au, int first_call_index, const AllKCandidateStageSettings& settings);

// Also retain L from this exact candidate for the implicit static-source defect.
AllKCandidateStageResult evaluate_all_k_candidate_anchor(
    const FrozenAllKCandidateReference& reference, const AllKCandidateStagePoint& point,
    const std::vector<CandidateStageMatrix>& q, double h_au, int first_call_index,
    const AllKCandidateStageSettings& settings, std::vector<CandidateStageMatrix>& generators);
#endif
}
#endif
