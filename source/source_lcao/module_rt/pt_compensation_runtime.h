#ifndef MODULE_RT_PT_COMPENSATION_RUNTIME_H
#define MODULE_RT_PT_COMPENSATION_RUNTIME_H

#include "all_k_candidate_stage.h"
#include "all_k_pt_midpoint.h"
#include "source_psi/psi.h"
#include <memory>

class Charge;
class K_Vectors;
class Parallel_Orbitals;
class UnitCell;
class Input_para;
namespace elecstate { class Potential; class TDFieldManager; }
namespace ModuleGint { class GintInfo; }
namespace hamilt { template<class TK,class TR> class HamiltLCAO; }

namespace module_rt
{
enum class PtCompensationEvaluation
{
    Full,
    AuditedModel,
    SingleStage,
    InteractionPicture,
    InteractionLobatto,
    InteractionLobattoPredict
};

struct PtCompensationRuntimeSettings
{
    explicit PtCompensationRuntimeSettings(CandidateDensityPolicy policy) : density_policy(policy) {}
    CandidateDensityPolicy density_policy;
    double source_hxc_tolerance = 1.0e-10;
    double output_h_closure_limit = 0.0; // Caller supplies a finite positive limit.
    PtCompensationEvaluation evaluation = PtCompensationEvaluation::Full;
    // Scaled local endpoint-increment difference, separate from inner/SCF gates.
    double model_stage_tolerance = 1.0e-9;
    int model_max_updates = 20;
    AllKCandidateStageSettings stage;
    AllKPtMidpointSettings midpoint;
};

struct PtCompensationIterationReport
{
    PtCompensationEvaluation evaluation = PtCompensationEvaluation::Full;
    int electronic_step = -1;
    int scf_iteration = 0;
    unsigned long long input_source_version = 0;
    unsigned long long accepted_source_version = 0;
    bool source_captured = false;
    bool seed = false;
    bool inner_solved = false;
    bool initial_guess_used = false;
    int initial_guess_iteration = 0;
    bool density_converged = false;
    bool output_h_available = false;
    bool ready_to_commit = false;
    double source_hxc_residual = 0.0;
    double output_h_residual = 0.0;
    double frozen_gap_maximum_phase = 0.0;
    double inner_map_tolerance = 0.0;
    double inner_equation_tolerance = 0.0;
    double inner_gram_tolerance = 0.0;
    // Absolute Cright^dag S(Aright) Cright - I, over all selected bands/k.
    // Diagnostic only; no normalization or endpoint-acceptance threshold.
    bool occupied_gram_measured = false;
    double occupied_gram_diagonal_max = 0.0;
    double occupied_gram_offdiagonal_max = 0.0;
    double occupied_gram_frobenius_max = 0.0;
    AllKCandidateStagePoint physical_midpoint;
    AllKCandidateStagePoint physical_right;
    AllKPtMidpointReport inner;
    PtAffineActionPolicy action_policy = PtAffineActionPolicy::StrictRawCompatible;
    // Per captured SCF iteration, cumulative across provider calls and all k.
    // Every rank owns the same counts; they must NOT be summed over MPI ranks.
    // Failed stages do not return a clock report. Their original exception is
    // retained; the maxima below cover only completed provider stage reports.
    unsigned long long provider_calls = 0;
    int predictor_stage_evaluations = 0;
    int interaction_startup_evaluations = 0;
    int interaction_left_sources = 0;
    int interaction_reference_step = -1;
    bool interaction_output_checked = false;
    int midpoint_pbe_evaluations = 0;
    int orbital_predictor_nodes = 0;
    double midpoint_input_residual = 0.0;
    AllKPtResidual midpoint_output_residual;
    double orbital_projection_step_bound = 0.0;
    unsigned long long provider_clock_report_calls = 0;
    unsigned long long full_stage_evaluations = 0;
    int model_updates = 0;
    int model_svd_factorizations = 0;
    int model_seed_step = -1;
    int model_seed_iteration = 0;
    bool model_full_checked = false;
    double model_stage_tolerance = 0.0;
    double model_stage_max_scaled = 0.0;
    double model_stage_joint_scaled = 0.0;
    std::array<double,3> clock_action_absolute_max{{0.0,0.0,0.0}};
    std::array<double,3> clock_action_scaled_max{{0.0,0.0,0.0}};
    // Number of provider calls with ANY k above the original Strict raw gate.
    std::array<unsigned long long,3> clock_strict_exceeded_calls{{0,0,0}};
};

#ifdef __MPI
// Exploratory MPI/CPU fp64, builtin PBE/NCPP/nspin1, full unreduced joint k
// list and nonempty same PW/Gint slabs only. Strictly positive full wg columns
// are all selected, including holes; positive weights are equal within each k.
// No occupation threshold, star reconstruction, Lowdin or legacy history is
// used. Real native H/S/D and a fixed ion/cell/basis are required. Actual atom
// positions/lattice/layout and fixed SR/D values are checked, not merely an
// epoch label. Borrowed input/cell/k/PW/layout owners stay live and immutable.
// A before_scf rebuild may replace Gint/Hamilt: each capture explicitly binds
// current_grid before any evaluation, discards old trial transients, and
// compares owned fixed geometry/SR/D values. The current grid then stays live
// and unchanged through finish/commit. No old Gint or Hamilt address is used
// as a cross-block geometry certificate. Arbitrary backend recovery is not promised.
//
// All mutating operations are WORLD collectives. A source capture uses the
// actual bound Potential/TD operator, refresh(true)->updateHk(0), then verifies
// input charge/potential and observed cache identity/field before retaining
// owned rho/core/V/H/S/D. It intentionally rebuilds active H, never active rho
// or V. Snapshot labels alone do not certify production source identity.
//
// GS0: capture before the ordinary KS solve; finish_output measures the REAL
// GS rho_out/Vout. Its rt_weights select only the future private seed from GS
// Psi; they never replace GS weights/density for this closure. GS active Psi
// is unchanged. RT arrivals start at step1 using the closed-interval arrival
// field queries. Every trial starts from the same accepted native Cleft.
//
// finish_output returns only a pending acceptance ticket. The caller must
// finish its ordinary stores successfully BEFORE commit_accepted's final
// owned-state swap. Ordinary store/Psi publication is not a general rollback
// transaction; any store failure is fatal and cannot authorize acceptance.
// Detected support/protocol failures in collective operations are terminal.
// A valid nonconverged SCF iteration or measured H residual above its limit
// may retry before the outer limit, without advancing accepted state/version.
// AuditedModel keeps its frozen source only within one electronic interval.
// Its K warm start comes from the previous same-step trial or the last accepted
// bundle, never from an uncommitted different step. Every final SCF candidate
// needs a fresh complete stage at its actual midpoint before a commit ticket.
class PtCompensationRuntime
{
  public:
    static std::unique_ptr<PtCompensationRuntime> create_collective(
        const Input_para& input, const UnitCell& cell, const K_Vectors& points,
        const Parallel_Orbitals& layout, const ModuleGint::GintInfo* grid,
        bool has_exx, unsigned long long initial_source_version,
        unsigned long long frame_epoch, const PtCompensationRuntimeSettings& settings);
    ~PtCompensationRuntime();
    PtCompensationRuntime(const PtCompensationRuntime&) = delete;
    PtCompensationRuntime& operator=(const PtCompensationRuntime&) = delete;
    PtCompensationRuntime(PtCompensationRuntime&&) = delete;
    PtCompensationRuntime& operator=(PtCompensationRuntime&&) = delete;

    void capture_iteration(const Charge& input_charge, const elecstate::Potential& potential,
        hamilt::HamiltLCAO<std::complex<double>,double>& hamiltonian,
        const elecstate::TDFieldManager& fields, const ModuleGint::GintInfo* current_grid,
        int electronic_step, int scf_iteration);
    const PtCompensationIterationReport& solve_arrival(const ModuleBase::matrix& current_rt_weights);

    // Validate all targets before writing. RT copies ALL coefficient columns:
    // unselected C=0, selected C=Cright at the true Aright. Only selected ekb
    // entries are overwritten, with Re diag(Cright^dag Hright_Ry Cright), no
    // Gram denominator or PT generator. Three-index Psi access preserves its
    // cursor. finish_output checks exact full-Psi equality with this pending C.
    void publish_trial(psi::Psi<std::complex<double>>& full_state, ModuleBase::matrix& ekb_ry) const;
    bool finish_output(const Charge& output_charge, const elecstate::Potential& output_potential,
        const psi::Psi<std::complex<double>>& full_state, const ModuleBase::matrix& rt_weights,
        bool density_converged, bool oscillating, int max_iterations);
    unsigned long long commit_accepted(int electronic_step, int scf_iteration);
    void require_accepted_step(int electronic_step) const;

    // Local observers have no hidden collectives or acceptance side effects.
    const PtCompensationIterationReport& report() const;
    unsigned long long accepted_source_version() const;
    int accepted_step() const;
    bool failed() const;

  private:
    PtCompensationRuntime();
    struct State;
    std::unique_ptr<State> state_;
};
#endif
}
#endif
