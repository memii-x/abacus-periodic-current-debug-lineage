#ifndef MODULE_RT_SHG_COMPENSATION_RUNTIME_H
#define MODULE_RT_SHG_COMPENSATION_RUNTIME_H

#include "shg_compensation_step.h"
#include "shg_curvature_provider.h"

#include <vector>

namespace ModuleBase { class matrix; }
namespace ModuleGint { class GintInfo; }

namespace module_rt
{
class OutputDensityHProbe;

struct ShgCompensationRuntimeSettings
{
    // Measured native NAO/R closure, never a certified error bound.
    double output_h_closure_limit = 0.0;
    ShgCompensationPreparationSettings preparation;
};

struct ShgCompensationRuntimeIteration
{
    CurvatureHistoryStamp stamp;
    int scf_iteration = 0;
    ModuleBase::Vector3<double> endpoint_field_ha;
    ModuleBase::Vector3<double> a_left_ha;
    ModuleBase::Vector3<double> a_right_ha;
    ShgCurvatureMidpoint midpoint;
    double timestep_fs = 0.0;
};

// Exploratory fixed-ion CPU/BLACS owner. Construction is PURELY LOCAL and may
// throw, including allocation before the constructor starts. The caller must
// catch local D-copy/object-construction failures and agree success on the grid
// before calling capture_trial. All subsequent mutating operations and view
// binding are collective on layout.blacs_ctxt; a valid common grid is a caller
// precondition. The first capture agrees the immutable configuration. No INPUT,
// solver, Hamiltonian, Gint or field-manager owner is retained. D/S values are
// copied; the layout must stay alive and immutable.
//
// GS0 and raw steps 1,2 seed three accepted nodes; compensation is required at
// every trial of step>=3. The caller captures Vtrial before constructing Htrial,
// then calls capture_trial after construction, using electronic rather than MD
// step numbers. Each propagation trial must start from the same accepted Psi.
//
// Every detected runtime failure is terminal on every grid rank. In particular,
// a distributed append failure may leave local histories different: there is no
// cross-rank rollback and this owner must never be reused after that failure.
template <typename TR>
class ShgCompensationRuntime
{
  public:
    ShgCompensationRuntime(
        const std::array<const hamilt::HContainer<TR>*, 3>& connection,
        const hamilt::HContainer<TR>& fixed_overlap,
        const Parallel_Orbitals& layout,
        int band_count,
        int basis_size,
        const std::vector<ModuleBase::Vector3<double>>& k_direct,
        const ModuleBase::Matrix3& lattice,
        double lattice_scale,
        const ShgCompensationRuntimeSettings& settings);
    ~ShgCompensationRuntime();
    ShgCompensationRuntime(const ShgCompensationRuntime&) = delete;
    ShgCompensationRuntime& operator=(const ShgCompensationRuntime&) = delete;
    ShgCompensationRuntime(ShgCompensationRuntime&&) = delete;
    ShgCompensationRuntime& operator=(ShgCompensationRuntime&&) = delete;

    void capture_trial(const hamilt::HContainer<TR>& trial_hamiltonian_ry,
                       const hamilt::HContainer<TR>& current_overlap,
                       const ShgCompensationRuntimeIteration& iteration);
    // Collective observer: every grid rank calls, including raw startup steps.
    bool active() const;
    // Narrow HR-complete sHG scope: current H/S are checked against private
    // Htrial/fixed SR refolded at (A_left+A_right)/2. The caller still supplies
    // previous_h/s from the accepted left endpoint at that SAME common phase;
    // this check does not replace raw history by measured output H or certify
    // Hk-only operator extensions. Two extra native folds are currently used.
    void prepare_k(int k_index,
                   const EndpointMatrices& current_common_phase,
                   const std::complex<double>* previous_h,
                   const std::complex<double>* previous_s,
                   const EndpointMatrices& physical_endpoint,
                   std::ofstream& log);

    // Bind only after every k owner is prepared. Owners and views remain fixed
    // until finish_iteration or the next capture_trial; complete Evolve first.
    const std::vector<MidpointMatrices>& midpoints();
    const std::vector<ActualMapDefectCallerContext>& contexts();

    // Uses the same private immutable Htrial for record_with_result and append.
    // A density-unconverged iteration returns false without measurement/append.
    // A valid measured closure above the limit also returns false, after its
    // measurement, without append or terminal state: the same electronic step
    // can capture its next SCF trial. Metadata/structure/nonfinite/resource
    // errors still throw collectively and are terminal. True means appended.
    bool finish_iteration(OutputDensityHProbe& probe,
                          const ModuleBase::matrix& output_potential,
                          const ModuleGint::GintInfo* grid,
                          int electronic_step,
                          int scf_iteration,
                          bool physical_converged);
    std::size_t history_size() const;
    // Collective observer; history_size() and failed() are local observers.
    CurvatureHistoryStamp accepted_stamp() const;
    // Collective observer after a successful finish_iteration(true). Returns
    // the actual latest measured metadata, never a cached or synthetic closure.
    MeasuredCurvatureAcceptance accepted_evidence() const;
    bool failed() const;

  private:
    struct State;
    const Parallel_Orbitals* layout_;
    std::unique_ptr<State> state_;
    void require_all(bool valid, const char* message) const;
    void agree_configuration();
    void bind_views();
};
}

#endif
