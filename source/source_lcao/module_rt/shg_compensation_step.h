#ifndef MODULE_RT_SHG_COMPENSATION_STEP_H
#define MODULE_RT_SHG_COMPENSATION_STEP_H

#include "actual_map_defect_parallel.h"
#include "metric_root_jet.h"

#include <iosfwd>
#include <memory>

class Parallel_Orbitals;

namespace module_rt
{
struct AcceptedCurvatureFoldedJets;
struct ActualMapDefectCallerContext;
struct EndpointMatrices;
struct MidpointMatrices;

struct ShgCompensationPreparationSettings
{
    MetricRootJetSettings roots;
    double jet_tolerance = 1.0e-10;
    ActualMapDefectSettings solve;
};

// Owned iteration-local preparation. root_input exists only at the actual
// BLACS (0,0); no rank is selected through its world rank. Views are bound on
// demand, so moving this owner does not leave internal self-pointers behind.
// The borrowed layout must remain unchanged for the complete propagation call.
struct PreparedShgCompensationStep
{
    std::vector<std::complex<double>> stage_h_ry;
    std::vector<std::complex<double>> stage_s;
    std::vector<std::complex<double>> left_s;
    std::unique_ptr<ActualMapDefectParallelInput> root_input;
    ActualMapDefectParallelReport report;
#ifdef __MPI
    MidpointMatrices midpoint(const Parallel_Orbitals& layout);
    ActualMapDefectCallerContext context(const Parallel_Orbitals& layout);
#endif
};

// Pure global-dense, column-major exploratory arithmetic. H jets and their
// derivatives use Hartree/atomic time; the ACTUAL arithmetic stage H uses Ry.
// Its Lc is -i*S_stage^-1*H_stage_Ry/2, independently of the true-midpoint L0.
// K uses the true physical jets and the common-phase L2. S''' is required;
// H''' is unused. No SCF acceptance, history, derivative bounds or runtime
// enablement is inferred. Inputs are neither mutated nor symmetrized.
ActualMapDefectParallelInput prepare_shg_compensation_dense(
    int basis_size,
    const AcceptedCurvatureFoldedJets& dense_jets,
    const std::vector<std::complex<double>>& left_s,
    const std::vector<std::complex<double>>& stage_h_ry,
    const std::vector<std::complex<double>>& stage_s,
    const std::vector<std::complex<double>>& right_s,
    double timestep_ha,
    const ShgCompensationPreparationSettings& settings);

#ifdef __MPI
// All ranks of one valid layout.blacs_ctxt call together. Full H/S shards must
// be nonempty, unpadded column-major blocks, as in the CPU evolve_psi caller.
// Each previous pointer covers layout.nloc values in that same descriptor.
// current/previous are refolded at the common propagation phase. Physical
// left/right S must instead come from fixed SR at the explicit A_left/A_right;
// a common-phase S history cannot stand in for the physical left metric.
//
// Constructs the actual arithmetic H/S stage with half_Hmatrix exactly once,
// then gathers the supplied true jets and physical metrics at BLACS (0,0).
// Root algebra/allocation failures are rejected collectively before return.
// Bind midpoint()/context() on the returned owner immediately before the
// explicit evolve_psi call; the supplied midpoint bypasses further averaging
// and is rechecked there against the prepared frames/generator.
PreparedShgCompensationStep prepare_shg_compensation_step(
    const Parallel_Orbitals& layout,
    int band_count,
    int basis_size,
    const AcceptedCurvatureFoldedJets& local_jets,
    const EndpointMatrices& current_common_phase,
    const std::complex<double>* previous_h,
    const std::complex<double>* previous_s,
    const ModuleBase::MatrixBlock<std::complex<double>>& physical_left_s,
    const ModuleBase::MatrixBlock<std::complex<double>>& physical_right_s,
    double timestep_fs,
    const ShgCompensationPreparationSettings& settings,
    std::ofstream& log);
#endif
}

#endif
