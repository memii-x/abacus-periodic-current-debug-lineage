#ifndef MODULE_RT_ACTUAL_MAP_DEFECT_PARALLEL_H
#define MODULE_RT_ACTUAL_MAP_DEFECT_PARALLEL_H

#include "actual_map_defect_step.h"
#include "source_base/matrix_block.h"

class Parallel_Orbitals;

namespace module_rt
{
// Supplied only on BLACS (0,0), not necessarily world rank zero. These are
// global dense column-major matrices. No material provider or history is owned
// here: the caller must supply the actual stage generator and its matching K.
struct ActualMapDefectParallelInput
{
    std::vector<std::complex<double>> coefficient_generator;
    std::vector<std::complex<double>> physical_defect;
    ActualMapFrames frames;
    double timestep_ha = 0.0;
    ActualMapDefectSettings settings;
};

struct ActualMapDefectParallelReport
{
    int iterations = 0;
    double closure_residual = 0.0;
    double endpoint_gram_error = 0.0;
    double max_cn_backward_error = 0.0;
    int full_cn_factorizations = 0;
    int small_factorizations = 0;
    int root_cholesky_checks = 0;
};

struct ActualMapDefectParallelResult
{
    // Owned coefficient-space C_right, in packed_layout.desc_wfc. Padding and
    // empty local shards contain zero sentinels. The report is identical on
    // every grid rank; no global dense endpoint is retained after returning.
    std::vector<std::complex<double>> coefficients;
    ActualMapDefectParallelReport report;
};

#ifdef __MPI
struct ActualMapDefectStageMatrices
{
    ModuleBase::MatrixBlock<std::complex<double>> left_overlap{};
    ModuleBase::MatrixBlock<std::complex<double>> stage_hamiltonian{};
    ModuleBase::MatrixBlock<std::complex<double>> stage_overlap{};
    ModuleBase::MatrixBlock<std::complex<double>> endpoint_overlap{};
};

// Caller-level enablement is collective and is distinct from root-only data.
// These helpers use the valid layout.blacs_ctxt, never a borrowed descriptor's
// potentially invalid context. They do not modify coefficients or history.
bool actual_map_defect_collective_enabled(const Parallel_Orbitals& layout, bool enabled);
void actual_map_defect_require_all(const Parallel_Orbitals& layout, bool valid, const char* message);
void validate_actual_map_defect_call(const Parallel_Orbitals& layout,
                                    int band_count,
                                    int basis_size,
                                    bool supported,
                                    bool has_midpoint,
                                    int print_matrix,
                                    const std::vector<int>& selected,
                                    const std::vector<double>& weights,
                                    double timestep_fs);

// Validate against the matrices actually used by the caller, not against a
// second reconstruction of its intended stage. Left overlap is the physical
// endpoint metric, not a previous S re-folded in the common propagation phase.
// Uses the supplied frame tolerance for R^2 and S*Lc=-i*H_Ry/2 checks. The dt
// conversion is explicit; no global INPUT is read. Dense validation is root-
// only, but every rank agrees on success before the caller can proceed.
// Precondition: the full layout has already passed
// validate_actual_map_defect_call. This helper validates the supplied blocks,
// frames and units; it is not a standalone full-layout validator.
void validate_actual_map_defect_stage(const Parallel_Orbitals& layout,
                                     int basis_size,
                                     const ActualMapDefectStageMatrices& matrices,
                                     double timestep_fs,
                                     const ActualMapDefectParallelInput* root_input);

// Exploratory CPU bridge for positive, equal-weight packed occupied states.
// All members of a valid common packed_layout.blacs_ctxt must call together;
// basis_size >= occupied_count > 0. No tensor/GPU or unequal-weight path is
// implied. Root receives a non-null input; every other rank passes nullptr.
// The packed RHS descriptor starts at BLACS (0,0). Empty local rows/columns
// are valid. left_coefficients must cover its active descriptor storage.
// Dense square/RHS and local storage extents must fit integer-count interfaces.
//
// Every call starts from the supplied left C, with Q_left=R_left*C_left, and
// returns C_right=R_right^-1*Q_right. There is no accumulated correction/history.
// Root validation/solve failures are reported collectively before scatter, and
// inputs are never modified. The caller publishes the owned result only after
// this function returns successfully.
//
// Units are Hartree atomic time, NOT fs: h=td_dt/AU_to_FS. To reproduce the
// existing CN stage, Lc=-(i/2)*S_stage^-1*H_stage(Ry). Frames must match that
// stage and the endpoint normalization metric; endpoint Lowdin is applied by
// the dense kernel. K=0 is CN+equal-weight Lowdin, subject to the dense kernel's
// frame/linear-solve validity checks. Nonzero K also needs a nonsingular
// corrected midpoint. No SCF closure or certified material error is inferred.
ActualMapDefectParallelResult actual_map_defect_packed_parallel(
    const Parallel_Orbitals& packed_layout,
    int basis_size,
    int occupied_count,
    const std::vector<std::complex<double>>& left_coefficients,
    const ActualMapDefectParallelInput* root_input);
#endif
}

#endif
