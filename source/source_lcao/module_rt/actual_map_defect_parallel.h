#ifndef MODULE_RT_ACTUAL_MAP_DEFECT_PARALLEL_H
#define MODULE_RT_ACTUAL_MAP_DEFECT_PARALLEL_H

#include "actual_map_defect_step.h"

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
