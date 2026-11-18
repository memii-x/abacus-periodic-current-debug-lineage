#ifndef MODULE_RT_FROZEN_PT_MODEL_H
#define MODULE_RT_FROZEN_PT_MODEL_H

#include "pt_affine_action_jet.h"

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
using FrozenPtMatrix = std::vector<std::complex<double>>;

struct FrozenPtModelValue
{
    FrozenPtMatrix f;
    FrozenPtMatrix frozen_defect;
    FrozenPtMatrix defect;
    FrozenPtMatrix modified;
    PtAffineActionReport primal;
    PtAffineActionReport clock;
    PtAffineActionReport directional;
};

// Column-major common Euclidean frame; Q may have nonidentity full-rank Gram.
// source contains L,Ldot,Lddot from one frozen physical source, including its
// explicit field clock but no candidate-dependent Hxc response. For f=PT(LQ),
// D_L=(f_Q a)/12-b/24; correction is a supplied skew generator K, giving
// g_model=f-h^2(D_L+KQ). No density, history, MPI or acceptance is owned here.
// Source/correction matrices must be anti-Hermitian within the explicit bound.
FrozenPtModelValue evaluate_frozen_pt_model(
    int basis_size, int occupied_count, const FrozenPtMatrix& q,
    const std::array<FrozenPtMatrix,3>& source, const FrozenPtMatrix& correction,
    double h_au, const PtAffineActionSettings& affine, double generator_tolerance);

// Construct skew K with KQ=remainder for a Gram-tangent remainder. G^-1/2 is
// used only in this representation; Q is never orthonormalized or modified.
// Nontangent/rank-deficient input is rejected, not projected or regularized.
FrozenPtMatrix frozen_pt_remainder_generator(
    int basis_size, int occupied_count, const FrozenPtMatrix& q,
    const FrozenPtMatrix& remainder, double eigenvalue_floor, double tangent_tolerance);

struct PtSingleStageCorrection
{
    std::array<FrozenPtMatrix,3> static_source;
    FrozenPtMatrix remainder_generator;
};

// Match the complete defect at a converged predictor using its physical L.
PtSingleStageCorrection prepare_pt_single_stage_correction(
    int n, int m, const FrozenPtMatrix& midpoint, const FrozenPtMatrix& generator,
    const FrozenPtMatrix& full_defect, double h, const PtAffineActionSettings& affine,
    double generator_tolerance, double gram_floor, double tangent_tolerance);

// primal is the current self-consistent PBE velocity, including density feedback.
FrozenPtMatrix pt_single_stage_velocity(
    int n, int m, const FrozenPtMatrix& midpoint, const FrozenPtMatrix& primal,
    const PtSingleStageCorrection& correction, double h, const PtAffineActionSettings& affine,
    double generator_tolerance);
}
#endif
