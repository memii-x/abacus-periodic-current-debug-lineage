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
}
#endif
