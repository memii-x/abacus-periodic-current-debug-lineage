#ifndef ABACUS_PT_AFFINE_ACTION_JET_H
#define ABACUS_PT_AFFINE_ACTION_JET_H

#include <array>
#include <complex>
#include <vector>

namespace module_rt
{
enum class PtAffineActionPolicy
{
    StrictRawCompatible,
    GeneralAmbient
};

struct PtAffineActionSettings
{
    // Lower bound on LAPACK zpocon's estimated reciprocal 1-norm condition
    // number of G, not on its minimum eigenvalue or Cholesky diagonal.
    double minimum_rcond = 1.0e-12;
    double action_tolerance = 2.0e-12;
    double solve_tolerance = 2.0e-12;
    double horizontal_tolerance = 2.0e-12;
    PtAffineActionPolicy action_policy = PtAffineActionPolicy::StrictRawCompatible;
};

struct PtAffineActionReport
{
    PtAffineActionPolicy action_policy = PtAffineActionPolicy::StrictRawCompatible;
    int order = 0;
    int gram_factorizations = 0;
    int small_solves = 0;
    double gram_rcond = 0.0;
    // Only entries 0..order have been evaluated. Higher entries are unused.
    std::array<double, 3> action_absolute{{0.0, 0.0, 0.0}};
    std::array<double, 3> action_scaled{{0.0, 0.0, 0.0}};
    std::array<double, 3> solve_absolute{{0.0, 0.0, 0.0}};
    std::array<double, 3> solve_scaled{{0.0, 0.0, 0.0}};
    std::array<double, 3> horizontal_absolute{{0.0, 0.0, 0.0}};
    std::array<double, 3> horizontal_scaled{{0.0, 0.0, 0.0}};
};

struct PtAffineActionJet
{
    std::vector<std::complex<double>> value;
    // An empty first/second means NOT REQUESTED, not an evaluated zero jet.
    std::vector<std::complex<double>> first;
    std::vector<std::complex<double>> second;
    PtAffineActionReport report;
};

// Pure equal-occupation, fixed S=I PT geometry in a common physical frame.
// Column-major Q is full rank but is NOT normalized. With real affine parameter
// s, Q(s)=Q+sV and A(s)=F(s)Q(s), the caller supplies ACTUAL real Frechet
// derivatives A0=F0Q, A1=F1Q+F0V, A2=F2Q+2F1V. Q''=0: an acceleration
// contribution must not be added. All q-conjugate/time/field dependence of F
// belongs to the caller. StrictRawCompatible additionally requires raw moment
// anti-Hermiticity. GeneralAmbient instead accepts a general smooth ambient
// action and reports the same raw residuals. Neither policy certifies that the
// supplied jets came from a particular physical model; both retain all finite,
// full-rank, solve and projected horizontal-derivative checks.
//
// Returns derivatives of f=A-QK, G K=Q^dag A, G=Q^dag Q. G is factored once;
// solves are noncommutative ordered recurrences, with no explicit inverse,
// density normalization, output repair or horizontal projection of a later D.
// Caller may form a=f_t+f_q f, b=f_tt+2f_tq f+f_qq[f,f], Ja=f_q a and
// D=Ja/12-b/24 using the appropriate separate affine calls.
//
// Strict gates the original Mj+Mj^dag; General reports it without rejection.
// Both gate fresh G0Kj-Rj and the full COMPLEX derivative of Q^dag f=0.
// Scales divide by max(1,scale), after finite checks:
// action_j: 2 sum_i binomial(j,i)||Q^(i)||F ||A_(j-i)||F;
// solve_j: ||G0||F ||Kj||F + ||Rj||F;
// horizontal_j: sum_i binomial(j,i)||Q^(i)||F ||f_(j-i)||F,
// where Q^(0)=Q,Q^(1)=V,Q^(i>=2)=0. All outputs are owned. Failure throws.
PtAffineActionJet pt_affine_rhs(int basis_size, int occupied_count,
    const std::vector<std::complex<double>>& q,
    const std::vector<std::complex<double>>& action0,
    const PtAffineActionSettings& settings);

PtAffineActionJet pt_affine_first(int basis_size, int occupied_count,
    const std::vector<std::complex<double>>& q,
    const std::vector<std::complex<double>>& direction,
    const std::vector<std::complex<double>>& action0,
    const std::vector<std::complex<double>>& action1,
    const PtAffineActionSettings& settings);

PtAffineActionJet pt_affine_second(int basis_size, int occupied_count,
    const std::vector<std::complex<double>>& q,
    const std::vector<std::complex<double>>& direction,
    const std::vector<std::complex<double>>& action0,
    const std::vector<std::complex<double>>& action1,
    const std::vector<std::complex<double>>& action2,
    const PtAffineActionSettings& settings);
}
#endif
