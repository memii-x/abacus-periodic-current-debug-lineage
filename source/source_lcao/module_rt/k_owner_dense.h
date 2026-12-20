#ifndef ABACUS_MODULE_RT_K_OWNER_DENSE_H
#define ABACUS_MODULE_RT_K_OWNER_DENSE_H

#include <complex>
#include <vector>

namespace module_rt
{
// Immutable across the trial potentials of one electronic interval. S
// values can use a scalar spin block. The Hamiltonian is always full.
struct DenseInterval
{
    using Values = std::vector<std::complex<double>>;
    Values h_left;
    Values midpoint;
    Values arrival;
    Values right;
};

struct TrialHamiltonian
{
    std::complex<double>* stage;
    const std::complex<double>* arrival;
};

struct MetricResult
{
    double defect_squared = 0.0;
    bool used = false;
};

// One private workspace per simultaneously active k. Inputs are unpacked,
// column-major matrices. bands is the maximum active width.
struct DenseKWorkspace
{
    using Scalar = std::complex<double>;
    const int n;
    const int bands;
    std::vector<Scalar> input;
    std::vector<Scalar> result;
    std::vector<Scalar> rhs;
    std::vector<Scalar> tmp;
    std::vector<Scalar> gram;
    std::vector<int> pivots;

    DenseKWorkspace(int basis, int occupied);

    // The first two matrix slots are scratch after forming the CN operators.
    // No MPI, global wavefunction cursor, or shared solver diagnostics here.
    void propagate(double dt_au, double* energy_ry);
    // Use only the positive prefix. fixed is optional, has no cached RHS
    // and contains the same moving connection as the complete fold.
    void propagate_weighted(double dt_au, double* energy_ry, const Scalar* left,
                            const std::vector<double>& weights, const DenseInterval* fixed);
    // The optional read-only operands are [S_mid, S_arrival, H_left, C_left].
    void propagate_bound(double dt_au, double* energy_ry, const Scalar* fixed);

    // Read folded S, endpoint S, left H/S from slots 1,3,4,5 before reuse.
    void prepare_interval(const Scalar* left, bool fixed_right, DenseInterval& op) const;
    void propagate_interval(double dt_au, double* energy_ry, const Scalar* left, const DenseInterval& op);

    // stage is disposable. The arrival matrix and interval cache remain read-only.
    void propagate_interval(double dt_au, double* energy_ry, const Scalar* left, const DenseInterval& op,
                            const TrialHamiltonian& h, MetricResult* series);

  private:
    void advance(double dt_au, double* energy_ry, const Scalar* left_c, const Scalar* left_h,
                 const Scalar* midpoint, const Scalar* end_s, const Scalar* right,
                 const TrialHamiltonian& h, MetricResult* series,
                 const std::vector<double>* weights);
};
}
#endif
