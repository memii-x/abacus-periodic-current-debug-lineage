#ifndef ABACUS_MODULE_RT_K_OWNER_DENSE_H
#define ABACUS_MODULE_RT_K_OWNER_DENSE_H

#include <complex>
#include <vector>

namespace module_rt
{
// One private workspace per simultaneously active k. Inputs are unpacked,
// column-major spinor matrices with equal positive weights on the selected bands.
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
    // The optional read-only operands are [S_mid, S_arrival, H_left, C_left].
    void propagate_bound(double dt_au, double* energy_ry, const Scalar* fixed);
};
}
#endif
