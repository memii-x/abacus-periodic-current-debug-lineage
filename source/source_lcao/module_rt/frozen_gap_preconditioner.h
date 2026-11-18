#ifndef MODULE_RT_FROZEN_GAP_PRECONDITIONER_H
#define MODULE_RT_FROZEN_GAP_PRECONDITIONER_H

#include <complex>
#include <vector>

namespace module_rt
{
// Pure frozen approximate inverse for the PT midpoint residual. Inputs use
// physical Euclidean coordinates and column-major storage. Q may have any
// positive full-rank Gram. H is a Hermitian frozen approximation only.
// No density, Hamiltonian, accepted orbitals or physical velocity is repaired.
class FrozenGapPreconditioner
{
  public:
    FrozenGapPreconditioner(int basis_size, int occupied_count,
        const std::vector<std::complex<double>>& hamiltonian,
        const std::vector<std::complex<double>>& left,
        double timestep, double gram_floor, double validation_tolerance);

    // Linear, local, MPI-free action on the original n by m endpoint-equation
    // update residual left+h*V-Y. A Cayley map residual must not be substituted.
    // Whiten by the fixed left Gram, transform to the H and occupied Rayleigh
    // eigenbases, divide by 1+i*h*gap*(1+h^2*gap^2/12)/2, and transform back.
    // The caller must test the original nonlinear equation after each proposal.
    std::vector<std::complex<double>> apply(
        const std::vector<std::complex<double>>& residual) const;
    // Preserve the occupied part of the whitened residual. Apply the spectral
    // inverse only between transverse projections in the fixed left frame.
    std::vector<std::complex<double>> apply_geometry_split(
        const std::vector<std::complex<double>>& residual) const;
    std::vector<std::complex<double>> apply_primal_geometry_split(
        const std::vector<std::complex<double>>& residual) const;
    double maximum_phase() const { return maximum_phase_; }

  private:
    std::vector<std::complex<double>> apply_whitened(
        const std::vector<std::complex<double>>& white, bool primal) const;
    std::vector<std::complex<double>> apply_split(
        const std::vector<std::complex<double>>& residual, bool primal) const;
    int basis_size_;
    int occupied_count_;
    double maximum_phase_ = 0.0;
    std::vector<std::complex<double>> full_vectors_;
    std::vector<std::complex<double>> occupied_vectors_;
    std::vector<std::complex<double>> gram_root_;
    std::vector<std::complex<double>> gram_inverse_root_;
    std::vector<std::complex<double>> orthonormal_left_;
    std::vector<std::complex<double>> inverse_denominator_;
    std::vector<double> gap_phase_;
};
}
#endif
