#ifndef MODULE_RT_INTERACTION_PICTURE_STEP_H
#define MODULE_RT_INTERACTION_PICTURE_STEP_H

#include <complex>
#include <memory>
#include <vector>

namespace module_rt
{

enum class InteractionSourceRule
{
    LinearEndpoints,        // nodes 0, 1
    QuadraticWithMidpoint,  // nodes 0, 1/2, 1
    QuadraticHistory,       // nodes -1, 0, 1
    CubicHistory            // nodes -2, -1, 0, 1
};

// Column-major physical Hamiltonians (Hartree), in the same orthonormal frame.
// This immutable basis and its oscillatory interpolation weights can be shared
// by several adjacent equal timesteps. A scalar trace only changes orbital phase.
class InteractionPictureBasis
{
  public:
    InteractionPictureBasis(int n, double timestep_au, const std::vector<std::complex<double>>& reference,
                            InteractionSourceRule rule);

  private:
    friend class InteractionPictureStep;
    using Matrix = std::vector<std::complex<double>>;
    Matrix transform_difference(const Matrix& hamiltonian) const;

    int size_;
    double timestep_;
    Matrix reference_;
    Matrix vectors_;
    Matrix free_phase_;
    std::vector<Matrix> weights_;
};

// Retains the accepted inputs for one interval. Sources are ordered as the
// selected rule's nodes, omitting the trial right endpoint. apply() can be
// repeated by an outer SCF iteration without advancing the source history.
class InteractionPictureStep
{
  public:
    InteractionPictureStep(std::shared_ptr<const InteractionPictureBasis> basis, int bands,
                           const std::vector<std::complex<double>>& left_orbitals,
                           const std::vector<std::vector<std::complex<double>>>& sources);
    std::vector<std::complex<double>> apply(const std::vector<std::complex<double>>& right_hamiltonian) const;

  private:
    using Matrix = std::vector<std::complex<double>>;
    std::shared_ptr<const InteractionPictureBasis> basis_;
    int bands_;
    Matrix left_;
    Matrix known_integral_;
};

}
#endif
