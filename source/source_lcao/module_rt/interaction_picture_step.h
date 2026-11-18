#ifndef MODULE_RT_INTERACTION_PICTURE_STEP_H
#define MODULE_RT_INTERACTION_PICTURE_STEP_H

#include <complex>
#include <memory>
#include <vector>

namespace module_rt
{

// Make a checked moving-frame source exactly Hermitian. Returns the absolute
// Frobenius norm of the part removed (Hartree). A rejected source is unchanged.
double project_orbital_hamiltonian(int n, std::vector<std::complex<double>>& h, double relative_tolerance);

enum class InteractionSourceRule
{
    LinearEndpoints,        // nodes 0, 1
    QuadraticWithMidpoint,  // nodes 0, 1/2, 1
    QuadraticHistory,       // nodes -1, 0, 1
    CubicHistory,           // nodes -2, -1, 0, 1
    CoupledMidpointEndpoints // nodes 0, 1/2, 1, integrated to both 1/2 and 1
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
    friend class InteractionPictureCoupledStep;
    using Matrix = std::vector<std::complex<double>>;
    Matrix transform_difference(const Matrix& hamiltonian) const;

    int size_;
    double timestep_;
    Matrix reference_;
    Matrix vectors_;
    Matrix free_phase_;
    std::vector<Matrix> weights_;
    Matrix half_phase_;
    std::vector<Matrix> half_weights_;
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

struct InteractionPictureStages
{
    std::vector<std::complex<double>> midpoint;
    std::vector<std::complex<double>> endpoint;
};

// Both stages start from the same accepted left orbitals. The caller supplies
// physical Hamiltonians built from the trial mid- and endpoint densities.
class InteractionPictureCoupledStep
{
  public:
    using Matrix = std::vector<std::complex<double>>;
    InteractionPictureCoupledStep(std::shared_ptr<const InteractionPictureBasis> basis, int bands,
                                  const Matrix& left_orbitals, const Matrix& left_hamiltonian);
    InteractionPictureStages apply(const Matrix& midpoint_hamiltonian, const Matrix& right_hamiltonian) const;
    // Chronological, consecutive accepted sources on the same uniform physical clock.
    InteractionPictureStages predict(const std::vector<const Matrix*>& accepted) const;

  private:
    std::shared_ptr<const InteractionPictureBasis> basis_;
    int bands_;
    Matrix left_;
    Matrix left_difference_;
};

}
#endif
