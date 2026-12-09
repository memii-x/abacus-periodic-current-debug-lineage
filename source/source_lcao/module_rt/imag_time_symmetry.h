#ifndef MODULE_RT_IMAG_TIME_SYMMETRY_H
#define MODULE_RT_IMAG_TIME_SYMMETRY_H

#include "kspace_covariant_derivative.h"

namespace module_rt
{
struct ImagTimeExecution;
// C_target = ao * C_source^[anti] * occupied_rotation.
// The occupied rotation is fixed from a validated initial subspace, including
// little-group/Kramers sewing; coefficient columns need not agree individually.
struct MagneticOccupiedMap
{
    bool antiunitary = false;
    ModuleBase::ComplexMatrix ao;
    ModuleBase::ComplexMatrix inverse_ao_adjoint;
    ModuleBase::ComplexMatrix occupied_rotation;
    double initial_subspace_error = 0.0;
};

MagneticOccupiedMap align_magnetic_occupied_map(
    const ModuleBase::ComplexMatrix& ao, bool antiunitary,
    const ModuleBase::ComplexMatrix& source, const ModuleBase::ComplexMatrix& target,
    const ModuleBase::ComplexMatrix& target_metric, double tolerance);

ModuleBase::ComplexMatrix magnetic_coefficient_image(
    const MagneticOccupiedMap& map, const ModuleBase::ComplexMatrix& source);
ModuleBase::ComplexMatrix magnetic_covector_image(
    const MagneticOccupiedMap& map, const ModuleBase::ComplexMatrix& source);
ModuleBase::ComplexMatrix magnetic_real_adjoint(
    const MagneticOccupiedMap& map, const ModuleBase::ComplexMatrix& target);

// Transform all orbital entries of the four physical Pauli components.
std::array<ModuleBase::ComplexMatrix, 4> magnetic_pauli_image(
    const ModuleBase::ComplexMatrix& orbital,
    const std::array<std::array<double, 3>, 3>& spin_rotation,
    bool antiunitary, const std::array<ModuleBase::ComplexMatrix, 4>& source);

struct ImagTimeStringImage
{
    int source = -1;
    // Source endpoint i is restored at target endpoint permutation[i].
    std::vector<int> permutation;
    std::vector<MagneticOccupiedMap> endpoints;
};

struct ImagTimeStringReduction
{
    std::vector<ImagTimeStringImage> images;
};

KSpaceMatrices magnetic_string_gradient_image(const ImagTimeStringImage& image,
                                               const KSpaceMatrices& source);

// Full buffers remain at native k order, but only representative entries are
// independent. Stabilizers exclude identity, which is included implicitly.
class ImagTimePointReduction
{
public:
    ImagTimePointReduction(std::vector<int> sources, std::vector<MagneticOccupiedMap> images,
                           std::vector<std::vector<MagneticOccupiedMap>> stabilizers,
                           double tolerance);
    const std::vector<int>& representatives() const { return representatives_; }
    const std::vector<int>& sources() const { return sources_; }
    const std::vector<int>& multiplicities() const { return multiplicities_; }
    const MagneticOccupiedMap& image(int k) const { return images_.at(k); }
    ModuleBase::ComplexMatrix project_coefficients(int representative,
                                                  const ModuleBase::ComplexMatrix& value) const;
    KSpaceMatrices restore_coefficients(const KSpaceMatrices& representatives) const;
    KSpaceMatrices restore_covectors(const KSpaceMatrices& representatives) const;
    KSpaceMatrices mean_representative_covectors(const KSpaceMatrices& full) const;
    KSpaceMatrices restore_multipliers(const KSpaceMatrices& representatives) const;
    KSpaceMatrices restore_inverse_metrics(const KSpaceMatrices& representatives) const;
    KSpaceMatrices restore_coefficients(const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const;
    KSpaceMatrices restore_covectors(const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const;
    KSpaceMatrices restore_multipliers(const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const;
    KSpaceMatrices restore_inverse_metrics(const KSpaceMatrices& representatives, const ImagTimeExecution& execution) const;
    KSpaceMatrices mean_representative_covectors(const KSpaceMatrices& full, const ImagTimeExecution& execution) const;
private:
    enum class Restoration { coefficients, covectors, multipliers, inverse_metrics };
    KSpaceMatrices restore(const KSpaceMatrices& representatives, Restoration quantity,
                           const ImagTimeExecution& execution) const;
    void require_layout(const KSpaceMatrices& matrices) const;
    std::vector<int> sources_;
    std::vector<int> representatives_;
    std::vector<int> multiplicities_;
    std::vector<std::vector<int>> members_;
    std::vector<MagneticOccupiedMap> images_;
    std::vector<std::vector<MagneticOccupiedMap>> stabilizers_;
};
}
#endif
