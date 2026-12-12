#ifndef KSPACE_COVARIANT_DERIVATIVE_H
#define KSPACE_COVARIANT_DERIVATIVE_H

#include "source_base/complexmatrix.h"

#include <array>
#include <vector>

namespace module_rt
{
using KSpaceMatrices = std::vector<ModuleBase::ComplexMatrix>;
using CrossKLinks = std::array<KSpaceMatrices, 3>;

struct SpectralKString
{
    std::vector<int> indices;
    ModuleBase::ComplexMatrix derivative;
    int axis;
};

// Shared polar factor for occupied-space gauge alignment. Rejects rank loss.
ModuleBase::ComplexMatrix unitary_overlap_factor(const ModuleBase::ComplexMatrix& overlap);

// The first fractional coordinate varies fastest, as in ReciprocalGrid.
// lattice_bohr[a] is direct lattice vector a in Cartesian components.
std::vector<SpectralKString> spectral_k_strings(const std::array<int, 3>& mesh,
                                                const std::array<std::array<double, 3>, 3>& lattice_bohr,
                                                const std::array<double, 3>& field_ha);

// One nearest-neighbour overlap per source k, including the unwrapped
// reciprocal image at the end of the string. See the sHG specification.
class PeriodicOccupiedFrame
{
public:
    PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap);
    PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                          const PeriodicOccupiedFrame* branch_reference);

    PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                          const PeriodicOccupiedFrame* branch_reference, bool wide_initial_branch);

    PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                          const PeriodicOccupiedFrame& previous_geometry);

    PeriodicOccupiedFrame(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap,
                          const std::vector<double>& previous_phases);

    const std::vector<double>& wilson_phases() const { return wilson_phases_; }
    const KSpaceMatrices& transport() const;
    KSpaceMatrices push_forward(const KSpaceMatrices& input) const;
    KSpaceMatrices pull_back(const KSpaceMatrices& input) const;

    // Adjoint in the real Frobenius inner product for T_i = W^(-i/N) P_i.
    // An empty cross_overlap_adjoint skips the geometry-only outer products.
    void differentiate(const KSpaceMatrices& transport_adjoint,
                       KSpaceMatrices& occupied_adjoint,
                       KSpaceMatrices& cross_overlap_adjoint) const;

private:
    void initialize(const KSpaceMatrices& occupied, const KSpaceMatrices& cross_overlap);
    void form_transport();
    KSpaceMatrices occupied_;
    KSpaceMatrices cross_overlap_;
    KSpaceMatrices polar_left_;
    KSpaceMatrices polar_right_;
    std::vector<std::vector<double>> singular_values_;
    KSpaceMatrices links_;
    KSpaceMatrices prefix_;
    KSpaceMatrices twist_;
    KSpaceMatrices transport_;
    ModuleBase::ComplexMatrix wilson_vectors_;
    std::vector<double> wilson_phases_;
    double branch_center_ = 0.0;
};
} // namespace module_rt

#endif
