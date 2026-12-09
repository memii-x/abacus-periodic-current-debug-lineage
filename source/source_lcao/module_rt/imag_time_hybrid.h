#ifndef IMAG_TIME_HYBRID_H
#define IMAG_TIME_HYBRID_H

#include "kspace_covariant_derivative.h"

#include <functional>

namespace module_rt
{
struct HybridFieldGeometry
{
    // S(k), field-contracted V_src(k) in Ha, and forward cell-periodic AO links.
    KSpaceMatrices metric;
    KSpaceMatrices source_dipole;
    CrossKLinks cross_overlap;
};

struct HybridFieldEvaluation
{
    double energy = 0.0;
    // The per-k Wirtinger and real geometry adjoints omit the common 1/N_k.
    KSpaceMatrices gradient;
    HybridFieldGeometry geometry_adjoint;
    std::vector<PeriodicOccupiedFrame> frames;
};

class HybridFiniteFieldOperator
{
public:
    HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                              const std::array<std::array<double, 3>, 3>& lattice_bohr,
                              const std::array<double, 3>& field_ha,
                              const HybridFieldGeometry& geometry);

    const KSpaceMatrices& metric() const;
    HybridFieldEvaluation evaluate(const KSpaceMatrices& occupied) const;
    HybridFieldEvaluation evaluate(const KSpaceMatrices& occupied, const HybridFieldEvaluation* branch_reference) const;
    KSpaceMatrices apply_derivative(const HybridFieldEvaluation& state, const KSpaceMatrices& input) const;
    KSpaceMatrices apply_dipole_closure(const HybridFieldEvaluation& state, const KSpaceMatrices& input) const;
    KSpaceMatrices apply_frozen_field(const HybridFieldEvaluation& state, const KSpaceMatrices& input) const;

    // Hermitian representative of the full gradient. Its virtual-virtual block
    // is the frozen field operator in the Euclidean AO direct sum.
    KSpaceMatrices apply_variational_field(const KSpaceMatrices& occupied,
                                           const HybridFieldEvaluation& state,
                                           const KSpaceMatrices& input) const;

private:
    void check_apply_layout(const HybridFieldEvaluation& state, const KSpaceMatrices& input) const;
    HybridFieldGeometry geometry_;
    std::vector<SpectralKString> strings_;
};

struct MaterialEvaluation
{
    double energy;
    KSpaceMatrices gradient;
};

using MaterialObjective = std::function<MaterialEvaluation(const KSpaceMatrices&)>;

struct ImagTimeHybridResult
{
    KSpaceMatrices occupied;
    HybridFieldEvaluation field;
    KSpaceMatrices multipliers;
    double energy = 0.0;
    double residual = 0.0;
    int iterations = 0;
};

// Called on accepted states while the material callback's density is current.
// A true result allows convergence if the orbital residual also passes.
using ImagTimeConvergenceCheck = std::function<bool(const ImagTimeHybridResult&)>;

// The material callback supplies the actual scalar energy (including all
// double-counting terms) and its unweighted Wirtinger gradient at each k.
// The orbitals have equal unit occupations and uniform k weights.
ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const double tolerance,
                                           const int max_iterations);

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check);

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           const double tolerance,
                                           const int max_iterations);

KSpaceMatrices make_imag_time_preconditioner(const KSpaceMatrices& metric,
                                            const KSpaceMatrices& initial_hamiltonian,
                                            double chemical_potential_ha,
                                            double minimum_gap_ha);

// Complete stationary occupied columns with the projected empty reference
// subspace for a native binary LCAO wavefunction. The occupied columns are copied.
KSpaceMatrices complete_s_metric_columns(const KSpaceMatrices& occupied,
                                         const KSpaceMatrices& reference,
                                         const KSpaceMatrices& metric);

struct ImagTimeDerivativeAudit
{
    double analytical;
    double numerical;
};

ImagTimeDerivativeAudit audit_imag_time_direction(const HybridFiniteFieldOperator& field,
                                                 const MaterialObjective& material,
                                                 const KSpaceMatrices& initial,
                                                 double step);
} // namespace module_rt

#endif
