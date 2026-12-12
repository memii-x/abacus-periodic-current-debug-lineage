#ifndef IMAG_TIME_HYBRID_H
#define IMAG_TIME_HYBRID_H

#include "kspace_covariant_derivative.h"

#include <functional>
#include <memory>

namespace module_rt
{
class ImagTimePointReduction;
struct ImagTimeStringReduction;
// Numerical kernels never enter MPI from an OpenMP worker. The caller supplies
// reductions on its orbital communicator; an empty callback means serial.
struct ImagTimeExecution
{
    int rank = 0;
    int ranks = 1;
    bool threads = false;
    bool wide_initial_wilson_branch = false;
    std::function<void(double*, int)> sum_real;
    std::function<void(std::complex<double>*, int)> sum_complex;
    std::function<void(int&)> maximum;
    void for_each(int count, const std::function<void(int)>& operation) const;
    void sum(KSpaceMatrices& matrices) const;
    double sum(double value) const;
};

struct HybridFieldGeometry
{
    // S(k), field-contracted V_src(k) in Ha, and forward cell-periodic AO links.
    KSpaceMatrices metric;
    KSpaceMatrices source_dipole;
    CrossKLinks cross_overlap;
    // Per-axis lattice translations from continuous to wrapped AO centres.
    // An empty axis has no translated rows.
    std::array<std::vector<int>, 3> ao_images;
};

struct HybridFieldEvaluation
{
    double energy = 0.0;
    // The per-k Wirtinger and real geometry adjoints omit the common 1/N_k.
    KSpaceMatrices gradient;
    HybridFieldGeometry geometry_adjoint;
    std::vector<std::shared_ptr<const PeriodicOccupiedFrame>> frames;
    // Populated only by the internal initial string-covariance audit.
    std::vector<double> string_energies;
    std::vector<KSpaceMatrices> string_gradients;
};

class HybridFiniteFieldOperator
{
public:
    HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                              const std::array<std::array<double, 3>, 3>& lattice_bohr,
                              const std::array<double, 3>& field_ha,
                              HybridFieldGeometry geometry);
    HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                              const std::array<std::array<double, 3>, 3>& lattice_bohr,
                              const std::array<double, 3>& field_ha,
                              HybridFieldGeometry geometry,
                              const ImagTimeExecution& execution);

    HybridFiniteFieldOperator(const std::array<int, 3>& mesh,
                              const std::array<std::array<double, 3>, 3>& lattice_bohr,
                              const std::array<double, 3>& field_ha,
                              HybridFieldGeometry geometry,
                              const ImagTimeExecution& execution,
                              const KSpaceMatrices& initial,
                              const ImagTimeStringReduction& proposed);
    int independent_strings() const;
    // Only the representative optimizer may use this constrained evaluation.
    HybridFieldEvaluation evaluate_reduced(const KSpaceMatrices& occupied,
                                           const HybridFieldEvaluation* branch_reference) const;

    const KSpaceMatrices& metric() const;
    const ImagTimeExecution& execution() const;
    HybridFieldEvaluation evaluate(const KSpaceMatrices& occupied) const;
    HybridFieldEvaluation evaluate(const KSpaceMatrices& occupied, const HybridFieldEvaluation* branch_reference) const;
    HybridFieldEvaluation evaluate(const KSpaceMatrices& occupied,
                                   const HybridFieldEvaluation* branch_reference,
                                   bool geometry_derivatives) const;
    // String-major, sorted unwrapped phases. Independent of MPI ownership and orbital gauge.
    std::vector<double> ionic_phases(const HybridFieldEvaluation& state, int occupied_bands) const;
    HybridFieldEvaluation continue_ionic_branch(const KSpaceMatrices& occupied,
                                                const std::vector<double>& previous_phases) const;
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
    HybridFieldEvaluation evaluate_impl(const KSpaceMatrices& occupied,
                                        const HybridFieldEvaluation* branch_reference,
                                        bool geometry_derivatives, bool reduce_strings,
                                        bool collect_strings, const std::vector<double>* previous_phases) const;
    std::shared_ptr<const ImagTimeStringReduction> string_reduction_;
    HybridFieldGeometry geometry_;
    std::array<double, 3> field_projection_{};
    KSpaceMatrices differentiate_string(const SpectralKString& string, const KSpaceMatrices& values) const;
    std::vector<SpectralKString> strings_;
    ImagTimeExecution execution_;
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
    int tail_iterations = 0;
    int tail_evaluations = 0;
    bool approximate = false;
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

// The caller must certify operator/state covariance before restricting degrees
// of freedom. A full-space residual check still guards the returned solution.
ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           double tolerance, int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction);

// A reduced material callback must have an independent full-grid validator.
ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           double tolerance, int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction,
                                           const MaterialObjective& full_material);

// Ionic continuation may supply the previous chart and a bounded policy for
// accepting the last state when line search exhausts its trial steps.
struct ImagTimeContinuation
{
    const HybridFieldEvaluation* branch = nullptr;
    std::function<bool(const ImagTimeHybridResult&, int)> accept_stalled;
};

ImagTimeHybridResult solve_imag_time_hybrid(const HybridFiniteFieldOperator& field,
                                           const MaterialObjective& material,
                                           const KSpaceMatrices& initial,
                                           const KSpaceMatrices& inverse_preconditioner,
                                           double tolerance, int max_iterations,
                                           const ImagTimeConvergenceCheck& convergence_check,
                                           const ImagTimePointReduction* reduction,
                                           const MaterialObjective& full_material,
                                           const ImagTimeContinuation& continuation);

KSpaceMatrices normalize_imag_time_occupied(const KSpaceMatrices& columns,
                                           const KSpaceMatrices& metric,
                                           const ImagTimeExecution& execution);

struct ImagTimeBands
{
    KSpaceMatrices vectors;
    KSpaceMatrices inverse_preconditioner;
    std::vector<std::vector<double>> energies_ha;
    double valence_max_ha = 0.0;
    double conduction_min_ha = 0.0;
    double preconditioner_floor_ha = 0.0;
};

ImagTimeBands imag_time_bands(const KSpaceMatrices& metric,
                             const KSpaceMatrices& hamiltonian_ha,
                             int occupied, int bands, bool precondition,
                             const ImagTimeExecution& execution);

KSpaceMatrices make_imag_time_preconditioner(const KSpaceMatrices& metric,
                                            const KSpaceMatrices& initial_hamiltonian,
                                            double chemical_potential_ha,
                                            double minimum_gap_ha);

KSpaceMatrices make_imag_time_preconditioner(const KSpaceMatrices& metric,
                                            const KSpaceMatrices& initial_hamiltonian,
                                            double chemical_potential_ha,
                                            double minimum_gap_ha,
                                            const ImagTimeExecution& execution);

// Complete stationary occupied columns with the projected empty reference
// subspace for a native binary LCAO wavefunction. The occupied columns are copied.
KSpaceMatrices complete_s_metric_columns(const KSpaceMatrices& occupied,
                                         const KSpaceMatrices& reference,
                                         const KSpaceMatrices& metric);

struct ImagTimeDerivativeAudit
{
    double analytical;
    double numerical;
    double material_analytical;
    double material_numerical;
    double field_analytical;
    double field_numerical;
    double repeat_energy_change;
    double repeat_material_change;
    double repeat_field_change;
    double repeat_residual;
};

ImagTimeDerivativeAudit audit_imag_time_direction(const HybridFiniteFieldOperator& field,
                                                 const MaterialObjective& material,
                                                 const KSpaceMatrices& initial,
                                                 double step);
ImagTimeDerivativeAudit audit_imag_time_direction(const HybridFiniteFieldOperator& field,
                                                 const MaterialObjective& material,
                                                 const KSpaceMatrices& initial,
                                                 double step, const HybridFieldEvaluation* branch_reference);
} // namespace module_rt

#endif
