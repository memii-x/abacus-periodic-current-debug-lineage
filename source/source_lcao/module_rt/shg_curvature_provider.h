#ifndef MODULE_RT_SHG_CURVATURE_PROVIDER_H
#define MODULE_RT_SHG_CURVATURE_PROVIDER_H

#include "accepted_curvature_history.h"
#include "source_base/vector3.h"

#include <array>
#include <complex>
#include <memory>

namespace ModuleBase { class Matrix3; }
namespace hamilt { template <typename T> class HContainer; }

namespace module_rt
{
struct AcceptedCurvatureFoldedJets;
struct AcceptedCurvatureHamiltonianCombination;
struct CurvatureTrialEvidence;
struct OutputDensityHResidual;

// Field value and true-time derivatives at the physical midpoint, in Hartree
// atomic units. A is a physical-time sample, not endpoint-average A_prop.
struct ShgCurvatureMidpoint
{
    double time_ha = 0.0;
    ModuleBase::Vector3<double> vector_potential;
    ModuleBase::Vector3<double> electric_field;
    ModuleBase::Vector3<double> field_derivative;
    ModuleBase::Vector3<double> field_second_derivative;
};

// Fixed-geometry scalar sHG provider. Private history stores only
// Hbar_Ha = Hout_Ry/2 - E_endpoint dot D, never the full connection-bearing H.
// D/S values are owned; their Parallel_Orbitals owner remains borrowed. This
// rank-local interface has no solver/INPUT activation or MPI collective.
// The caller keeps that layout immutable and alive, including empty shards.
// All stamps use Hartree atomic time for time/timestep, as does midpoint.time_ha.
class ShgCurvatureHistory
{
  public:
    template <typename T>
    ShgCurvatureHistory(const std::array<const hamilt::HContainer<T>*, 3>& connection,
                        const hamilt::HContainer<T>& overlap);
    ~ShgCurvatureHistory();
    ShgCurvatureHistory(ShgCurvatureHistory&&) noexcept;
    ShgCurvatureHistory& operator=(ShgCurvatureHistory&&) noexcept;
    ShgCurvatureHistory(const ShgCurvatureHistory&) = delete;
    ShgCurvatureHistory& operator=(const ShgCurvatureHistory&) = delete;

    // Reset accepted nodes explicitly; immutable D/S frame remains unchanged.
    // Geometry/basis/layout/S/D changes require a newly constructed provider.
    void reset();
    std::size_t size() const;
    CurvatureHistoryStamp stamp(std::size_t age) const;
    CurvatureEvidenceKind evidence_kind(std::size_t age) const;
    CurvatureAcceptance acceptance(std::size_t age) const;
    MeasuredCurvatureAcceptance measured_acceptance(std::size_t age) const;
    std::unique_ptr<hamilt::HContainer<std::complex<double>>> copy_reduced_hamiltonian(std::size_t age) const;

    // Pure preflight for the captured iteration's independently measured HR.
    // Invalid metadata, fixed-frame structure or nonfinite measurements throw.
    // False means only that the valid measured closure exceeds the limit;
    // no node is appended. Endpoint-field arithmetic and accepted-history
    // chronology remain checked by append_output_exploratory.
    template <typename T>
    bool measured_output_closure_ready(const hamilt::HContainer<T>& trial_hamiltonian_ry,
                                      const hamilt::HContainer<T>& current_overlap,
                                      const OutputDensityHResidual& residual,
                                      const CurvatureHistoryStamp& stamp,
                                      int scf_iteration,
                                      double closure_limit) const;

    // Provided-bound path for accepted data. Residual must be available for the
    // exact step/SCF iteration. Existing acceptance/error gates are retained;
    // raw native residuals are never promoted to a certified error bound.
    // The caller supplies h_error_bound/budget in Hartree units.
    // trial_hamiltonian_ry must be the same immutable trial source used to
    // produce residual. Step/iteration/layout checks do not prove value identity.
    template <typename T>
    void append_output(const hamilt::HContainer<T>& trial_hamiltonian_ry,
                       const hamilt::HContainer<T>& current_overlap,
                       const OutputDensityHResidual& residual,
                       const ModuleBase::Vector3<double>& endpoint_field_ha,
                       const CurvatureHistoryStamp& stamp,
                       int scf_iteration,
                       const CurvatureAcceptance& acceptance);

    // Explicit exploratory path: measured output-H closure is required, but
    // it is never labelled as a certified endpoint/derivative error bound.
    // The same immutable trial-source contract and Ry-to-Ha conversion apply.
    // Measured and provided-bound nodes cannot coexist before an explicit reset.
    template <typename T>
    void append_output_exploratory(const hamilt::HContainer<T>& trial_hamiltonian_ry,
                                  const hamilt::HContainer<T>& current_overlap,
                                  const OutputDensityHResidual& residual,
                                  const ModuleBase::Vector3<double>& endpoint_field_ha,
                                  const CurvatureHistoryStamp& stamp,
                                  int scf_iteration,
                                  const MeasuredCurvatureAcceptance& acceptance);

    // Iteration-local current H is converted once from Ry and stripped of its
    // endpoint connection. It is never retained in the accepted history.
    // The result supplies H[0..2] and S[0..3] true-time folded jets; its
    // hamiltonian_third vector is empty (E''' was not supplied).
    template <typename T>
    AcceptedCurvatureFoldedJets fold_trial(
        const hamilt::HContainer<T>& current_hamiltonian_ry,
        const hamilt::HContainer<T>& current_overlap,
        const ModuleBase::Vector3<double>& endpoint_field_ha,
        const CurvatureHistoryStamp& stamp,
        const CurvatureTrialEvidence& evidence,
        const ModuleBase::Vector3<double>& k_direct,
        const ModuleBase::Matrix3& lattice,
        double lattice_scale,
        const ShgCurvatureMidpoint& midpoint,
        int local_rows, int local_columns, int hk_type) const;

    // Three measured accepted nodes plus the current iteration-local trial.
    // This path needs no current post-hoc closure and supplies no error bounds;
    // it is an explicit exploratory derivative estimate, never strict evidence.
    template <typename T>
    AcceptedCurvatureFoldedJets fold_exploratory(
        const hamilt::HContainer<T>& current_hamiltonian_ry,
        const hamilt::HContainer<T>& current_overlap,
        const ModuleBase::Vector3<double>& endpoint_field_ha,
        const CurvatureHistoryStamp& stamp,
        const ModuleBase::Vector3<double>& k_direct,
        const ModuleBase::Matrix3& lattice,
        double lattice_scale,
        const ShgCurvatureMidpoint& midpoint,
        int local_rows, int local_columns, int hk_type) const;

  private:
    using Container = hamilt::HContainer<std::complex<double>>;
    AcceptedCurvatureFoldedJets fold_combined(
        AcceptedCurvatureHamiltonianCombination& reduced,
        const CurvatureHistoryStamp& stamp,
        const ModuleBase::Vector3<double>& k_direct,
        const ModuleBase::Matrix3& lattice,
        double lattice_scale,
        const ShgCurvatureMidpoint& midpoint,
        int local_rows, int local_columns, int hk_type) const;
    std::array<std::unique_ptr<Container>, 3> connection_;
    std::unique_ptr<Container> overlap_;
    AcceptedCurvatureHistory reduced_history_;
};
}

#endif
