#ifndef MODULE_RT_ACCEPTED_CURVATURE_MIDPOINT_H
#define MODULE_RT_ACCEPTED_CURVATURE_MIDPOINT_H

#include "accepted_curvature_time_folding.h"
#include "accepted_curvature_capture.h"

#include <complex>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

#ifdef __MPI
#include "source_lcao/module_rt/evolve_psi.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#endif

namespace hamilt
{
template <typename T> class HContainer;
}

namespace module_rt
{
// Owning local dense midpoint blocks produced from three accepted HR/SR nodes
// and one current trial.  The result is deliberately separate from
// MidpointMatrices: a caller must still attach the correct BLACS descriptor
// before handing these buffers to the propagator.
struct AcceptedCurvatureMidpoint
{
    std::vector<std::complex<double>> hamiltonian;
    std::vector<std::complex<double>> overlap;
    int rows = 0;
    int columns = 0;
};

AcceptedCurvatureMidpoint build_accepted_curvature_midpoint(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type,
    std::size_t spin = 0);

// Real-HR/SR overload for the ordinary LCAO PBE representation. Promotion is
// explicit and scoped to this call; no imaginary component is inferred.
AcceptedCurvatureMidpoint build_accepted_curvature_midpoint(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<double>& current_hamiltonian,
    const hamilt::HContainer<double>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type,
    std::size_t spin = 0);

// Predictor overloads keep trial evidence distinct from accepted snapshots.
// Spin is required explicitly; no production caller is enabled by this API.
AcceptedCurvatureMidpoint build_accepted_curvature_midpoint(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type,
    std::size_t spin);

AcceptedCurvatureMidpoint build_accepted_curvature_midpoint(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<double>& current_hamiltonian,
    const hamilt::HContainer<double>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureTrialEvidence& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type,
    std::size_t spin);

#ifdef __MPI
struct AcceptedCurvatureMidpointSlot
{
    std::size_t k_index = 0;
    std::size_t spin = 0;
};

// Attach a borrowed BLACS descriptor to an owning midpoint buffer. The owner
// must outlive every call that consumes the returned view; this function never
// copies or reallocates the dense blocks.
MidpointMatrices attach_accepted_curvature_midpoint(
    AcceptedCurvatureMidpoint& midpoint, const Parallel_Orbitals& layout);

// Own a stable per-k sequence of midpoint buffers and expose borrowed views
// only after all owners have been attached to one BLACS layout.  The batch does
// not infer k/spin mapping and does not update H(k); the caller remains
// responsible for building each owner with the matching history and spin.
class AcceptedCurvatureMidpointBatch
{
  public:
    explicit AcceptedCurvatureMidpointBatch(std::size_t expected_count) : expected_count_(expected_count) {}

    AcceptedCurvatureMidpointBatch(const AcceptedCurvatureMidpointBatch&) = delete;
    AcceptedCurvatureMidpointBatch& operator=(const AcceptedCurvatureMidpointBatch&) = delete;

    void append(std::unique_ptr<AcceptedCurvatureMidpoint> midpoint,
                std::size_t k_index, std::size_t spin);
    void finalize(const Parallel_Orbitals& layout);

    bool finalized() const { return finalized_; }
    std::size_t size() const { return owners_.size(); }
    const std::vector<MidpointMatrices>& views() const;
    const std::vector<AcceptedCurvatureMidpointSlot>& slots() const;

  private:
    std::size_t expected_count_ = 0;
    bool finalized_ = false;
    std::vector<std::unique_ptr<AcceptedCurvatureMidpoint>> owners_;
    std::vector<MidpointMatrices> views_;
    std::vector<AcceptedCurvatureMidpointSlot> slots_;
};
#endif
}

#endif
