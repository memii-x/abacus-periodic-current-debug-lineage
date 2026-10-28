#include "accepted_curvature_midpoint.h"

#include "source_hamilt/module_hcontainer/hcontainer.h"

#ifdef __MPI
#include "source_lcao/module_rt/evolve_psi.h"
#endif

#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
template <typename Evidence>
AcceptedCurvatureMidpoint build_curvature_midpoint_impl(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const Evidence& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    const int local_rows,
    const int local_columns,
    const int hk_type,
    const std::size_t spin)
{
    if (local_rows <= 0 || local_columns <= 0
        || local_rows > std::numeric_limits<int>::max() / local_columns)
    {
        throw std::invalid_argument("Invalid accepted-curvature midpoint dimensions");
    }
    if (history.size() != 3)
    {
        throw std::invalid_argument("Accepted-curvature midpoint requires three accepted snapshots");
    }
    history.validate_spin(spin);
    const auto folded = fold_accepted_curvature_jets(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
    const std::size_t expected = static_cast<std::size_t>(local_rows) * local_columns;
    if (folded.hamiltonian.total_derivatives[0].size() != expected
        || folded.overlap.total_derivatives[0].size() != expected)
    {
        throw std::invalid_argument("Accepted-curvature midpoint layout does not match requested local block");
    }
    for (const auto* blocks : {&folded.hamiltonian.total_derivatives[0],
                               &folded.overlap.total_derivatives[0]})
    {
        for (const auto& value : *blocks)
        {
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                throw std::invalid_argument("Nonfinite accepted-curvature midpoint block");
            }
        }
    }
    AcceptedCurvatureMidpoint result;
    result.hamiltonian = folded.hamiltonian.total_derivatives[0];
    result.overlap = folded.overlap.total_derivatives[0];
    result.rows = local_rows;
    result.columns = local_columns;
    return result;
}

template <typename Evidence>
AcceptedCurvatureMidpoint build_curvature_midpoint_impl(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<double>& current_hamiltonian,
    const hamilt::HContainer<double>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const Evidence& current_acceptance,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    const double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    const int local_rows,
    const int local_columns,
    const int hk_type,
    const std::size_t spin)
{
    const auto promoted_hamiltonian = promote_real_curvature_container(current_hamiltonian);
    const auto promoted_overlap = promote_real_curvature_container(current_overlap);
    return build_curvature_midpoint_impl(
        history, *promoted_hamiltonian, *promoted_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field, field_derivative,
        field_second_derivative, local_rows, local_columns, hk_type, spin);
}

}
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
    std::size_t spin)
{
    return build_curvature_midpoint_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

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
    std::size_t spin)
{
    return build_curvature_midpoint_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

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
    std::size_t spin)
{
    return build_curvature_midpoint_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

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
    std::size_t spin)
{
    return build_curvature_midpoint_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

#ifdef __MPI
MidpointMatrices attach_accepted_curvature_midpoint(
    AcceptedCurvatureMidpoint& midpoint, const Parallel_Orbitals& layout)
{
    if (midpoint.rows != layout.nrow || midpoint.columns != layout.ncol
        || midpoint.hamiltonian.size() != static_cast<std::size_t>(layout.nloc)
        || midpoint.overlap.size() != static_cast<std::size_t>(layout.nloc)
        || layout.desc == nullptr)
    {
        throw std::invalid_argument("Accepted-curvature midpoint does not match BLACS layout");
    }
    return {{midpoint.hamiltonian.data(), static_cast<std::size_t>(layout.nrow),
             static_cast<std::size_t>(layout.ncol), layout.desc},
            {midpoint.overlap.data(), static_cast<std::size_t>(layout.nrow),
             static_cast<std::size_t>(layout.ncol), layout.desc}};
}

void AcceptedCurvatureMidpointBatch::append(std::unique_ptr<AcceptedCurvatureMidpoint> midpoint,
                                            const std::size_t k_index,
                                            const std::size_t spin)
{
    if (finalized_)
    {
        throw std::logic_error("Cannot append to a finalized accepted-curvature midpoint batch");
    }
    if (!midpoint)
    {
        throw std::invalid_argument("Accepted-curvature midpoint batch cannot own a null entry");
    }
    if (owners_.size() >= expected_count_)
    {
        throw std::invalid_argument("Accepted-curvature midpoint batch exceeds expected k-point count");
    }
    owners_.push_back(std::move(midpoint));
    AcceptedCurvatureMidpointSlot slot;
    slot.k_index = k_index;
    slot.spin = spin;
    slots_.push_back(slot);
}

void AcceptedCurvatureMidpointBatch::finalize(const Parallel_Orbitals& layout)
{
    if (finalized_)
    {
        throw std::logic_error("Accepted-curvature midpoint batch is already finalized");
    }
    if (owners_.size() != expected_count_)
    {
        throw std::invalid_argument("Accepted-curvature midpoint batch has incomplete k-point coverage");
    }
    for (std::size_t index = 0; index < slots_.size(); ++index)
    {
        if (slots_[index].k_index != index)
        {
            throw std::invalid_argument("Accepted-curvature midpoint k-point order is not explicit");
        }
    }
    views_.clear();
    views_.reserve(owners_.size());
    for (auto& owner : owners_)
    {
        views_.push_back(attach_accepted_curvature_midpoint(*owner, layout));
    }
    finalized_ = true;
}

const std::vector<MidpointMatrices>& AcceptedCurvatureMidpointBatch::views() const
{
    if (!finalized_)
    {
        throw std::logic_error("Accepted-curvature midpoint batch must be finalized before views are read");
    }
    return views_;
}

const std::vector<AcceptedCurvatureMidpointSlot>& AcceptedCurvatureMidpointBatch::slots() const
{
    if (!finalized_)
    {
        throw std::logic_error("Accepted-curvature midpoint batch must be finalized before slots are read");
    }
    return slots_;
}
#endif
}
