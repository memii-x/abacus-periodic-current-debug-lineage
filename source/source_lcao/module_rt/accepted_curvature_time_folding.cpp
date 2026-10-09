#include "accepted_curvature_time_folding.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <array>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
MetricRootJet metric_root_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    int basis_size, const MetricRootJetSettings& settings)
{
    if (basis_size <= 0)
    {
        throw std::invalid_argument("Invalid accepted curvature dense basis size");
    }
    const std::size_t expected = static_cast<std::size_t>(basis_size)*basis_size;
    std::array<std::vector<std::complex<double>>,4> overlap;
    overlap[0] = folded.overlap.total_derivatives[0];
    overlap[1] = folded.overlap.total_derivatives[1];
    overlap[2] = folded.overlap.total_derivatives[2];
    overlap[3] = folded.overlap_third.third_derivative;
    for (const auto& derivative : overlap)
    {
        if (derivative.size() != expected)
        {
            throw std::invalid_argument("Accepted curvature folded S shape mismatch");
        }
    }
    return metric_root_jet(basis_size,overlap,settings);
}

PhysicalGeneratorJet physical_generator_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root, int basis_size, double tolerance)
{
    if (basis_size <= 0 || root.inverse_root.size() != static_cast<std::size_t>(basis_size)*basis_size
        || !std::isfinite(tolerance) || tolerance <= 0.0)
    {
        throw std::invalid_argument("Invalid accepted curvature generator bridge input");
    }
    const std::size_t expected = static_cast<std::size_t>(basis_size)*basis_size;
    for (const auto& derivative : folded.hamiltonian.total_derivatives)
    {
        if (derivative.size() != expected)
        {
            throw std::invalid_argument("Accepted curvature folded H shape mismatch");
        }
    }
    std::array<std::vector<std::complex<double>>,3> hamiltonian;
    hamiltonian[0] = folded.hamiltonian.total_derivatives[0];
    hamiltonian[1] = folded.hamiltonian.total_derivatives[1];
    hamiltonian[2] = folded.hamiltonian.total_derivatives[2];
    std::array<std::vector<std::complex<double>>,4> roots = root.derivatives;
    for (const auto& derivative : roots)
    {
        if (derivative.size() != expected)
        {
            throw std::invalid_argument("Accepted curvature root shape mismatch");
        }
    }
    return physical_generator_jet(basis_size,roots,root.inverse_root,hamiltonian,tolerance);
}

AcceptedCurvatureFoldedJets fold_accepted_curvature_jets(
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
    int local_rows, int local_columns, int hk_type, std::size_t spin)
{
    auto h = combine_accepted_curvature_hamiltonian(
        history,current_hamiltonian,current_stamp,current_acceptance,spin);
    auto s = combine_accepted_curvature_overlap_jets(
        history,current_overlap,current_stamp,current_acceptance);
    const std::array<const hamilt::HContainer<std::complex<double>>*,3> h_blocks = {{
        h.midpoint.get(), h.first_derivative.get(), h.second_derivative.get()}};
    const std::array<const hamilt::HContainer<std::complex<double>>*,3> s_blocks = {{
        s.midpoint.get(), s.first_derivative.get(), s.second_derivative.get()}};
    const std::array<const hamilt::HContainer<std::complex<double>>*,4> h_blocks_third = {{
        h.midpoint.get(), h.first_derivative.get(), h.second_derivative.get(), h.third_derivative.get()}};
    const std::array<const hamilt::HContainer<std::complex<double>>*,4> s_blocks_third = {{
        s.midpoint.get(), s.first_derivative.get(), s.second_derivative.get(), s.third_derivative.get()}};
    AcceptedCurvatureFoldedJets result;
    result.hamiltonian = time_dependent_folding_jet(
        h_blocks,k_direct,lattice,lattice_scale,vector_potential,electric_field,
        field_derivative,local_rows,local_columns,hk_type);
    result.overlap = time_dependent_folding_jet(
        s_blocks,k_direct,lattice,lattice_scale,vector_potential,electric_field,
        field_derivative,local_rows,local_columns,hk_type);
    result.hamiltonian_third = time_dependent_folding_third(
        h_blocks_third,k_direct,lattice,lattice_scale,vector_potential,electric_field,
        field_derivative,field_second_derivative,local_rows,local_columns,hk_type);
    result.overlap_third = time_dependent_folding_third(
        s_blocks_third,k_direct,lattice,lattice_scale,vector_potential,electric_field,
        field_derivative,field_second_derivative,local_rows,local_columns,hk_type);
    return result;
}
}
