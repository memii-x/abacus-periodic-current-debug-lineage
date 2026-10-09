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

ActualMapJetDefect actual_map_defect_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& stage_quadratic_coefficient,
    int basis_size, double tolerance)
{
    const auto generator = physical_generator_from_accepted_curvature(
        folded,root,basis_size,tolerance);
    const std::size_t expected = static_cast<std::size_t>(basis_size)*basis_size;
    if (stage_quadratic_coefficient.size() != expected)
    {
        throw std::invalid_argument("Accepted curvature X stage shape mismatch");
    }
    ActualMapJet jet;
    jet.root_derivatives = root.derivatives;
    jet.inverse_root = root.inverse_root;
    jet.physical_derivatives = generator.physical_derivatives;
    jet.coefficient_generator = generator.coefficient_generator;
    jet.stage_quadratic_coefficient = stage_quadratic_coefficient;
    return actual_map_defect_jet(basis_size,jet,tolerance);
}

CommonPhaseStageJet common_phase_stage_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    int basis_size, double tolerance)
{
    CommonPhaseStageInput input;
    input.overlap = folded.overlap.total_derivatives[0];
    input.inverse_overlap = inverse_overlap;
    input.hamiltonian_ha = folded.hamiltonian.total_derivatives[0];
    input.overlap_phase_shift = overlap_phase_shift;
    input.hamiltonian_phase_shift = hamiltonian_phase_shift;
    input.fixed_phase_hamiltonian_second_derivative = fixed_phase_hamiltonian_second_derivative;
    return common_phase_stage_jet(basis_size,input,tolerance);
}

CurvatureStageGateResult common_phase_stage_with_error_gate(
    const AcceptedCurvatureFoldedJets& folded,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    const CurvatureStageErrorEvidence& evidence,
    int basis_size, double tolerance)
{
    if (!evidence.derivative_provider_closed || !std::isfinite(evidence.l2_error_bound)
        || evidence.l2_error_bound < 0.0 || !std::isfinite(evidence.l2_error_budget)
        || evidence.l2_error_budget <= 0.0 || evidence.l2_error_bound > evidence.l2_error_budget
        || !std::isfinite(evidence.noise_bound) || evidence.noise_bound < 0.0
        || !std::isfinite(evidence.noise_budget) || evidence.noise_budget <= 0.0
        || evidence.noise_bound > evidence.noise_budget)
    {
        throw std::invalid_argument("Rejected common-phase L2 error or noise evidence");
    }
    CurvatureStageGateResult result;
    result.stage = common_phase_stage_from_accepted_curvature(
        folded,inverse_overlap,overlap_phase_shift,hamiltonian_phase_shift,
        fixed_phase_hamiltonian_second_derivative,basis_size,tolerance);
    result.l2_error_bound = evidence.l2_error_bound;
    result.noise_bound = evidence.noise_bound;
    return result;
}

ActualMapJetDefect corrected_endpoint_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    int basis_size, double tolerance)
{
    const auto stage = common_phase_stage_from_accepted_curvature(
        folded,inverse_overlap,overlap_phase_shift,hamiltonian_phase_shift,
        fixed_phase_hamiltonian_second_derivative,basis_size,tolerance);
    return actual_map_defect_from_accepted_curvature(
        folded,root,stage.stage_quadratic_coefficient,basis_size,tolerance);
}

ActualMapJetDefect corrected_endpoint_with_error_gate(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    const CurvatureStageErrorEvidence& evidence,
    int basis_size, double tolerance)
{
    const auto gated = common_phase_stage_with_error_gate(
        folded,inverse_overlap,overlap_phase_shift,hamiltonian_phase_shift,
        fixed_phase_hamiltonian_second_derivative,evidence,basis_size,tolerance);
    return actual_map_defect_from_accepted_curvature(
        folded,root,gated.stage.stage_quadratic_coefficient,basis_size,tolerance);
}

namespace
{
template <typename Evidence>
AcceptedCurvatureFoldedJets fold_curvature_jets_impl(
    const AcceptedCurvatureHistory& history,
    const hamilt::HContainer<std::complex<double>>& current_hamiltonian,
    const hamilt::HContainer<std::complex<double>>& current_overlap,
    const CurvatureHistoryStamp& current_stamp,
    const Evidence& current_acceptance,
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
    return fold_curvature_jets_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

AcceptedCurvatureFoldedJets fold_accepted_curvature_jets(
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
    int local_rows, int local_columns, int hk_type, std::size_t spin)
{
    return fold_curvature_jets_impl(
        history, current_hamiltonian, current_overlap, current_stamp, current_acceptance,
        k_direct, lattice, lattice_scale, vector_potential, electric_field,
        field_derivative, field_second_derivative, local_rows, local_columns, hk_type, spin);
}

}
