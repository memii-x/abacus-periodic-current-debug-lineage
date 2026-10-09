#ifndef MODULE_RT_ACCEPTED_CURVATURE_TIME_FOLDING_H
#define MODULE_RT_ACCEPTED_CURVATURE_TIME_FOLDING_H

#include "accepted_curvature_stencil.h"
#include "time_dependent_folding_jet.h"
#include "time_dependent_folding_third.h"
#include "metric_root_jet.h"
#include "physical_generator_jet.h"
#include "actual_map_defect_jet.h"
#include "common_phase_stage_jet.h"

namespace module_rt
{
struct AcceptedCurvatureFoldedJets
{
    TimeDependentFoldingJet hamiltonian;
    TimeDependentFoldingJet overlap;
    ThirdTimeDependentFoldingJet hamiltonian_third;
    ThirdTimeDependentFoldingJet overlap_third;
};

struct CurvatureStageErrorEvidence
{
    bool derivative_provider_closed = false;
    double l2_error_bound = 0.0;
    double l2_error_budget = 0.0;
    double noise_bound = 0.0;
    double noise_budget = 0.0;
};

struct CurvatureStageGateResult
{
    CommonPhaseStageJet stage;
    double l2_error_bound = 0.0;
    double noise_bound = 0.0;
};

// Dense bridge from folded S[0..3] to the existing positive-root jet. The
// folded arrays must use the same global basis ordering and units.
MetricRootJet metric_root_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    int basis_size, const MetricRootJetSettings& settings);

PhysicalGeneratorJet physical_generator_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root, int basis_size, double tolerance);

ActualMapJetDefect actual_map_defect_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& stage_quadratic_coefficient,
    int basis_size, double tolerance);

CommonPhaseStageJet common_phase_stage_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    int basis_size, double tolerance);

CurvatureStageGateResult common_phase_stage_with_error_gate(
    const AcceptedCurvatureFoldedJets& folded,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    const CurvatureStageErrorEvidence& evidence,
    int basis_size, double tolerance);

ActualMapJetDefect corrected_endpoint_from_accepted_curvature(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    int basis_size, double tolerance);

ActualMapJetDefect corrected_endpoint_with_error_gate(
    const AcceptedCurvatureFoldedJets& folded,
    const MetricRootJet& root,
    const std::vector<std::complex<double>>& inverse_overlap,
    const std::vector<std::complex<double>>& overlap_phase_shift,
    const std::vector<std::complex<double>>& hamiltonian_phase_shift,
    const std::vector<std::complex<double>>& fixed_phase_hamiltonian_second_derivative,
    const CurvatureStageErrorEvidence& evidence,
    int basis_size, double tolerance);

// Validates one current H/S trial against the accepted history, forms the
// causal H/S jets, then applies the existing A,E,E-dot,E-double-dot phase
// product rule in k-space. The current trial is never retained by the history owner.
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
    int local_rows, int local_columns, int hk_type, std::size_t spin = 0);
// Iteration-local variant: uses measured trial evidence without claiming
// physical SCF acceptance or inserting the trial into accepted history.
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
    int local_rows, int local_columns, int hk_type, std::size_t spin);
}

#endif
