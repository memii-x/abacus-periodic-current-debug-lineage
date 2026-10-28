#include "../accepted_curvature_history.h"
#include "../accepted_curvature_capture.h"
#include "../accepted_curvature_error.h"
#include "../accepted_curvature_trial.h"
#include "../accepted_curvature_midpoint.h"
#include "../accepted_curvature_gate.h"
#include "../accepted_curvature_stencil.h"
#include "../accepted_curvature_time_folding.h"
#include "../actual_map_defect_jet.h"
#include "../solve_propagation.h"
#include "source_base/parallel_reduce.h"
#include "source_base/matrix3.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <cstdlib>
#include <memory>

namespace
{
using Complex = std::complex<double>;
using Container = hamilt::HContainer<Complex>;
using RealContainer = hamilt::HContainer<double>;
Container matrix(Complex value,int rx)
{
    const int begins[] = {0,1};
    Container result(1);
    hamilt::AtomPair<Complex> pair(0,0,rx,0,0,begins,begins,1);
    result.insert_pair(pair);
    result.allocate(nullptr,true);
    result.get_atom_pair(0).get_pointer(0)[0] = value;
    return result;
}
Container matrix2(const std::array<Complex,4>& values,int rx)
{
    const int begins[] = {0,2};
    Container result(1);
    hamilt::AtomPair<Complex> pair(0,0,rx,0,0,begins,begins,2);
    result.insert_pair(pair);
    result.allocate(nullptr,true);
    auto* destination = result.get_atom_pair(0).get_pointer(0);
    for (int i = 0; i < 4; ++i)
    {
        destination[i] = values[i];
    }
    return result;
}
RealContainer real_matrix(double value,int rx)
{
    const int begins[] = {0,1};
    RealContainer result(1);
    hamilt::AtomPair<double> pair(0,0,rx,0,0,begins,begins,1);
    result.insert_pair(pair);
    result.allocate(nullptr,true);
    result.get_atom_pair(0).get_pointer(0)[0] = value;
    return result;
}
module_rt::CurvatureHistoryStamp stamp(int step)
{
    module_rt::CurvatureHistoryStamp result;
    result.electronic_step = step;
    result.source_version = step+1;
    result.frame_epoch = 1;
    result.time = step*.02;
    result.timestep = .02;
    result.identity = {1,2,3};
    return result;
}
module_rt::CurvatureHistoryStamp stamp_at(int step, double timestep)
{
    auto result = stamp(step);
    result.timestep = timestep;
    result.time = 1.0 + (step-3)*timestep;
    return result;
}
module_rt::CurvatureAcceptance accepted()
{
    module_rt::CurvatureAcceptance result;
    result.physical_scf_converged = true;
    result.h_closure_residual = 1e-12;
    result.h_closure_limit = 1e-10;
    result.h_error_bound = 1e-12;
    result.h_error_budget = 1e-10;
    return result;
}

module_rt::MeasuredCurvatureAcceptance measured(int step)
{
    module_rt::MeasuredCurvatureAcceptance result;
    result.physical_scf_converged = true;
    result.independent_output_h_measured = true;
    result.electronic_step = step;
    result.scf_iteration = 4;
    result.source_version = stamp(step).source_version;
    result.h_closure_residual = 1e-12;
    result.h_closure_limit = 1e-10;
    return result;
}

double synthetic_overlap(double time)
{
    return 1.0 + .12*time + .08*time*time + .03*time*time*time + .01*time*time*time*time;
}

double synthetic_overlap_dot(double time)
{
    return .12 + .16*time + .09*time*time + .04*time*time*time;
}

double synthetic_overlap_second_dot(double time)
{
    return .16 + .18*time + .12*time*time;
}

double synthetic_overlap_third_dot(double time)
{
    return .18 + .24*time;
}

Complex synthetic_hamiltonian(double time)
{
    const double overlap = synthetic_overlap(time);
    const double root = std::sqrt(overlap);
    const double root_dot = synthetic_overlap_dot(time)/(2.0*root);
    // F=-0.4 i and B=i R F R-i Rdot R, for scalar R=sqrt(S).
    return Complex(.4*overlap,-root_dot*root);
}

Complex synthetic_hamiltonian_second_derivative(double time)
{
    // H(t)=0.4 S(t)-i Sdot(t)/2 is compatible with R=sqrt(S) and F=-0.4i.
    return Complex(.4*synthetic_overlap_second_dot(time),
                   -.5*synthetic_overlap_third_dot(time));
}

double synthetic_overlap_channel(double time, int channel, int derivative)
{
    const double c0[] = {1.0,.12,.08,.03,.01};
    const double c1[] = {1.45,.05,.04,.02,.006};
    const double* c = channel == 0 ? c0 : c1;
    double result = 0.0;
    for (int degree = derivative; degree < 5; ++degree)
    {
        double factor = 1.0;
        for (int j = 0; j < derivative; ++j)
        {
            factor *= degree-j;
        }
        result += c[degree]*factor*std::pow(time,degree-derivative);
    }
    return result;
}

std::array<Complex,4> rotate_diagonal(Complex first, Complex second)
{
    const double cosine = std::cos(.37);
    const double sine = std::sin(.37);
    const double cc = cosine*cosine;
    const double ss = sine*sine;
    const double cs = cosine*sine;
    return {{cc*first+ss*second,cs*(first-second),
             cs*(first-second),ss*first+cc*second}};
}

std::array<Complex,4> synthetic_two_state_overlap(double time, int derivative)
{
    return rotate_diagonal(
        Complex(synthetic_overlap_channel(time,0,derivative),0.0),
        Complex(synthetic_overlap_channel(time,1,derivative),0.0));
}

std::array<Complex,4> synthetic_two_state_hamiltonian(double time, int derivative)
{
    return rotate_diagonal(
        Complex(.4*synthetic_overlap_channel(time,0,derivative),
                -.5*synthetic_overlap_channel(time,0,derivative+1)),
        Complex(.4*synthetic_overlap_channel(time,1,derivative),
                -.5*synthetic_overlap_channel(time,1,derivative+1)));
}

std::vector<Complex> inverse_dense2(const std::vector<Complex>& matrix)
{
    const Complex determinant = matrix[0]*matrix[3]-matrix[1]*matrix[2];
    return {matrix[3]/determinant,-matrix[1]/determinant,
            -matrix[2]/determinant,matrix[0]/determinant};
}

double distance(const std::vector<Complex>& first, const std::vector<Complex>& second)
{
    double result = 0.0;
    for (std::size_t i = 0; i < first.size(); ++i)
    {
        result = std::hypot(result,std::abs(first[i]-second[i]));
    }
    return result;
}
}

TEST(AcceptedCurvatureHistory, OwnsThreeConsecutiveSnapshotsAndCopies)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto acceptance = accepted();
    for (int step = 0; step < 4; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        const auto identity = stamp(step);
        history.append(spins,s,identity,acceptance);
    }
    ASSERT_EQ(history.size(),3u);
    EXPECT_EQ(history.stamp(0).electronic_step,3);
    EXPECT_EQ(history.stamp(2).electronic_step,1);
    EXPECT_EQ(history.acceptance(0).h_error_bound,acceptance.h_error_bound);
    h.set_zero();
    auto latest = history.copy_hamiltonian(0,0);
    ASSERT_NE(latest,nullptr);
    EXPECT_EQ(latest->get_atom_pair(0).get_pointer(0)[0],Complex(5.0,0.0));
    latest->set_zero();
    auto unchanged = history.copy_hamiltonian(0,0);
    EXPECT_EQ(unchanged->get_atom_pair(0).get_pointer(0)[0],Complex(5.0,0.0));
    auto overlap = history.copy_overlap(0);
    EXPECT_EQ(overlap->get_atom_pair(0).get_pointer(0)[0],Complex(1.0,0.0));
    history.reset();
    EXPECT_EQ(history.size(),0u);
}

TEST(AcceptedCurvatureHistory, BuildsFixedMidpointStencilWithoutPromotingTrial)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    auto evidence = accepted();
    evidence.h_error_bound = 2e-12;
    for (int step = 0; step < 3; ++step)
    {
        auto node = stamp(step);
        history.append(spins,s,node,evidence);
    }
    auto trial = stamp(3);
    auto result = module_rt::prepare_accepted_curvature_stencil(history,trial,evidence);
    EXPECT_NEAR(result.midpoint_weights[0],5.0/16.0,1e-14);
    EXPECT_NEAR(result.midpoint_weights[1],15.0/16.0,1e-14);
    EXPECT_NEAR(result.midpoint_weights[2],-5.0/16.0,1e-14);
    EXPECT_NEAR(result.midpoint_weights[3],1.0/16.0,1e-14);
    EXPECT_NEAR(result.first_derivative_weights[0],23.0/24.0,1e-14);
    EXPECT_NEAR(result.second_derivative_weights[2],5.0/2.0,1e-14);
    EXPECT_NEAR(result.timestep,.02,1e-14);
    EXPECT_NEAR(result.midpoint_error_bound,2e-12*(5.0+15.0+5.0+1.0)/16.0,1e-14);
    EXPECT_NEAR(result.first_derivative_error_bound,2e-12*(23.0/24.0+7.0/8.0+1.0/8.0+1.0/24.0)/.02,1e-14);
    EXPECT_EQ(history.size(),3u);
}

TEST(AcceptedCurvatureHistory, MeasuredSnapshotsOwnValuesAndKeepEvidenceKindsSeparate)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    for (int step = 0; step < 4; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        history.append_measured(spins,s,stamp(step),measured(step));
    }
    ASSERT_EQ(history.size(),3u);
    EXPECT_EQ(history.stamp(0).electronic_step,3);
    EXPECT_EQ(history.stamp(2).electronic_step,1);
    EXPECT_EQ(history.evidence_kind(0),module_rt::CurvatureEvidenceKind::measured_exploratory);
    const auto evidence = history.measured_acceptance(0);
    EXPECT_EQ(evidence.electronic_step,3);
    EXPECT_EQ(evidence.scf_iteration,4);
    EXPECT_EQ(evidence.source_version,stamp(3).source_version);
    EXPECT_EQ(evidence.h_closure_residual,1e-12);
    EXPECT_THROW(history.acceptance(0),std::invalid_argument);
    EXPECT_THROW(history.evidence_kind(3),std::out_of_range);
    EXPECT_THROW(history.measured_acceptance(3),std::out_of_range);
    EXPECT_THROW(history.append(spins,s,stamp(4),accepted()),std::invalid_argument);
    EXPECT_EQ(history.stamp(0).electronic_step,3);
    h.set_zero();
    auto copy = history.copy_hamiltonian(0,0);
    EXPECT_EQ(copy->get_atom_pair(0).get_pointer(0)[0],Complex(5.0,0.0));
    copy->set_zero();
    EXPECT_EQ(history.copy_hamiltonian(0,0)->get_atom_pair(0).get_pointer(0)[0],Complex(5.0,0.0));
    history.reset();
    history.append(spins,s,stamp(0),accepted());
    EXPECT_EQ(history.evidence_kind(0),module_rt::CurvatureEvidenceKind::provided_bound);
    EXPECT_THROW(history.measured_acceptance(0),std::invalid_argument);
    EXPECT_THROW(history.append_measured(spins,s,stamp(1),measured(1)),std::invalid_argument);
    EXPECT_EQ(history.size(),1u);
}

TEST(AcceptedCurvatureHistory, MeasuredAcceptanceNeedsAssociatedIndependentPhysicalClosure)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    history.append_measured(spins,s,stamp(0),measured(0));
    const auto reject = [&](const module_rt::MeasuredCurvatureAcceptance& evidence)
    {
        EXPECT_THROW(history.append_measured(spins,s,stamp(1),evidence),std::invalid_argument);
        EXPECT_EQ(history.size(),1u);
        EXPECT_EQ(history.stamp(0).electronic_step,0);
    };
    auto bad = measured(1);
    bad.physical_scf_converged = false;
    reject(bad);
    bad = measured(1);
    bad.independent_output_h_measured = false;
    reject(bad);
    bad = measured(1);
    bad.electronic_step = 0;
    reject(bad);
    bad = measured(1);
    bad.source_version = stamp(0).source_version;
    reject(bad);
    bad = measured(1);
    bad.scf_iteration = 0;
    reject(bad);
    bad = measured(1);
    bad.h_closure_residual = -1e-12;
    reject(bad);
    bad = measured(1);
    bad.h_closure_residual = std::numeric_limits<double>::quiet_NaN();
    reject(bad);
    bad = measured(1);
    bad.h_closure_residual = 2e-10;
    reject(bad);
    bad = measured(1);
    bad.h_closure_limit = 0.0;
    reject(bad);
    bad = measured(1);
    bad.h_closure_limit = std::numeric_limits<double>::infinity();
    reject(bad);
    // Small dimensional values must not be swallowed by an O(eps) absolute
    // tolerance or mislabeled as zero closure.
    bad = measured(1);
    bad.h_closure_residual = 1e-15;
    bad.h_closure_limit = 1e-16;
    reject(bad);
    bad = measured(1);
    bad.h_closure_residual = bad.h_closure_limit;
    history.append_measured(spins,s,stamp(1),bad);
    EXPECT_EQ(history.size(),2u);
}

TEST(AcceptedCurvatureHistory, MeasuredStencilHasGeometryButCannotClaimProvidedBounds)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    module_rt::AcceptedCurvatureHistory strict;
    for (int step = 0; step < 3; ++step)
    {
        history.append_measured(spins,s,stamp(step),measured(step));
        strict.append(spins,s,stamp(step),accepted());
    }
    const auto geometry = module_rt::prepare_curvature_stencil_geometry(strict,stamp(3));
    const auto exploratory = module_rt::prepare_measured_curvature_stencil(history,stamp(3));
    const auto provided = module_rt::prepare_accepted_curvature_stencil(strict,stamp(3),accepted());
    EXPECT_FALSE(geometry.error_bounds_available);
    EXPECT_FALSE(exploratory.error_bounds_available);
    EXPECT_TRUE(provided.error_bounds_available);
    EXPECT_EQ(exploratory.midpoint_weights,provided.midpoint_weights);
    EXPECT_EQ(exploratory.first_derivative_weights,provided.first_derivative_weights);
    EXPECT_EQ(exploratory.second_derivative_weights,provided.second_derivative_weights);
    EXPECT_EQ(exploratory.third_derivative_weights,provided.third_derivative_weights);
    EXPECT_TRUE(std::isnan(geometry.midpoint_error_bound));
    EXPECT_TRUE(std::isnan(exploratory.midpoint_error_bound));
    EXPECT_TRUE(std::isnan(exploratory.first_derivative_error_bound));
    EXPECT_TRUE(std::isnan(exploratory.second_derivative_error_bound));
    EXPECT_TRUE(std::isnan(exploratory.third_derivative_error_bound));
    EXPECT_THROW(module_rt::prepare_accepted_curvature_stencil(history,stamp(3),accepted()),std::invalid_argument);
    EXPECT_THROW(module_rt::prepare_measured_curvature_stencil(strict,stamp(3)),std::invalid_argument);
    const auto rejected = module_rt::evaluate_accepted_curvature_trial(history,stamp(3),accepted(),1);
    EXPECT_FALSE(rejected.eligible);
    EXPECT_EQ(rejected.reason,module_rt::AcceptedCurvatureGateReason::acceptance_evidence);
    module_rt::CurvatureTrialEvidence predictor;
    predictor.h_closure_measured = true;
    predictor.h_closure_residual = 1e-12;
    predictor.h_closure_limit = 1e-10;
    predictor.h_error_bound_measured = true;
    predictor.h_error_bound = 1e-12;
    predictor.h_error_budget = 1e-10;
    EXPECT_THROW(module_rt::prepare_accepted_curvature_stencil(history,stamp(3),predictor),std::invalid_argument);
    const auto predictor_rejected = module_rt::evaluate_accepted_curvature_predictor(history,stamp(3),predictor,1);
    EXPECT_FALSE(predictor_rejected.eligible);
    EXPECT_EQ(predictor_rejected.reason,module_rt::AcceptedCurvatureGateReason::acceptance_evidence);
}

TEST(AcceptedCurvatureHistory, MeasuredCurrentTrialNeedsNoFutureClosureAndNeverEntersHistory)
{
    auto h = matrix(2.0,1);
    auto other_spin = matrix(3.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h,&other_spin};
    module_rt::AcceptedCurvatureHistory history;
    module_rt::AcceptedCurvatureHistory strict;
    for (int step = 0; step < 3; ++step)
    {
        other_spin.get_atom_pair(0).get_pointer(0)[0] = Complex(step*step*step+1.0,2.0*step);
        s.get_atom_pair(0).get_pointer(0)[0] = 1.0+.1*step;
        history.append_measured(spins,s,stamp(step),measured(step));
        strict.append(spins,s,stamp(step),accepted());
    }
    other_spin.get_atom_pair(0).get_pointer(0)[0] = Complex(28.0,6.0);
    s.get_atom_pair(0).get_pointer(0)[0] = 1.3;
    const auto expected = module_rt::combine_accepted_curvature_hamiltonian(
        strict,other_spin,stamp(3),accepted(),1);
    for (int trial = 0; trial < 2; ++trial)
    {
        const auto result = module_rt::combine_measured_curvature_hamiltonian(history,other_spin,stamp(3),1);
        EXPECT_EQ(result.midpoint->get_atom_pair(0).get_pointer(0)[0],
                  expected.midpoint->get_atom_pair(0).get_pointer(0)[0]);
        EXPECT_EQ(result.first_derivative->get_atom_pair(0).get_pointer(0)[0],
                  expected.first_derivative->get_atom_pair(0).get_pointer(0)[0]);
        EXPECT_EQ(result.second_derivative->get_atom_pair(0).get_pointer(0)[0],
                  expected.second_derivative->get_atom_pair(0).get_pointer(0)[0]);
        EXPECT_EQ(result.third_derivative->get_atom_pair(0).get_pointer(0)[0],
                  expected.third_derivative->get_atom_pair(0).get_pointer(0)[0]);
        EXPECT_EQ(history.size(),3u);
        EXPECT_EQ(history.stamp(0).electronic_step,2);
    }
    const auto metric = module_rt::combine_measured_curvature_overlap_jets(history,s,stamp(3));
    const auto strict_metric = module_rt::combine_accepted_curvature_overlap_jets(strict,s,stamp(3),accepted());
    EXPECT_EQ(metric.midpoint->get_atom_pair(0).get_pointer(0)[0],
              strict_metric.midpoint->get_atom_pair(0).get_pointer(0)[0]);
    EXPECT_EQ(metric.first_derivative->get_atom_pair(0).get_pointer(0)[0],
              strict_metric.first_derivative->get_atom_pair(0).get_pointer(0)[0]);
    EXPECT_EQ(metric.second_derivative->get_atom_pair(0).get_pointer(0)[0],
              strict_metric.second_derivative->get_atom_pair(0).get_pointer(0)[0]);
    EXPECT_EQ(metric.third_derivative->get_atom_pair(0).get_pointer(0)[0],
              strict_metric.third_derivative->get_atom_pair(0).get_pointer(0)[0]);
    const auto midpoint = module_rt::combine_measured_curvature_overlap(history,s,stamp(3));
    EXPECT_EQ(midpoint->get_atom_pair(0).get_pointer(0)[0],metric.midpoint->get_atom_pair(0).get_pointer(0)[0]);
    EXPECT_EQ(other_spin.get_atom_pair(0).get_pointer(0)[0],Complex(28.0,6.0));
    EXPECT_EQ(history.copy_hamiltonian(0,1)->get_atom_pair(0).get_pointer(0)[0],Complex(9.0,4.0));
}

TEST(AcceptedCurvatureHistory, MeasuredTrialStillRejectsBadFrameSpinLayoutAndValues)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    EXPECT_THROW(module_rt::prepare_measured_curvature_stencil(history,stamp(0)),std::invalid_argument);
    for (int step = 0; step < 3; ++step)
    {
        history.append_measured(spins,s,stamp(step),measured(step));
    }
    auto bad_stamp = stamp(3);
    bad_stamp.frame_epoch += 1;
    EXPECT_THROW(module_rt::prepare_measured_curvature_stencil(history,bad_stamp),std::invalid_argument);
    bad_stamp = stamp(3);
    bad_stamp.source_version = stamp(2).source_version;
    EXPECT_THROW(module_rt::prepare_measured_curvature_stencil(history,bad_stamp),std::invalid_argument);
    bad_stamp = stamp(3);
    bad_stamp.time += .02;
    EXPECT_THROW(module_rt::prepare_measured_curvature_stencil(history,bad_stamp),std::invalid_argument);
    EXPECT_THROW(module_rt::combine_measured_curvature_hamiltonian(history,h,stamp(3),1),std::invalid_argument);
    auto bad_h = matrix(2.0,2);
    EXPECT_THROW(module_rt::combine_measured_curvature_hamiltonian(history,bad_h,stamp(3),0),std::invalid_argument);
    auto nonfinite_h = matrix(Complex(std::numeric_limits<double>::infinity(),0.0),1);
    EXPECT_THROW(module_rt::combine_measured_curvature_hamiltonian(history,nonfinite_h,stamp(3),0),std::invalid_argument);
    Parallel_Orbitals foreign_owner;
    auto wrong_owner_h = matrix(2.0,1);
    wrong_owner_h.get_atom_pair(0).set_paraV(&foreign_owner);
    EXPECT_THROW(module_rt::combine_measured_curvature_hamiltonian(history,wrong_owner_h,stamp(3),0),std::invalid_argument);
    auto bad_s = matrix(Complex(0.0,std::numeric_limits<double>::quiet_NaN()),0);
    EXPECT_THROW(module_rt::combine_measured_curvature_overlap_jets(history,bad_s,stamp(3)),std::invalid_argument);
    EXPECT_EQ(history.size(),3u);
    EXPECT_EQ(history.stamp(0).electronic_step,2);
}

TEST(AcceptedCurvatureHistory, StencilRejectsWarmupGridAndTrialEvidence)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        history.append(spins,s,stamp(step),evidence);
    }
    auto trial = stamp(3);
    trial.time += .001;
    EXPECT_THROW(module_rt::prepare_accepted_curvature_stencil(history,trial,evidence),std::invalid_argument);
    trial = stamp(3);
    auto bad = evidence;
    bad.physical_scf_converged = false;
    EXPECT_THROW(module_rt::prepare_accepted_curvature_stencil(history,trial,bad),std::invalid_argument);
    module_rt::AcceptedCurvatureHistory warmup;
    warmup.append(spins,s,stamp(0),evidence);
    EXPECT_THROW(module_rt::prepare_accepted_curvature_stencil(warmup,trial,evidence),std::invalid_argument);
}

TEST(AcceptedCurvatureHistory, KnownHamiltonianErrorsCancelOrSaturateCurvatureBound)
{
    // Controlled H errors, not scf_thr values or a claim about SCF noise signs.
    // M=diag(1,-1)/sqrt(2) has unit Frobenius norm. A common offset cancels;
    // signs (+,-,+,-) in trial/latest/age1/age2 order attain 8*epsilon/h^2.
    const double inverse_root_two = 1.0 / std::sqrt(2.0);
    for (const double epsilon_h : {1e-7, 1e-10})
    {
        double previous_amplification = 0.0;
        for (const double hstep : {.2, .1})
        {
            for (const bool alternating : {false, true})
            {
                module_rt::AcceptedCurvatureHistory clean_history;
                module_rt::AcceptedCurvatureHistory noisy_history;
                auto overlap = matrix2({{1.0, 0.0, 0.0, 1.0}}, 0);
                auto clean_evidence = accepted();
                clean_evidence.h_closure_residual = 0.0;
                clean_evidence.h_error_bound = 0.0;
                auto noisy_evidence = clean_evidence;
                noisy_evidence.h_error_bound = epsilon_h;
                noisy_evidence.h_error_budget = epsilon_h;
                for (int step = 0; step < 3; ++step)
                {
                    const auto node = stamp_at(step, hstep);
                    const double coefficient = .4 + .2 * node.time + .3 * node.time * node.time;
                    double sign = 1.0;
                    if (alternating && step % 2 == 0)
                    {
                        sign = -1.0;
                    }
                    const double clean_value = coefficient * inverse_root_two;
                    const double noisy_value = (coefficient + sign * epsilon_h) * inverse_root_two;
                    const std::array<Complex, 4> clean_values{{clean_value, 0.0, 0.0, -clean_value}};
                    const std::array<Complex, 4> noisy_values{{noisy_value, 0.0, 0.0, -noisy_value}};
                    auto clean_h = matrix2(clean_values, 0);
                    auto noisy_h = matrix2(noisy_values, 0);
                    const std::vector<const Container*> clean_spins{&clean_h};
                    const std::vector<const Container*> noisy_spins{&noisy_h};
                    clean_history.append(clean_spins, overlap, node, clean_evidence);
                    noisy_history.append(noisy_spins, overlap, node, noisy_evidence);
                }
                const auto trial_node = stamp_at(3, hstep);
                const double coefficient = .4 + .2 * trial_node.time + .3 * trial_node.time * trial_node.time;
                const double clean_value = coefficient * inverse_root_two;
                const double noisy_value = (coefficient + epsilon_h) * inverse_root_two;
                const std::array<Complex, 4> clean_values{{clean_value, 0.0, 0.0, -clean_value}};
                const std::array<Complex, 4> noisy_values{{noisy_value, 0.0, 0.0, -noisy_value}};
                auto clean_h = matrix2(clean_values, 0);
                auto noisy_h = matrix2(noisy_values, 0);
                const auto clean = module_rt::combine_accepted_curvature_hamiltonian(
                    clean_history, clean_h, trial_node, clean_evidence);
                const auto noisy = module_rt::combine_accepted_curvature_hamiltonian(
                    noisy_history, noisy_h, trial_node, noisy_evidence);
                const auto stencil = module_rt::prepare_accepted_curvature_stencil(
                    noisy_history, trial_node, noisy_evidence);
                const auto* clean_data = clean.second_derivative->get_atom_pair(0).get_pointer(0);
                const auto* noisy_data = noisy.second_derivative->get_atom_pair(0).get_pointer(0);
                const auto* clean_end = clean_data + 4;
                const auto* noisy_end = noisy_data + 4;
                const std::vector<Complex> clean_second(clean_data, clean_end);
                const std::vector<Complex> noisy_second(noisy_data, noisy_end);
                const double exact_diagonal = .6 * inverse_root_two;
                const std::vector<Complex> exact_second{exact_diagonal, 0.0, 0.0, -exact_diagonal};
                const double clean_error = distance(clean_second, exact_second);
                const double curvature_error = distance(noisy_second, clean_second);
                const double bound = 8.0 * epsilon_h / (hstep * hstep);
                // Cancellation of O(1) matrix entries incurs roundoff/h^2.
                const double roundoff = 64.0 * std::numeric_limits<double>::epsilon() / (hstep * hstep);
                EXPECT_LE(clean_error, roundoff);
                EXPECT_NEAR(stencil.second_derivative_error_bound, bound, roundoff);
                EXPECT_LE(curvature_error, bound + roundoff);
                if (alternating)
                {
                    EXPECT_NEAR(curvature_error, bound, roundoff);
                    if (previous_amplification > 0.0)
                    {
                        const double expected_amplification = 4.0 * previous_amplification;
                        EXPECT_NEAR(curvature_error, expected_amplification, 2.0 * roundoff);
                    }
                    previous_amplification = curvature_error;
                }
                else
                {
                    EXPECT_LE(curvature_error, roundoff);
                }
                EXPECT_EQ(clean_history.size(), 3u);
                EXPECT_EQ(noisy_history.size(), 3u);
            }
        }
    }
}

TEST(AcceptedCurvatureHistory, AppliesStencilToCurrentTrialWithoutMutatingInputs)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step+1.0;
        history.append(spins,s,stamp(step),evidence);
    }
    auto current = matrix(5.0,1);
    auto combination = module_rt::combine_accepted_curvature_hamiltonian(
        history,current,stamp(3),evidence);
    ASSERT_NE(combination.midpoint,nullptr);
    EXPECT_EQ(combination.midpoint->get_atom_pair(0).get_pointer(0)[0],Complex(4.5,0.0));
    EXPECT_NEAR(combination.first_derivative->get_atom_pair(0).get_pointer(0)[0].real(),50.0,1e-12);
    EXPECT_NEAR(combination.second_derivative->get_atom_pair(0).get_pointer(0)[0].real(),0.0,1e-12);
    EXPECT_NEAR(combination.third_derivative->get_atom_pair(0).get_pointer(0)[0].real(),0.0,1e-9);
    module_rt::CurvatureTrialEvidence predictor;
    predictor.h_closure_measured = true;
    predictor.h_closure_limit = 1e-8;
    predictor.h_error_bound_measured = true;
    predictor.h_error_budget = 1e-8;
    const auto predictor_combination = module_rt::combine_accepted_curvature_hamiltonian(
        history,current,stamp(3),predictor);
    EXPECT_EQ(predictor_combination.midpoint->get_atom_pair(0).get_pointer(0)[0],
              combination.midpoint->get_atom_pair(0).get_pointer(0)[0]);
    auto predictor_current_overlap = matrix(4.0,0);
    const auto predictor_overlap = module_rt::combine_accepted_curvature_overlap_jets(
        history,predictor_current_overlap,stamp(3),predictor);
    EXPECT_NEAR(predictor_overlap.midpoint->get_atom_pair(0).get_pointer(0)[0].real(),3.5,1e-12);
    EXPECT_EQ(current.get_atom_pair(0).get_pointer(0)[0],Complex(5.0,0.0));
    EXPECT_EQ(history.copy_hamiltonian(0,0)->get_atom_pair(0).get_pointer(0)[0],Complex(4.0,0.0));
    auto incompatible = matrix(5.0,2);
    EXPECT_THROW(module_rt::combine_accepted_curvature_hamiltonian(
        history,incompatible,stamp(3),evidence),std::invalid_argument);
    auto nonfinite = matrix(5.0,1);
    nonfinite.get_atom_pair(0).get_pointer(0)[0] = Complex(std::numeric_limits<double>::quiet_NaN(),0.0);
    EXPECT_THROW(module_rt::combine_accepted_curvature_hamiltonian(
        history,nonfinite,stamp(3),evidence),std::invalid_argument);
    auto current_overlap = matrix(4.0,0);
    auto midpoint_overlap = module_rt::combine_accepted_curvature_overlap(
        history,current_overlap,stamp(3),evidence);
    EXPECT_EQ(midpoint_overlap->get_atom_pair(0).get_pointer(0)[0],Complex(3.5,0.0));
    auto overlap_jets = module_rt::combine_accepted_curvature_overlap_jets(
        history,current_overlap,stamp(3),evidence);
    EXPECT_NEAR(overlap_jets.first_derivative->get_atom_pair(0).get_pointer(0)[0].real(),50.0,1e-12);
    EXPECT_NEAR(overlap_jets.second_derivative->get_atom_pair(0).get_pointer(0)[0].real(),0.0,1e-12);
    EXPECT_NEAR(overlap_jets.third_derivative->get_atom_pair(0).get_pointer(0)[0].real(),0.0,1e-9);
    EXPECT_EQ(current_overlap.get_atom_pair(0).get_pointer(0)[0],Complex(4.0,0.0));
}

TEST(AcceptedCurvatureHistory, FoldsMatchedHistoryJetsThroughExistingPhaseRule)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,1);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step+1.0;
        history.append(spins,s,stamp(step),evidence);
    }
    auto current_h = matrix(5.0,1);
    auto current_s = matrix(4.0,1);
    const ModuleBase::Vector3<double> k(.13,0.0,0.0);
    const ModuleBase::Matrix3 lattice(1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0);
    const ModuleBase::Vector3<double> a(.07,0.0,0.0);
    const ModuleBase::Vector3<double> e(.02,0.0,0.0);
    const ModuleBase::Vector3<double> edot(.003,0.0,0.0);
    const ModuleBase::Vector3<double> eddot(.004,0.0,0.0);
    const auto result = module_rt::fold_accepted_curvature_jets(
        history,current_h,current_s,stamp(3),evidence,k,lattice,1.0,a,e,edot,eddot,1,1,0);
    ASSERT_EQ(result.hamiltonian.total_derivatives[0].size(),1u);
    const double phase_angle = 2.0*ModuleBase::PI*k.x+a.x;
    const Complex phase(std::cos(phase_angle),std::sin(phase_angle));
    EXPECT_NEAR(std::abs(result.hamiltonian.total_derivatives[0][0]-Complex(4.5,0.0)*phase),0.0,1e-12);
    EXPECT_NEAR(std::abs(result.overlap.total_derivatives[0][0]-Complex(3.5,0.0)*phase),0.0,1e-12);
    const Complex expected_first_difference(0.0,-0.02);
    EXPECT_NEAR(std::abs(result.hamiltonian.total_derivatives[1][0]
        -result.overlap.total_derivatives[1][0]-expected_first_difference*phase),0.0,1e-10);
    ASSERT_EQ(result.hamiltonian_third.third_derivative.size(),1u);
    ASSERT_EQ(result.overlap_third.third_derivative.size(),1u);
    const Complex expected_third_difference(-3.0*.02*.003,
        .02*.02*.02-.004);
    EXPECT_NEAR(std::abs(result.hamiltonian_third.third_derivative[0]
        -result.overlap_third.third_derivative[0]-expected_third_difference*phase),0.0,1e-9);
}

TEST(AcceptedCurvatureHistory, BuildsOwnedMidpointBlocksFromAcceptedHistory)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,1);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step+1.0;
        history.append(spins,s,stamp(step),evidence);
    }
    auto current_h = matrix(5.0,1);
    auto current_s = matrix(4.0,1);
    const ModuleBase::Vector3<double> zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 identity;
    const auto result = module_rt::build_accepted_curvature_midpoint(
        history,current_h,current_s,stamp(3),evidence,
        ModuleBase::Vector3<double>(.13,0.0,0.0),identity,1.0,
        zero,zero,zero,zero,1,1,0);
    ASSERT_EQ(result.rows,1);
    ASSERT_EQ(result.columns,1);
    ASSERT_EQ(result.hamiltonian.size(),1u);
    ASSERT_EQ(result.overlap.size(),1u);
    const Complex phase(std::cos(2.0*ModuleBase::PI*.13),std::sin(2.0*ModuleBase::PI*.13));
    EXPECT_NEAR(std::abs(result.hamiltonian[0]-Complex(4.5,0.0)*phase),0.0,1e-12);
    EXPECT_NEAR(std::abs(result.overlap[0]-Complex(3.5,0.0)*phase),0.0,1e-12);
}

TEST(AcceptedCurvatureHistory, BuildsMidpointFromRealCurrentBlocksByExplicitPromotion)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,1);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step+1.0;
        history.append(spins,s,stamp(step),evidence);
    }
    const auto current_h = real_matrix(5.0,1);
    const auto current_s = real_matrix(4.0,1);
    const ModuleBase::Vector3<double> zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 identity;
    const auto result = module_rt::build_accepted_curvature_midpoint(
        history,current_h,current_s,stamp(3),evidence,
        ModuleBase::Vector3<double>(.13,0.0,0.0),identity,1.0,
        zero,zero,zero,zero,1,1,0);
    const Complex phase(std::cos(2.0*ModuleBase::PI*.13),std::sin(2.0*ModuleBase::PI*.13));
    ASSERT_EQ(result.hamiltonian.size(),1u);
    EXPECT_NEAR(std::abs(result.hamiltonian[0]-Complex(4.5,0.0)*phase),0.0,1e-12);
    EXPECT_NEAR(std::abs(result.overlap[0]-Complex(3.5,0.0)*phase),0.0,1e-12);
}

TEST(AcceptedCurvatureHistory, BuildsPredictorMidpointWithoutAcceptingTrial)
{
    auto h = matrix(2.0, 1);
    auto s = matrix(1.0, 1);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step + 2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step + 1.0;
        history.append(spins, s, stamp(step), evidence);
    }
    const auto current_h = real_matrix(5.0, 1);
    const auto current_s = real_matrix(4.0, 1);
    const auto promoted_h = module_rt::promote_real_curvature_container(current_h);
    const auto promoted_s = module_rt::promote_real_curvature_container(current_s);
    module_rt::CurvatureTrialEvidence trial;
    trial.h_closure_measured = true;
    trial.h_closure_residual = 1e-10;
    trial.h_closure_limit = 1e-8;
    trial.h_error_bound_measured = true;
    trial.h_error_bound = 1e-10;
    trial.h_error_budget = 1e-8;
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> k(.13, 0.0, 0.0);
    const ModuleBase::Matrix3 lattice;
    const auto current_stamp = stamp(3);
    const auto real_result = module_rt::build_accepted_curvature_midpoint(
        history, current_h, current_s, current_stamp, trial,
        k, lattice, 1.0, zero, zero, zero, zero, 1, 1, 0, 0);
    const auto complex_result = module_rt::build_accepted_curvature_midpoint(
        history, *promoted_h, *promoted_s, current_stamp, trial,
        k, lattice, 1.0, zero, zero, zero, zero, 1, 1, 0, 0);
    EXPECT_EQ(real_result.hamiltonian, complex_result.hamiltonian);
    EXPECT_EQ(real_result.overlap, complex_result.overlap);
    const Complex phase(std::cos(2.0 * ModuleBase::PI * .13),
                        std::sin(2.0 * ModuleBase::PI * .13));
    EXPECT_NEAR(std::abs(real_result.hamiltonian[0] - 4.5 * phase), 0.0, 1e-12);
    EXPECT_NEAR(std::abs(real_result.overlap[0] - 3.5 * phase), 0.0, 1e-12);
    EXPECT_EQ(history.size(), 3u);
    EXPECT_EQ(history.stamp(0).electronic_step, 2);
    EXPECT_EQ(current_h.get_atom_pair(0).get_pointer(0)[0], 5.0);
    trial.h_error_bound_measured = false;
    EXPECT_THROW(module_rt::build_accepted_curvature_midpoint(
        history, current_h, current_s, current_stamp, trial,
        k, lattice, 1.0, zero, zero, zero, zero, 1, 1, 0, 0), std::invalid_argument);
    EXPECT_EQ(history.stamp(0).electronic_step, 2);
}

TEST(AcceptedCurvatureHistory, SeparatesAcceptedHistoryFromCurrentTrialEligibility)
{
    auto h = matrix(2.0,0);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, stamp(0), evidence, 1).reason,
              module_rt::AcceptedCurvatureGateReason::warmup);
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step + 2.0;
        history.append(spins, s, stamp(step), evidence);
    }
    const auto ready = module_rt::evaluate_accepted_curvature_trial(
        history, stamp(3), evidence, 1);
    EXPECT_TRUE(ready.eligible);
    EXPECT_EQ(ready.reason, module_rt::AcceptedCurvatureGateReason::eligible);
    EXPECT_EQ(history.size(), 3u);
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, stamp(3), evidence, 2).reason,
              module_rt::AcceptedCurvatureGateReason::spin_coverage);
    auto wrong_step = stamp(4);
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, wrong_step, evidence, 1).reason,
              module_rt::AcceptedCurvatureGateReason::chronology);
    auto unresolved_clock = stamp(3);
    unresolved_clock.time = history.stamp(0).time;
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, unresolved_clock, evidence, 1).reason,
              module_rt::AcceptedCurvatureGateReason::chronology);
    auto invalid_stamp = stamp(3);
    invalid_stamp.time = std::numeric_limits<double>::infinity();
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, invalid_stamp, evidence, 1).reason,
              module_rt::AcceptedCurvatureGateReason::invalid_current_stamp);
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, stamp(3), evidence, 0).reason,
              module_rt::AcceptedCurvatureGateReason::invalid_spin_count);
    auto rejected = evidence;
    rejected.physical_scf_converged = false;
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_trial(
                  history, stamp(3), rejected, 1).reason,
              module_rt::AcceptedCurvatureGateReason::acceptance_evidence);
    module_rt::CurvatureTrialEvidence predictor;
    predictor.h_closure_measured = true;
    predictor.h_closure_residual = 1e-10;
    predictor.h_closure_limit = 1e-8;
    predictor.h_error_bound_measured = true;
    predictor.h_error_bound = 1e-10;
    predictor.h_error_budget = 1e-8;
    const auto predicted = module_rt::evaluate_accepted_curvature_predictor(
        history, stamp(3), predictor, 1);
    EXPECT_TRUE(predicted.eligible);
    EXPECT_EQ(predicted.reason, module_rt::AcceptedCurvatureGateReason::eligible);
    predictor.h_error_bound = 1e-6;
    EXPECT_EQ(module_rt::evaluate_accepted_curvature_predictor(
                  history, stamp(3), predictor, 1).reason,
              module_rt::AcceptedCurvatureGateReason::acceptance_evidence);
    predictor.h_error_bound = 1e-10;
    const auto selected_predictor = module_rt::select_curvature_operator(
        history, stamp(3), &rejected, &predictor, true, 1);
    EXPECT_TRUE(selected_predictor.eligible);
    EXPECT_EQ(selected_predictor.operator_kind, module_rt::CurvatureOperatorKind::predictor);
    const auto selected_accepted = module_rt::select_curvature_operator(
        history, stamp(3), &evidence, &predictor, true, 1);
    EXPECT_TRUE(selected_accepted.eligible);
    EXPECT_EQ(selected_accepted.operator_kind, module_rt::CurvatureOperatorKind::accepted);
    const auto disabled_predictor = module_rt::select_curvature_operator(
        history, stamp(3), &rejected, &predictor, false, 1);
    EXPECT_FALSE(disabled_predictor.eligible);
}

#ifdef __MPI
#include <mpi.h>

namespace
{
struct MpiTestInitializer
{
    bool owns_mpi = false;

    MpiTestInitializer()
    {
        // The ordinary native fixture is also compiled with the MPI feature
        // definitions, but is intentionally run without an MPI launcher.
        // Initialise MPI only for an actual multi-process launcher so that
        // death tests remain safe in the native run.
        const bool launched = std::getenv("OMPI_COMM_WORLD_SIZE") != nullptr
            || std::getenv("PMI_SIZE") != nullptr;
        if (!launched)
        {
            return;
        }
        int initialized = 0;
        MPI_Initialized(&initialized);
        if (!initialized)
        {
            MPI_Init(nullptr, nullptr);
            owns_mpi = true;
        }
    }

    ~MpiTestInitializer()
    {
        int finalized = 0;
        if (owns_mpi)
        {
            MPI_Finalized(&finalized);
            if (!finalized)
            {
                MPI_Finalize();
            }
        }
    }
};

const MpiTestInitializer mpi_test_initializer{};
}

TEST(AcceptedCurvatureHistory, AttachesMidpointBuffersToMatchingBlacsLayout)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    Parallel_Orbitals layout;
    layout.set(1, 1, 1, context);
    module_rt::AcceptedCurvatureMidpoint midpoint;
    midpoint.rows = layout.nrow;
    midpoint.columns = layout.ncol;
    midpoint.hamiltonian.assign(static_cast<std::size_t>(layout.nloc), Complex(1.0, 0.0));
    midpoint.overlap.assign(static_cast<std::size_t>(layout.nloc), Complex(2.0, 0.0));
    const auto view = module_rt::attach_accepted_curvature_midpoint(midpoint, layout);
    EXPECT_EQ(view.h.p, midpoint.hamiltonian.data());
    EXPECT_EQ(view.s.p, midpoint.overlap.data());
    EXPECT_EQ(view.h.desc, layout.desc);
    midpoint.rows = 2;
    EXPECT_THROW(module_rt::attach_accepted_curvature_midpoint(midpoint, layout), std::invalid_argument);
    Cblacs_gridexit(context);
}

TEST(AcceptedCurvatureHistory, KeepsPerKOwnersAliveUntilBatchViewsAreConsumed)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, 1, size);
    Parallel_Orbitals layout;
    layout.set(1, 1, 1, context);

    auto make_midpoint = [&layout](double value) {
        auto midpoint = std::unique_ptr<module_rt::AcceptedCurvatureMidpoint>(
            new module_rt::AcceptedCurvatureMidpoint);
        midpoint->rows = layout.nrow;
        midpoint->columns = layout.ncol;
        midpoint->hamiltonian.assign(static_cast<std::size_t>(layout.nloc), Complex(value, 0.0));
        midpoint->overlap.assign(static_cast<std::size_t>(layout.nloc), Complex(value + 1.0, 0.0));
        return midpoint;
    };

    module_rt::AcceptedCurvatureMidpointBatch batch(2);
    batch.append(make_midpoint(1.0), 0, 1);
    batch.append(make_midpoint(3.0), 1, 0);
    EXPECT_FALSE(batch.finalized());
    EXPECT_THROW(batch.views(), std::logic_error);
    batch.finalize(layout);
    ASSERT_EQ(batch.size(), 2u);
    const auto& views = batch.views();
    const auto& slots = batch.slots();
    ASSERT_EQ(views.size(), 2u);
    ASSERT_EQ(slots.size(), 2u);
    EXPECT_EQ(slots[0].k_index, 0u);
    EXPECT_EQ(slots[0].spin, 1u);
    EXPECT_EQ(slots[1].k_index, 1u);
    EXPECT_EQ(slots[1].spin, 0u);
    // A 1x1 global matrix on a 1xN BLACS grid has zero local
    // columns on the other ranks. Metadata/lifetime checks still apply there,
    // but reading element zero of the empty owner is invalid.
    if (layout.nloc > 0)
    {
        EXPECT_EQ(views[0].h.p[0], Complex(1.0, 0.0));
        EXPECT_EQ(views[1].h.p[0], Complex(3.0, 0.0));
    }
    EXPECT_THROW(batch.append(make_midpoint(5.0), 2, 0), std::logic_error);
    module_rt::AcceptedCurvatureMidpointBatch wrong_order(2);
    wrong_order.append(make_midpoint(1.0), 1, 0);
    wrong_order.append(make_midpoint(3.0), 0, 1);
    EXPECT_THROW(wrong_order.finalize(layout), std::invalid_argument);
    Cblacs_gridexit(context);
}

TEST(AcceptedCurvatureHistory, CollectiveReadinessRejectsRankDisagreement)
{
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized)
    {
        GTEST_SKIP() << "Requires MPI launcher";
    }
    int rank = 0;
    int size = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size < 2)
    {
        GTEST_SKIP() << "Requires at least two MPI ranks";
    }
    module_rt::AcceptedCurvatureGateResult local{
        rank == 0,
        rank == 0 ? module_rt::AcceptedCurvatureGateReason::eligible
                  : module_rt::AcceptedCurvatureGateReason::warmup};
    local.operator_kind = rank == 0 ? module_rt::CurvatureOperatorKind::accepted
                                    : module_rt::CurvatureOperatorKind::none;
    const auto reduced = module_rt::collective_curvature_readiness(local);
    EXPECT_FALSE(reduced.eligible);
    EXPECT_EQ(reduced.reason, module_rt::AcceptedCurvatureGateReason::rank_disagreement);
    EXPECT_EQ(reduced.operator_kind, module_rt::CurvatureOperatorKind::none);
}

TEST(AcceptedCurvatureHistory, CollectiveReadinessAcceptsUniformPredictor)
{
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized)
    {
        GTEST_SKIP() << "Requires MPI launcher";
    }
    module_rt::AcceptedCurvatureGateResult local{
        true, module_rt::AcceptedCurvatureGateReason::eligible};
    local.operator_kind = module_rt::CurvatureOperatorKind::predictor;
    const auto reduced = module_rt::collective_curvature_readiness(local);
    EXPECT_TRUE(reduced.eligible);
    EXPECT_EQ(reduced.reason, module_rt::AcceptedCurvatureGateReason::eligible);
    EXPECT_EQ(reduced.operator_kind, module_rt::CurvatureOperatorKind::predictor);
}

TEST(AcceptedCurvatureHistory, CollectiveReadinessRejectsEligibleNoneKind)
{
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized)
    {
        GTEST_SKIP() << "Requires MPI launcher";
    }
    module_rt::AcceptedCurvatureGateResult local{
        true, module_rt::AcceptedCurvatureGateReason::eligible};
    local.operator_kind = module_rt::CurvatureOperatorKind::none;
    const auto reduced = module_rt::collective_curvature_readiness(local);
    EXPECT_FALSE(reduced.eligible);
    EXPECT_EQ(reduced.reason, module_rt::AcceptedCurvatureGateReason::rank_disagreement);
    EXPECT_EQ(reduced.operator_kind, module_rt::CurvatureOperatorKind::none);
}
#endif

TEST(AcceptedCurvatureHistory, SendsFoldedOverlapJetsToMetricRoot)
{
    auto h = matrix(2.0,0);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        h.get_atom_pair(0).get_pointer(0)[0] = step+2.0;
        s.get_atom_pair(0).get_pointer(0)[0] = step+1.0;
        history.append(spins,s,stamp(step),evidence);
    }
    auto current_h = matrix(5.0,0);
    auto current_s = matrix(4.0,0);
    const ModuleBase::Vector3<double> zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 identity;
    const auto folded = module_rt::fold_accepted_curvature_jets(
        history,current_h,current_s,stamp(3),evidence,zero,identity,1.0,
        zero,zero,zero,zero,1,1,0);
    module_rt::MetricRootJetSettings settings;
    settings.residual_tolerance = 1e-8;
    const auto root = module_rt::metric_root_from_accepted_curvature(folded,1,settings);
    EXPECT_EQ(root.eigensolves,1);
    EXPECT_NEAR(root.derivatives[0][0].real(),std::sqrt(3.5),1e-12);
    EXPECT_NEAR(root.reconstruction_residuals[0],0.0,1e-12);
}

TEST(AcceptedCurvatureHistory, SendsFoldedHamiltonianJetsToPhysicalGenerator)
{
    module_rt::AcceptedCurvatureFoldedJets folded;
    folded.hamiltonian.total_derivatives[0] = {Complex(.4,0.0)};
    folded.hamiltonian.total_derivatives[1] = {Complex(0.0,0.0)};
    folded.hamiltonian.total_derivatives[2] = {Complex(0.0,0.0)};
    module_rt::MetricRootJet root;
    root.derivatives[0] = {Complex(1.0,0.0)};
    root.derivatives[1] = {Complex(0.0,0.0)};
    root.derivatives[2] = {Complex(0.0,0.0)};
    root.derivatives[3] = {Complex(0.0,0.0)};
    root.inverse_root = {Complex(1.0,0.0)};
    const auto generator = module_rt::physical_generator_from_accepted_curvature(
        folded,root,1,1e-12);
    EXPECT_NEAR(generator.physical_derivatives[0][0].real(),0.0,1e-12);
    EXPECT_NEAR(generator.physical_derivatives[0][0].imag(),-.4,1e-12);
    EXPECT_LT(generator.compatibility_residuals[0],1e-12);
    EXPECT_LT(generator.antihermitian_residuals[0],1e-12);
    const auto defect = module_rt::actual_map_defect_from_accepted_curvature(
        folded,root,{Complex(0.0,0.0)},1,1e-12);
    EXPECT_LT(defect.zeroth_residual,1e-12);
    EXPECT_LT(defect.first_residual,1e-12);
    EXPECT_LT(defect.second_residual,1e-12);
}

TEST(AcceptedCurvatureHistory, ExplicitCommonPhaseL2FeedsCorrectedEndpoint)
{
    module_rt::AcceptedCurvatureFoldedJets folded;
    folded.overlap.total_derivatives[0] = {Complex(1.0,0.0)};
    folded.overlap.total_derivatives[1] = {Complex(0.0,0.0)};
    folded.overlap.total_derivatives[2] = {Complex(0.0,0.0)};
    folded.hamiltonian.total_derivatives[0] = {Complex(.4,0.0)};
    folded.hamiltonian.total_derivatives[1] = {Complex(0.0,0.0)};
    folded.hamiltonian.total_derivatives[2] = {Complex(0.0,0.0)};
    module_rt::MetricRootJet root;
    root.derivatives[0] = {Complex(1.0,0.0)};
    root.derivatives[1] = {Complex(0.0,0.0)};
    root.derivatives[2] = {Complex(0.0,0.0)};
    root.derivatives[3] = {Complex(0.0,0.0)};
    root.inverse_root = {Complex(1.0,0.0)};
    const auto stage = module_rt::common_phase_stage_from_accepted_curvature(
        folded,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},1,1e-12);
    EXPECT_NEAR(stage.stage_quadratic_coefficient[0].real(),0.0,1e-12);
    EXPECT_NEAR(stage.stage_quadratic_coefficient[0].imag(),-.1,1e-12);
    module_rt::CurvatureStageErrorEvidence evidence;
    evidence.derivative_provider_closed = true;
    evidence.l2_error_bound = 1e-8;
    evidence.l2_error_budget = 1e-7;
    evidence.noise_bound = 2e-9;
    evidence.noise_budget = 1e-8;
    const auto gated = module_rt::common_phase_stage_with_error_gate(
        folded,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},evidence,1,1e-12);
    EXPECT_NEAR(gated.stage.stage_quadratic_coefficient[0].imag(),-.1,1e-12);
    EXPECT_EQ(gated.l2_error_bound,evidence.l2_error_bound);
    auto rejected = evidence;
    rejected.derivative_provider_closed = false;
    EXPECT_THROW(module_rt::common_phase_stage_with_error_gate(
        folded,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},rejected,1,1e-12),std::invalid_argument);
    rejected = evidence;
    rejected.noise_bound = 2e-8;
    EXPECT_THROW(module_rt::common_phase_stage_with_error_gate(
        folded,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},rejected,1,1e-12),std::invalid_argument);
    const auto defect = module_rt::corrected_endpoint_from_accepted_curvature(
        folded,root,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},1,1e-12);
    EXPECT_TRUE(std::isfinite(defect.zeroth_residual));
    EXPECT_TRUE(std::isfinite(defect.second_residual));
    const auto gated_defect = module_rt::corrected_endpoint_with_error_gate(
        folded,root,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},evidence,1,1e-12);
    EXPECT_TRUE(std::isfinite(gated_defect.second_residual));
    rejected = evidence;
    rejected.derivative_provider_closed = false;
    EXPECT_THROW(module_rt::corrected_endpoint_with_error_gate(
        folded,root,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},rejected,1,1e-12),std::invalid_argument);
    rejected = evidence;
    rejected.noise_bound = 2e-8;
    EXPECT_THROW(module_rt::corrected_endpoint_with_error_gate(
        folded,root,{Complex(1.0,0.0)},{Complex(0.0,0.0)},{Complex(0.0,0.0)},
        {Complex(.8,0.0)},rejected,1,1e-12),std::invalid_argument);
}

TEST(AcceptedCurvatureHistory, SyntheticTimeDependentProviderClosesBridge)
{
    const ModuleBase::Vector3<double> zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 identity;
    const std::vector<double> timesteps = {0.2,0.1,0.05};
    double previous = 0.0;
    double previous_corrected_error = 0.0;
    for (const double timestep : timesteps)
    {
        module_rt::AcceptedCurvatureHistory history;
        const auto evidence = accepted();
        for (int step = 0; step < 3; ++step)
        {
            const double time = stamp_at(step,timestep).time;
            auto h = matrix(synthetic_hamiltonian(time),0);
            auto s = matrix(Complex(synthetic_overlap(time),0.0),0);
            const std::vector<const Container*> spins = {&h};
            history.append(spins,s,stamp_at(step,timestep),evidence);
        }
        const double current_time = stamp_at(3,timestep).time;
        auto current_h = matrix(synthetic_hamiltonian(current_time),0);
        auto current_s = matrix(Complex(synthetic_overlap(current_time),0.0),0);
        const auto folded = module_rt::fold_accepted_curvature_jets(
            history,current_h,current_s,stamp_at(3,timestep),evidence,zero,identity,1.0,
            zero,zero,zero,zero,1,1,0);
        module_rt::MetricRootJetSettings settings;
        settings.residual_tolerance = 1.0e-5;
        const auto root = module_rt::metric_root_from_accepted_curvature(folded,1,settings);
        const auto generator = module_rt::physical_generator_from_accepted_curvature(
            folded,root,1,0.9);
        const double residual = generator.compatibility_residuals[2];
        ASSERT_TRUE(std::isfinite(residual));
        ASSERT_TRUE(std::isfinite(generator.antihermitian_residuals[2]));
        ASSERT_TRUE(std::isfinite(generator.inverse_derivative_residuals[2]));
        const double midpoint_time = 1.0 - .5*timestep;
        const std::vector<Complex> inverse_overlap = {
            Complex(1.0/folded.overlap.total_derivatives[0][0].real(),0.0)};
        const std::vector<Complex> fixed_phase_curvature = {
            synthetic_hamiltonian_second_derivative(midpoint_time)};
        module_rt::CurvatureStageErrorEvidence stage_evidence;
        stage_evidence.derivative_provider_closed = true;
        stage_evidence.l2_error_bound = 1e-12;
        stage_evidence.l2_error_budget = 1e-6;
        stage_evidence.noise_bound = 1e-12;
        stage_evidence.noise_budget = 1e-6;
        const auto corrected = module_rt::corrected_endpoint_with_error_gate(
            folded,root,inverse_overlap,{Complex(0.0,0.0)},{Complex(0.0,0.0)},
            fixed_phase_curvature,stage_evidence,1,0.9);
        const auto raw = module_rt::actual_map_defect_from_accepted_curvature(
            folded,root,{Complex(0.0,0.0)},1,0.9);
        const double true_time = midpoint_time;
        const double true_s0 = synthetic_overlap(true_time);
        const double true_s1 = synthetic_overlap_dot(true_time);
        const double true_s2 = synthetic_overlap_second_dot(true_time);
        const double true_s3 = synthetic_overlap_third_dot(true_time);
        module_rt::AcceptedCurvatureFoldedJets exact;
        exact.overlap.total_derivatives[0] = {Complex(true_s0,0.0)};
        exact.overlap.total_derivatives[1] = {Complex(true_s1,0.0)};
        exact.overlap.total_derivatives[2] = {Complex(true_s2,0.0)};
        exact.overlap_third.third_derivative = {Complex(true_s3,0.0)};
        exact.hamiltonian.total_derivatives[0] = {synthetic_hamiltonian(true_time)};
        exact.hamiltonian.total_derivatives[1] = {
            Complex(.4*true_s1,-.5*true_s2)};
        exact.hamiltonian.total_derivatives[2] = {
            synthetic_hamiltonian_second_derivative(true_time)};
        exact.hamiltonian_third.third_derivative = {
            Complex(.4*true_s3,-.5*(.24))};
        module_rt::MetricRootJetSettings exact_settings;
        exact_settings.residual_tolerance = 1e-11;
        const auto exact_root = module_rt::metric_root_from_accepted_curvature(
            exact,1,exact_settings);
        const auto exact_stage = module_rt::common_phase_stage_from_accepted_curvature(
            exact,{Complex(1.0/true_s0,0.0)},{Complex(0.0,0.0)},
            {Complex(0.0,0.0)},{synthetic_hamiltonian_second_derivative(true_time)},1,1e-11);
        const auto reference = module_rt::actual_map_defect_from_accepted_curvature(
            exact,exact_root,exact_stage.stage_quadratic_coefficient,1,1e-9);
        const double raw_error = std::abs(raw.defect[0]-reference.defect[0]);
        const double corrected_error = std::abs(corrected.defect[0]-reference.defect[0]);
        ASSERT_TRUE(std::isfinite(corrected.defect[0].real()));
        ASSERT_TRUE(std::isfinite(raw.defect[0].real()));
        ASSERT_TRUE(std::isfinite(raw_error));
        ASSERT_TRUE(std::isfinite(corrected_error));
        EXPECT_LT(corrected_error,raw_error);
        if (previous_corrected_error > 0.0)
        {
            EXPECT_GT(previous_corrected_error/corrected_error,3.0);
        }
        std::cout << "synthetic accepted-history h=" << timestep
                  << " compatibility_o2=" << residual
                  << " antihermitian_o2=" << generator.antihermitian_residuals[2]
                  << " inverse_o2=" << generator.inverse_derivative_residuals[2]
                  << " raw_defect=" << std::abs(raw.defect[0])
                  << " corrected_defect=" << std::abs(corrected.defect[0])
                  << " raw_to_exact=" << raw_error
                  << " corrected_to_exact=" << corrected_error << std::endl;
        if (previous > 0.0)
        {
            EXPECT_GT(previous/residual,1.05);
        }
        previous = residual;
        previous_corrected_error = corrected_error;
    }
}

TEST(AcceptedCurvatureHistory, DenseTwoStateHistoryImprovesCorrectedEndpoint)
{
    const ModuleBase::Vector3<double> zero(0.0,0.0,0.0);
    const ModuleBase::Matrix3 identity;
    const std::vector<double> timesteps = {0.2,0.1,0.05};
    double previous_corrected_error = 0.0;
    for (const double timestep : timesteps)
    {
        module_rt::AcceptedCurvatureHistory history;
        const auto evidence = accepted();
        for (int step = 0; step < 3; ++step)
        {
            const double time = stamp_at(step,timestep).time;
            auto h = matrix2(synthetic_two_state_hamiltonian(time,0),0);
            auto s = matrix2(synthetic_two_state_overlap(time,0),0);
            const std::vector<const Container*> spins = {&h};
            history.append(spins,s,stamp_at(step,timestep),evidence);
        }
        const double current_time = stamp_at(3,timestep).time;
        auto current_h = matrix2(synthetic_two_state_hamiltonian(current_time,0),0);
        auto current_s = matrix2(synthetic_two_state_overlap(current_time,0),0);
        const auto folded = module_rt::fold_accepted_curvature_jets(
            history,current_h,current_s,stamp_at(3,timestep),evidence,zero,identity,1.0,
            zero,zero,zero,zero,2,2,0);
        module_rt::MetricRootJetSettings settings;
        settings.residual_tolerance = 1e-5;
        const auto root = module_rt::metric_root_from_accepted_curvature(folded,2,settings);
        const auto generator = module_rt::physical_generator_from_accepted_curvature(
            folded,root,2,0.9);
        ASSERT_TRUE(std::isfinite(generator.compatibility_residuals[2]));
        const double midpoint_time = 1.0 - .5*timestep;
        const auto fixed_phase_curvature = synthetic_two_state_hamiltonian(midpoint_time,2);
        const std::vector<Complex> fixed_phase_curvature_vector(
            fixed_phase_curvature.begin(),fixed_phase_curvature.end());
        module_rt::CurvatureStageErrorEvidence stage_evidence;
        stage_evidence.derivative_provider_closed = true;
        stage_evidence.l2_error_bound = 1e-12;
        stage_evidence.l2_error_budget = 1e-6;
        stage_evidence.noise_bound = 1e-12;
        stage_evidence.noise_budget = 1e-6;
        const auto corrected = module_rt::corrected_endpoint_with_error_gate(
            folded,root,inverse_dense2(folded.overlap.total_derivatives[0]),
            std::vector<Complex>(4),std::vector<Complex>(4),fixed_phase_curvature_vector,
            stage_evidence,2,0.9);
        const auto raw = module_rt::actual_map_defect_from_accepted_curvature(
            folded,root,std::vector<Complex>(4),2,0.9);

        module_rt::AcceptedCurvatureFoldedJets exact;
        const auto exact_s0 = synthetic_two_state_overlap(midpoint_time,0);
        const auto exact_s1 = synthetic_two_state_overlap(midpoint_time,1);
        const auto exact_s2 = synthetic_two_state_overlap(midpoint_time,2);
        const auto exact_s3 = synthetic_two_state_overlap(midpoint_time,3);
        exact.overlap.total_derivatives[0].assign(exact_s0.begin(),exact_s0.end());
        exact.overlap.total_derivatives[1].assign(exact_s1.begin(),exact_s1.end());
        exact.overlap.total_derivatives[2].assign(exact_s2.begin(),exact_s2.end());
        exact.overlap_third.third_derivative.assign(exact_s3.begin(),exact_s3.end());
        const auto exact_h0 = synthetic_two_state_hamiltonian(midpoint_time,0);
        const auto exact_h1 = synthetic_two_state_hamiltonian(midpoint_time,1);
        const auto exact_h2 = synthetic_two_state_hamiltonian(midpoint_time,2);
        exact.hamiltonian.total_derivatives[0].assign(exact_h0.begin(),exact_h0.end());
        exact.hamiltonian.total_derivatives[1].assign(exact_h1.begin(),exact_h1.end());
        exact.hamiltonian.total_derivatives[2].assign(exact_h2.begin(),exact_h2.end());
        module_rt::MetricRootJetSettings exact_settings;
        exact_settings.residual_tolerance = 1e-10;
        const auto exact_root = module_rt::metric_root_from_accepted_curvature(
            exact,2,exact_settings);
        const auto exact_inverse = inverse_dense2(exact.overlap.total_derivatives[0]);
        const auto exact_stage = module_rt::common_phase_stage_from_accepted_curvature(
            exact,exact_inverse,std::vector<Complex>(4),std::vector<Complex>(4),
            std::vector<Complex>(exact_h2.begin(),exact_h2.end()),2,1e-9);
        const auto reference = module_rt::actual_map_defect_from_accepted_curvature(
            exact,exact_root,exact_stage.stage_quadratic_coefficient,2,1e-8);
        const double raw_error = distance(raw.defect,reference.defect);
        const double corrected_error = distance(corrected.defect,reference.defect);
        ASSERT_TRUE(std::isfinite(raw_error));
        ASSERT_TRUE(std::isfinite(corrected_error));
        EXPECT_LT(corrected_error,raw_error);
        if (previous_corrected_error > 0.0)
        {
            EXPECT_GT(previous_corrected_error/corrected_error,2.5);
        }
        previous_corrected_error = corrected_error;
        std::cout << "dense two-state h=" << timestep
                  << " compatibility_o2=" << generator.compatibility_residuals[2]
                  << " raw_to_exact=" << raw_error
                  << " corrected_to_exact=" << corrected_error << std::endl;
    }
}

TEST(AcceptedCurvatureHistory, RealProductionSnapshotConvertsToComplexOwner)
{
    module_rt::AcceptedCurvatureHistory history;
    auto evidence = accepted();
    for (int step = 0; step < 3; ++step)
    {
        auto h = real_matrix(2.0+step,0);
        auto s = real_matrix(1.0+.1*step,0);
        const std::vector<const RealContainer*> spins = {&h};
        module_rt::append_accepted_curvature_snapshot(
            history,spins,s,stamp(step),evidence);
    }
    ASSERT_EQ(history.size(),3u);
    const auto h = history.copy_hamiltonian(0,0);
    const auto s = history.copy_overlap(0);
    EXPECT_EQ(h->get_atom_pair(0).get_pointer(0)[0],Complex(4.0,0.0));
    EXPECT_EQ(s->get_atom_pair(0).get_pointer(0)[0],Complex(1.2,0.0));
}

TEST(AcceptedCurvatureHistory, PromotesCurrentRealBlockWithFiniteChecks)
{
    const auto source = real_matrix(2.5,1);
    const auto promoted = module_rt::promote_real_curvature_container(source);
    ASSERT_NE(promoted, nullptr);
    EXPECT_EQ(promoted->get_atom_pair(0).get_begin_row(), source.get_atom_pair(0).get_begin_row());
    EXPECT_EQ(promoted->get_atom_pair(0).get_begin_col(), source.get_atom_pair(0).get_begin_col());
    EXPECT_EQ(promoted->get_atom_pair(0).get_pointer(0)[0], Complex(2.5,0.0));
    auto invalid = real_matrix(2.5,0);
    invalid.get_atom_pair(0).get_pointer(0)[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::promote_real_curvature_container(invalid), std::invalid_argument);
}

TEST(AcceptedCurvatureHistory, HClosureResidualIsExplicitAndTopologyGated)
{
    const auto reference = matrix(2.0,0);
    const auto candidate = matrix(2.2,0);
    const auto terms = module_rt::local_hcontainer_l2_terms(reference,candidate);
    EXPECT_NEAR(terms.squared_difference,.04,1e-14);
    EXPECT_NEAR(terms.squared_reference,4.0,1e-14);
    EXPECT_NEAR(module_rt::local_hcontainer_l2_residual(reference,candidate),.1,1e-14);
    const auto real_reference = real_matrix(2.0,0);
    const auto real_candidate = real_matrix(2.2,0);
    EXPECT_NEAR(module_rt::local_hcontainer_l2_residual(real_reference,real_candidate),.1,1e-14);
    const auto mismatched = matrix(2.2,1);
    EXPECT_THROW(module_rt::local_hcontainer_l2_residual(reference,mismatched),std::invalid_argument);

    const auto reference_2 = matrix(3.0,0);
    const auto candidate_2 = matrix(3.1,0);
    const std::vector<const Container*> references = {&reference,&reference_2};
    const std::vector<const Container*> candidates = {&candidate,&candidate_2};
    const auto spin_terms = module_rt::local_hcontainer_l2_terms(references,candidates);
    EXPECT_NEAR(spin_terms.squared_difference,.05,1e-14);
    EXPECT_NEAR(spin_terms.squared_reference,13.0,1e-14);
    EXPECT_THROW(module_rt::local_hcontainer_l2_terms(
        references,std::vector<const Container*>{&candidate}),std::invalid_argument);
}

TEST(AcceptedCurvatureHistory, TrialOwnerComparesOnlyLaterAcceptedIteration)
{
    const auto trial_h = matrix(2.0,0);
    const auto accepted_h = matrix(2.2,0);
    module_rt::AcceptedCurvatureTrial<Complex> trial;
    trial.capture(std::vector<const Container*>{&trial_h},7,11);
    const auto terms = trial.compare(std::vector<const Container*>{&accepted_h},7,12);
    EXPECT_NEAR(terms.squared_difference,.04,1e-14);
    EXPECT_THROW(trial.compare(std::vector<const Container*>{&accepted_h},7,11),std::invalid_argument);
    EXPECT_THROW(trial.compare(std::vector<const Container*>{&accepted_h},8,12),std::invalid_argument);
    EXPECT_THROW(trial.compare(std::vector<const Container*>{},7,12),std::invalid_argument);
    EXPECT_EQ(trial.electronic_step(),7);
    EXPECT_EQ(trial.iteration_version(),11u);
    trial.reset();
    EXPECT_FALSE(trial.ready());
}

TEST(AcceptedCurvatureHistory, MixedUpdateIsNotUnmixedClosureEvidence)
{
    // Phi(x)=q*x+b has exact fixed point b/(1-q). A small mixing
    // coefficient makes the update small without making the trial accurate.
    const double q = 0.5;
    const double b = 1.0;
    const double x = 0.0;
    const double exact = b / (1.0 - q);
    const double successor = q * x + b;
    const double residual = std::abs(successor - x);
    const double certified_current_bound = residual / (1.0 - q);
    EXPECT_NEAR(certified_current_bound, std::abs(exact - x), 1e-14);
    EXPECT_NEAR(q * certified_current_bound, std::abs(exact - successor), 1e-14);
    for (const double beta : {0.5, 1e-3, 1e-6})
    {
        const double mixed_successor = x + beta * (successor - x);
        const double mixed_difference = std::abs(mixed_successor - x);
        const double invalid_current_bound = mixed_difference / (1.0 - q);
        EXPECT_LT(invalid_current_bound, std::abs(exact - x));
        EXPECT_NEAR(mixed_difference, beta * residual, 1e-14);
        // Plain scalar mixing can be corrected only with its known beta;
        // this identity does not extend to an unknown Pulay/preconditioner map.
        const double recovered_bound = mixed_difference / (beta * (1.0 - q));
        EXPECT_NEAR(recovered_bound, std::abs(exact - x), 1e-14);
    }
}

TEST(AcceptedCurvatureHistory, PredictorMidpointClosesKnownNonlinearEndpointMap)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 2)
    {
        GTEST_SKIP() << "Two-state production CN fixture supports one or two ranks";
    }
    int context = 0;
    Cblacs_get(-1, 0, &context);
    char order[] = "R";
    Cblacs_gridinit(&context, order, size, 1);
    Parallel_Orbitals layout;
    layout.set(2, 2, 1, context);
    Parallel_2D wfc;
    wfc.set(2, 2, 1, context);
    layout.nbands = 2;
    layout.ncol_bands = wfc.ncol;
    layout.nrow_bands = layout.nrow;
    layout.nloc_wfc = wfc.get_local_size();
    layout.nloc_Eij = layout.nloc;
    const int leading_dimension = std::max(1, layout.nrow);
    layout.set_desc_wfc_Eij(2, 2, leading_dimension);
#endif
    // Exploratory fixed-metric toy, not a Hartree/XC/EXX response model.
    // H(x)=[[x,g],[g,-x]], D_n=diag(1,f) and
    // Phi(x)=drive+lambda*(D_11-f); keep both RHS columns in the fixture.
    const double drive = .2;
    const double coupling = .8;
    const double g = .7;
    const double current_weight = 5.0 / 16.0;
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    const ModuleBase::Matrix3 lattice;
    struct ResponseCase
    {
        double second_occupation;
        double timestep;
    };
    const ResponseCase cases[] = {
        {0.0, .2}, {0.0, .1}, {0.0, .05}, {.35, .2}, {.35, .1}, {.35, .05}};
    struct TerminationResult
    {
        double h_error;
        double density_error;
        double returned_residual;
        int iterations;
    };
    // This scalar fixed-point tolerance is deliberately not called scf_thr:
    // ABACUS's real-space density stopping norm is a different quantity.
    const auto run_case = [&](const ResponseCase& response_case,
                              const double model_residual_tolerance,
                              std::vector<TerminationResult>& results)
    {
        const double second_occupation = response_case.second_occupation;
        const double hstep = response_case.timestep;
        auto previous_h = matrix2({{drive, g, g, -drive}}, 0);
        auto overlap = matrix2({{1.0, 0.0, 0.0, 1.0}}, 0);
        const std::vector<const Container*> spins = {&previous_h};
        module_rt::AcceptedCurvatureHistory history;
        const auto previous_evidence = accepted();
        for (int step = 0; step < 3; ++step)
        {
            const auto node = stamp_at(step, hstep);
            history.append(spins, overlap, node, previous_evidence);
        }
        const auto node = stamp_at(3, hstep);
        // Resolvent/projector bounds prove q <= 2*h*lambda*(5/16).
        // Phi maps [drive,drive+lambda] into itself since 0<=D_11<=1.
        const double q = 2.0 * hstep * coupling * current_weight;
        ASSERT_LT(q, 1.0);
        const auto oracle = [&](double x) {
            const double mid_x = current_weight * x + (1.0 - current_weight) * drive;
            const double denominator = 1.0 + .25 * hstep * hstep * (mid_x * mid_x + g * g);
            const double population = hstep * hstep * g * g / (denominator * denominator);
            return drive + coupling * (1.0 - second_occupation) * population;
        };
        // Independent bracketed fixed-point reference, not another SCF loop.
        double lower = drive;
        double upper = drive + coupling * (1.0 - second_occupation);
        for (int iteration = 0; iteration < 70; ++iteration)
        {
            const double middle = .5 * (lower + upper);
            if (oracle(middle) > middle) { lower = middle; }
            else { upper = middle; }
        }
        const double exact = .5 * (lower + upper);
        double x = drive + coupling * (1.0 - second_occupation);
        int iterations = 0;
        for (; iterations < 50; ++iterations)
        {
            const double residual = std::abs(oracle(x) - x);
            const double bound = residual / (1.0 - q);
            EXPECT_LE(std::abs(x - exact), bound + 2e-14);
            module_rt::CurvatureTrialEvidence trial;
            trial.h_closure_measured = true;
            trial.h_closure_residual = std::sqrt(2.0) * residual;
            trial.h_closure_limit = 2.0;
            trial.h_error_bound_measured = true;
            trial.h_error_bound = std::sqrt(2.0) * bound;
            trial.h_error_budget = 2.0;
            auto current_h = matrix2({{x, g, g, -x}}, 0);
            const auto midpoint = module_rt::build_accepted_curvature_midpoint(
                history, current_h, overlap, node, trial,
                zero, lattice, 1.0, zero, zero, zero, zero, 2, 2, 0, 0);
            const Complex ia(0.0, .5 * hstep);
            const auto& b = midpoint.hamiltonian;
            const std::vector<Complex> left = {
                1.0 + ia * b[0], ia * b[1], ia * b[2], 1.0 + ia * b[3]};
            const auto inverse = inverse_dense2(left);
            const Complex rhs0 = 1.0 - ia * b[0];
            const Complex rhs1 = -ia * b[2];
            // Always propagate the same incoming state, never the last SCF trial.
            const Complex psi0 = inverse[0] * rhs0 + inverse[1] * rhs1;
            const Complex psi1 = inverse[2] * rhs0 + inverse[3] * rhs1;
            EXPECT_NEAR(std::norm(psi0) + std::norm(psi1), 1.0, 1e-13);
            double next = drive + coupling * (1.0 - second_occupation) * std::norm(psi1);
#ifdef __MPI
            std::vector<Complex> local_h(layout.nloc);
            std::vector<Complex> local_s(layout.nloc);
            for (int col = 0; col < layout.ncol; ++col)
            {
                for (int row = 0; row < layout.nrow; ++row)
                {
                    const int global = layout.local2global_col(col) * 2 + layout.local2global_row(row);
                    const int local = col * layout.nrow + row;
                    local_h[local] = b[global];
                    local_s[local] = midpoint.overlap[global];
                }
            }
            std::vector<Complex> incoming(layout.nloc_wfc, 0.0);
            std::vector<Complex> propagated(layout.nloc_wfc, 0.0);
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const int global_row = wfc.local2global_row(row);
                // The row-grid owns both columns; use the same identity input
                // on every trial rather than propagating the previous iterate.
                incoming[global_row * wfc.nrow + row] = 1.0;
            }
            // Production matrices use Ry, hence dt_au/4 = hstep/2.
            const double dt_fs = 2.0 * hstep * ModuleBase::AU_to_FS;
            module_rt::solve_propagation(&layout, 2, 2, dt_fs,
                local_s.data(), local_h.data(), incoming.data(), propagated.data());
            double population = 0.0;
            std::array<double, 2> column_norms{{0.0, 0.0}};
            Complex cross_gram = 0.0;
            for (int row = 0; row < wfc.nrow; ++row)
            {
                const double first = std::norm(propagated[row]);
                const double second = std::norm(propagated[wfc.nrow + row]);
                column_norms[0] += first;
                column_norms[1] += second;
                cross_gram += std::conj(propagated[row]) * propagated[wfc.nrow + row];
                if (wfc.local2global_row(row) == 1)
                {
                    population += first + second_occupation * second;
                }
            }
            Parallel_Reduce::reduce_all(population);
            Parallel_Reduce::reduce_all(column_norms.data(), 2);
            Parallel_Reduce::reduce_all(cross_gram);
            EXPECT_NEAR(column_norms[0], 1.0, 1e-13);
            EXPECT_NEAR(column_norms[1], 1.0, 1e-13);
            EXPECT_NEAR(std::abs(cross_gram), 0.0, 1e-13);
            const double expected_population = second_occupation
                + (1.0 - second_occupation) * std::norm(psi1);
            EXPECT_NEAR(population, expected_population, 1e-13);
            EXPECT_NEAR(column_norms[0] + second_occupation * column_norms[1],
                        1.0 + second_occupation, 1e-13);
            next = drive + coupling * (population - second_occupation);
#endif
            EXPECT_NEAR(next, oracle(x), 1e-13);
            EXPECT_LE(std::abs(next - exact), q * bound + 2e-14);
            EXPECT_EQ(history.stamp(0).electronic_step, 2);
            x = next;
            if (residual < model_residual_tolerance) { break; }
        }
        ASSERT_LT(iterations, 50);
        // x now contains next, so recompute closure on the returned value;
        // the residual used to stop above belongs to the preceding trial.
        const double returned_successor = oracle(x);
        const double returned_difference = returned_successor - x;
        const double returned_residual = std::abs(returned_difference);
        const double returned_bound = returned_residual / (1.0 - q);
        const double scalar_error = std::abs(x - exact);
        const double h_error = std::sqrt(2.0) * scalar_error;
        const double h_error_bound = std::sqrt(2.0) * returned_bound;
        EXPECT_LE(returned_residual, model_residual_tolerance + 2e-14);
        EXPECT_LE(h_error, h_error_bound + 3e-14);
        // Fresh weighted output density at H(x), independently evaluated from
        // the closed 2x2 Cayley expression. The production two-RHS population
        // and Gram checks above remain active for every preceding trial.
        const auto density_at = [&](double trial_x) {
            const double mid_x = current_weight * trial_x + (1.0 - current_weight) * drive;
            const double square = .25 * hstep * hstep * (mid_x * mid_x + g * g);
            const double denominator = 1.0 + square;
            const double real_diagonal = 1.0 - square;
            const double imaginary_diagonal = -hstep * mid_x;
            const double imaginary_off_diagonal = -hstep * g;
            const Complex u00 = Complex(real_diagonal, imaginary_diagonal) / denominator;
            const Complex u10 = Complex(0.0, imaginary_off_diagonal) / denominator;
            const double population = std::norm(u10);
            const Complex coherence = (1.0 - second_occupation) * u00 * std::conj(u10);
            return std::vector<Complex>{1.0 - (1.0 - second_occupation) * population,
                coherence, std::conj(coherence),
                second_occupation + (1.0 - second_occupation) * population};
        };
        const auto returned_density = density_at(x);
        const auto exact_density = density_at(exact);
        const double density_error = distance(returned_density, exact_density);
        const double trace = returned_density[0].real() + returned_density[3].real();
        EXPECT_NEAR(trace, 1.0 + second_occupation, 1e-13);
        EXPECT_TRUE(std::isfinite(density_error));
        const TerminationResult result{h_error, density_error, returned_residual, iterations + 1};
        results.push_back(result);
        std::cout << "synthetic nonlinear midpoint f1=" << second_occupation
                  << " h=" << hstep << " q_bound=" << q
                  << " model_residual_tolerance=" << model_residual_tolerance
                  << " iterations=" << iterations + 1 << " x=" << x
                  << " returned_residual=" << returned_residual
                  << " h_error=" << h_error << " h_error_bound=" << h_error_bound
                  << " fresh_density_error=" << density_error << '\n';
    };
    for (const auto& response_case : cases)
    {
        std::vector<TerminationResult> results;
        for (const double model_residual_tolerance : {1e-7, 1e-10, 1e-13})
        {
            run_case(response_case, model_residual_tolerance, results);
        }
        ASSERT_EQ(results.size(), 3u);
        for (std::size_t i = 1; i < results.size(); ++i)
        {
            EXPECT_GE(results[i].iterations, results[i - 1].iterations);
            EXPECT_LE(results[i].returned_residual, results[i - 1].returned_residual + 2e-14);
            EXPECT_LE(results[i].h_error, results[i - 1].h_error + 3e-14);
            EXPECT_LE(results[i].density_error, results[i - 1].density_error + 3e-14);
        }
        // Retain the original tight-root check rather than replacing it with
        // a tolerance-dependent assertion for every case.
        EXPECT_LE(results.back().h_error, 1e-12);
    }
#ifdef __MPI
    Cblacs_gridexit(context);
#endif
}

TEST(AcceptedCurvatureHistory, TrialCaptureRejectsInvalidDataAndChronologyAtomically)
{
    auto up = matrix(2.0, 0);
    auto down = matrix(3.0, 0);
    const std::vector<const Container*> spins = {&up, &down};
    module_rt::AcceptedCurvatureTrial<Complex> trial;
    EXPECT_THROW(trial.capture(spins, 7, 0), std::invalid_argument);
    EXPECT_FALSE(trial.ready());
    trial.capture(spins, 7, 11);
    EXPECT_THROW(trial.capture(spins, 7, 11), std::invalid_argument);
    EXPECT_THROW(trial.capture(spins, 8, 10), std::invalid_argument);
    EXPECT_THROW(trial.capture(spins, 6, 12), std::invalid_argument);
    down.get_atom_pair(0).get_pointer(0)[0] = Complex(
        std::numeric_limits<double>::quiet_NaN(), 0.0);
    EXPECT_THROW(trial.capture(spins, 7, 12), std::invalid_argument);
    EXPECT_EQ(trial.electronic_step(), 7);
    EXPECT_EQ(trial.iteration_version(), 11u);
    EXPECT_EQ(trial.spin_count(), 2u);
    down.get_atom_pair(0).get_pointer(0)[0] = 3.0;
    const auto unchanged = trial.compare(spins, 7, 12);
    EXPECT_EQ(unchanged.squared_difference, 0.0);
    EXPECT_NO_THROW(trial.capture(spins, 8, 12));
    EXPECT_EQ(trial.electronic_step(), 8);
    trial.reset();
    EXPECT_NO_THROW(trial.capture(spins, 0, 1));
}

TEST(AcceptedCurvatureHistory, RejectedTrialAndIdentityLeaveAcceptedState)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    const auto start = stamp(0);
    const auto good = accepted();
    history.append(spins,s,start,good);
    auto next = stamp(1);
    auto bad = good;
    bad.physical_scf_converged = false;
    EXPECT_THROW(history.append(spins,s,next,bad),std::invalid_argument);
    bad = good;
    bad.h_closure_residual = 1e-8;
    EXPECT_THROW(history.append(spins,s,next,bad),std::invalid_argument);
    bad = good;
    bad.h_error_bound = 1e-8;
    EXPECT_THROW(history.append(spins,s,next,bad),std::invalid_argument);
    EXPECT_THROW(history.append(spins,s,start,good),std::invalid_argument);
    next = stamp(2);
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(1);
    next.timestep = .01;
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(1);
    next.frame_epoch = 2;
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(1);
    next.identity = {3,2,1};
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(1);
    next.source_version = start.source_version;
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(1);
    auto changed = matrix(3.0,2);
    const std::vector<const Container*> wrong = {&changed};
    EXPECT_THROW(history.append(wrong,s,next,good),std::invalid_argument);
    ASSERT_EQ(history.size(),1u);
    EXPECT_EQ(history.stamp(0).electronic_step,0);
}

TEST(AcceptedCurvatureHistory, MultiSpinFiniteAtomicityAndExplicitRestartReset)
{
    auto up = matrix(Complex(2.0,.1),1);
    auto down = matrix(Complex(3.0,-.2),-1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&up,&down};
    module_rt::AcceptedCurvatureHistory history;
    const auto good = accepted();
    auto start = stamp(7);
    history.append(spins,s,start,good);
    EXPECT_EQ(history.hamiltonian_count(),2u);
    EXPECT_NO_THROW(history.validate_spin(1));
    EXPECT_THROW(history.validate_spin(2),std::invalid_argument);
    auto next = stamp(8);
    const double infinity = std::numeric_limits<double>::infinity();
    down.get_atom_pair(0).get_pointer(0)[0] = Complex(infinity,0.0);
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    ASSERT_EQ(history.size(),1u);
    auto previous = history.copy_hamiltonian(0,1);
    EXPECT_EQ(previous->get_atom_pair(0).get_pointer(0)[0],Complex(3.0,-.2));
    down.get_atom_pair(0).get_pointer(0)[0] = Complex(3.0,-.2);
    next.time += .003;
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    next = stamp(8);
    const std::vector<const Container*> missing = {&up,nullptr};
    EXPECT_THROW(history.append(missing,s,next,good),std::invalid_argument);
    EXPECT_THROW(history.stamp(1),std::out_of_range);
    EXPECT_THROW(history.acceptance(1),std::out_of_range);
    EXPECT_THROW(history.copy_hamiltonian(0,2),std::out_of_range);
    EXPECT_THROW(history.copy_overlap(2),std::out_of_range);
    history.reset();
    EXPECT_EQ(history.size(),0u);
    EXPECT_EQ(history.hamiltonian_count(),0u);
    EXPECT_THROW(history.validate_spin(0),std::invalid_argument);
    next.frame_epoch = 2;
    next.timestep = .01;
    history.append(spins,s,next,good);
    EXPECT_EQ(history.size(),1u);
    EXPECT_EQ(history.stamp(0).frame_epoch,2u);
}

TEST(AcceptedCurvatureHistory, SmallerAtomInventoryRejectsWithoutProcessExit)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 1)
    {
        GTEST_SKIP() << "Fork-based exit assertion is covered by the single-process test";
    }
#endif
    const auto attempt = []() {
        const int begins[] = {0,1,2};
        Container old(2);
        hamilt::AtomPair<Complex> pair(1,1,1,0,0,begins,begins,2);
        old.insert_pair(pair);
        old.allocate(nullptr,true);
        auto fresh = matrix(2.0,1);
        auto s = matrix(1.0,0);
        const std::vector<const Container*> prior = {&old};
        const std::vector<const Container*> current = {&fresh};
        module_rt::AcceptedCurvatureHistory history;
        const auto initial = stamp(0);
        const auto next = stamp(1);
        const auto good = accepted();
        history.append(prior,s,initial,good);
        try
        {
            history.append(current,s,next,good);
        }
        catch (const std::invalid_argument&)
        {
            std::exit(0);
        }
        std::exit(2);
    };
    EXPECT_EXIT(attempt(),::testing::ExitedWithCode(0),"");
}

TEST(AcceptedCurvatureHistory, UnresolvedAbsoluteClockRejectsWholeStepSlip)
{
    auto h = matrix(2.0,1);
    auto s = matrix(1.0,0);
    const std::vector<const Container*> spins = {&h};
    module_rt::AcceptedCurvatureHistory history;
    auto initial = stamp(0);
    initial.time = 1e12;
    initial.timestep = .001;
    const auto good = accepted();
    history.append(spins,s,initial,good);
    auto next = initial;
    next.electronic_step = 1;
    next.source_version = 2;
    next.time += .002;
    EXPECT_THROW(history.append(spins,s,next,good),std::invalid_argument);
    EXPECT_EQ(history.size(),1u);
}
