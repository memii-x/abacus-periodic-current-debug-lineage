#ifndef MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H
#define MODULE_RT_ACCEPTED_CURVATURE_STENCIL_H

#include "accepted_curvature_history.h"

#include <array>

namespace module_rt
{
// Four causal nodes are ordered as current trial, accepted age 0, age 1,
// age 2.  The weights act at the fixed midpoint between the trial and age 0.
// This class only produces scalar stencil metadata; it never combines H blocks.
struct AcceptedCurvatureStencil
{
    std::array<double, 4> midpoint_weights;
    std::array<double, 4> first_derivative_weights;
    std::array<double, 4> second_derivative_weights;
    double timestep = 0.0;
    double midpoint_error_bound = 0.0;
    double first_derivative_error_bound = 0.0;
    double second_derivative_error_bound = 0.0;
};

// Build a fixed-phase causal stencil from three accepted snapshots and one
// separate current trial.  The trial is checked but is never inserted into
// AcceptedCurvatureHistory.  The caller still owns all H arithmetic and must
// apply these weights to compatible folded blocks.
AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance);
}

#endif
