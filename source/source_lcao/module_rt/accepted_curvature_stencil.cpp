#include "accepted_curvature_stencil.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
void validate_acceptance(const CurvatureAcceptance& a)
{
    if (!a.physical_scf_converged || !std::isfinite(a.h_closure_residual)
        || a.h_closure_residual < 0.0 || !std::isfinite(a.h_closure_limit)
        || a.h_closure_limit <= 0.0 || a.h_closure_residual > a.h_closure_limit
        || !std::isfinite(a.h_error_bound) || a.h_error_bound < 0.0
        || !std::isfinite(a.h_error_budget) || a.h_error_budget <= 0.0
        || a.h_error_bound > a.h_error_budget)
    {
        throw std::invalid_argument("Unaccepted current curvature trial");
    }
}

void validate_stamp(const CurvatureHistoryStamp& stamp)
{
    if (stamp.electronic_step < 0 || stamp.source_version == 0 || stamp.frame_epoch == 0
        || stamp.identity.empty() || !std::isfinite(stamp.time)
        || !std::isfinite(stamp.timestep) || stamp.timestep <= 0.0)
    {
        throw std::invalid_argument("Invalid current curvature trial stamp");
    }
}

double clock_tolerance(const CurvatureHistoryStamp& a, const CurvatureHistoryStamp& b)
{
    const double scale = std::max(std::max(std::abs(a.time), std::abs(b.time)), a.timestep);
    const double tolerance = 64.0*std::numeric_limits<double>::epsilon()*scale;
    if (tolerance > 1e-8*a.timestep)
    {
        throw std::invalid_argument("Curvature stencil clock lacks dt resolution");
    }
    return tolerance;
}

void compatible(const CurvatureHistoryStamp& older, const CurvatureHistoryStamp& newer)
{
    const double tolerance = clock_tolerance(older, newer);
    const double increment = newer.time-older.time;
    if (older.electronic_step == std::numeric_limits<int>::max()
        || newer.electronic_step != older.electronic_step+1
        || newer.source_version <= older.source_version || newer.frame_epoch != older.frame_epoch
        || newer.identity != older.identity || newer.timestep != older.timestep
        || !std::isfinite(increment) || increment <= 0.0
        || std::abs(increment-newer.timestep) > tolerance)
    {
        throw std::invalid_argument("Curvature stencil trial is not the next time node");
    }
}
}

AcceptedCurvatureStencil prepare_accepted_curvature_stencil(
    const AcceptedCurvatureHistory& history,
    const CurvatureHistoryStamp& current_stamp,
    const CurvatureAcceptance& current_acceptance)
{
    if (history.size() != 3u)
    {
        throw std::invalid_argument("Three accepted snapshots are required for curvature stencil");
    }
    validate_stamp(current_stamp);
    validate_acceptance(current_acceptance);
    const auto latest = history.stamp(0);
    compatible(latest, current_stamp);
    if (current_stamp.timestep != latest.timestep)
    {
        throw std::invalid_argument("Curvature stencil timestep changed");
    }
    for (std::size_t age = 0; age < 2; ++age)
    {
        const auto newer = history.stamp(age);
        const auto older = history.stamp(age+1);
        compatible(older, newer);
    }

    const double h = current_stamp.timestep;
    const double midpoint = 0.5*(current_stamp.time+latest.time);
    for (std::size_t age = 0; age < 3; ++age)
    {
        const auto node = history.stamp(age);
        const double expected = midpoint-(static_cast<double>(age)+0.5)*h;
        const double tolerance = clock_tolerance(node, current_stamp);
        if (std::abs(node.time-expected) > tolerance)
        {
            throw std::invalid_argument("Curvature history times are not a fixed midpoint grid");
        }
    }

    const std::array<double, 4> errors = {{current_acceptance.h_error_bound,
        history.acceptance(0).h_error_bound, history.acceptance(1).h_error_bound,
        history.acceptance(2).h_error_bound}};
    const std::array<double, 4> abs_value = {{5.0/16.0, 15.0/16.0, 5.0/16.0, 1.0/16.0}};
    const std::array<double, 4> abs_first = {{23.0/24.0, 7.0/8.0, 1.0/8.0, 1.0/24.0}};
    const std::array<double, 4> abs_second = {{3.0/2.0, 7.0/2.0, 5.0/2.0, 1.0/2.0}};
    AcceptedCurvatureStencil result;
    result.midpoint_weights = {{5.0/16.0, 15.0/16.0, -5.0/16.0, 1.0/16.0}};
    result.first_derivative_weights = {{23.0/24.0, -7.0/8.0, -1.0/8.0, 1.0/24.0}};
    result.second_derivative_weights = {{3.0/2.0, -7.0/2.0, 5.0/2.0, -1.0/2.0}};
    result.timestep = h;
    for (std::size_t i = 0; i < errors.size(); ++i)
    {
        result.midpoint_error_bound += abs_value[i]*errors[i];
        result.first_derivative_error_bound += abs_first[i]*errors[i]/h;
        result.second_derivative_error_bound += abs_second[i]*errors[i]/(h*h);
    }
    return result;
}
}
