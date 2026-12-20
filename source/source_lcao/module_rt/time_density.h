#ifndef MODULE_RT_TIME_DENSITY_H
#define MODULE_RT_TIME_DENSITY_H

#include <cmath>

namespace module_rt
{
namespace time_density
{
// The three stored fields are volume times (rho - rho_atomic).
// The recurrence is exact for a constant and either phase of a sinusoid.
// A vanishing frequency recovers the quadratic time extrapolation.
inline double coefficient(double cycles_per_fs, double dt_fs)
{
    return 2.0 * std::cos(2.0 * std::acos(-1.0) * (cycles_per_fs * dt_fs));
}

template <class Input>
bool available(const Input& input, int step, int order, double threshold)
{
    // The host already wrote any initial density/potential requested for
    // this frame. Preserve that input and the no-normalization contract.
    return order == 3 && step >= 3 && input.td_vext && threshold <= 1.0e-6
        && input.init_chg != "dm_no_renormalize" && input.out_chg[0] != 2 && input.out_pot[0] != 3
        && input.td_ttype.size() == 1 && input.td_ttype[0] == 0
        && input.td_gauss_amp.size() == 1 && std::isfinite(input.td_gauss_amp[0]) && input.td_gauss_amp[0] != 0.0
        && input.td_gauss_freq.size() == 1 && std::isfinite(input.td_gauss_freq[0])
        && input.td_dt > 0.0 && std::isfinite(input.td_dt)
        && std::abs(input.td_gauss_freq[0] * input.td_dt) < 0.5
        && step >= input.td_tstart && step <= input.td_tend;
}

// Change the initial guess only. Keep the current atomic contribution,
// and never modify the accepted history used by the restart writer.
inline void correct(double* rho, const double* latest, const double* previous,
                    const double* oldest, int points, double volume,
                    double alpha, double beta, double target)
{
    const double a = (target - alpha) / volume;
    const double b = (-1.0 - beta) / volume;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < points; ++i)
    {
        rho[i] += a * (latest[i] - previous[i]) + b * (previous[i] - oldest[i]);
    }
}
} // namespace time_density
} // namespace module_rt
#endif
