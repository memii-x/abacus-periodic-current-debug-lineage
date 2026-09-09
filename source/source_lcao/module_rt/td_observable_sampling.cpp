#include "td_observable_sampling.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace module_rt
{
namespace
{

long long steps_for_interval(const double interval, const double td_dt)
{
    if (!std::isfinite(interval) || !std::isfinite(td_dt) || interval <= 0.0 || td_dt <= 0.0)
    {
        return 0;
    }

    const double ratio = interval / td_dt;
    if (ratio >= static_cast<double>(std::numeric_limits<long long>::max()))
    {
        return std::numeric_limits<long long>::max();
    }
    return std::max(1LL, static_cast<long long>(std::llround(ratio)));
}

long long step_for_time(const double time, const double td_dt)
{
    if (!std::isfinite(time) || !std::isfinite(td_dt) || time <= 0.0 || td_dt <= 0.0)
    {
        return 0;
    }
    const double ratio = time / td_dt;
    if (ratio >= static_cast<double>(std::numeric_limits<long long>::max()))
    {
        return std::numeric_limits<long long>::max();
    }
    return std::max(0LL, static_cast<long long>(std::llround(ratio)));
}

bool on_step_grid(const long long istep, const long long origin_step, const long long stride)
{
    return stride > 0 && istep >= origin_step && (istep - origin_step) % stride == 0;
}

} // namespace

bool should_sample_td_observable(const int istep,
                                 const double td_dt,
                                 const double interval,
                                 const double dense_interval,
                                 const double dense_start,
                                 const double dense_end)
{
    if (istep < 0 || !std::isfinite(td_dt) || td_dt <= 0.0 || !std::isfinite(interval)
        || !std::isfinite(dense_interval) || !std::isfinite(dense_start)
        || !std::isfinite(dense_end))
    {
        return false;
    }

    const long long electronic_step = istep;
    const double time = static_cast<double>(electronic_step) * td_dt;
    const bool dense_window = dense_interval > 0.0 && dense_start >= 0.0 && dense_end >= dense_start;
    if (dense_window && time >= dense_start - 1.0e-9 && time <= dense_end + 1.0e-9)
    {
        return on_step_grid(electronic_step,
                            step_for_time(dense_start, td_dt),
                            steps_for_interval(dense_interval, td_dt));
    }

    if (interval <= 0.0)
    {
        return true;
    }
    return on_step_grid(electronic_step, 0, steps_for_interval(interval, td_dt));
}

} // namespace module_rt
