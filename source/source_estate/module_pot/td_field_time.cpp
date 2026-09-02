#include "td_field_time.h"

#include <cassert>
#include <cmath>

namespace elecstate
{
namespace td_field_time
{

PropagationInterval make_interval(const int endpoint, const int tstart, const int tend, const int ncut)
{
    assert(ncut > 0);

    PropagationInterval interval;
    interval.endpoint = endpoint;
    interval.propagates = endpoint >= 1;
    interval.active = interval.propagates && endpoint >= tstart && endpoint <= tend;
    interval.first_sample = interval.propagates ? (endpoint - 1) * ncut : 0;
    interval.last_sample = interval.first_sample + ncut;
    return interval;
}

double sample_position(const int sample_index, const int ncut)
{
    assert(ncut > 0);
    return static_cast<double>(sample_index) / static_cast<double>(ncut);
}

double trapezoid_envelope(const double position, const double t1, const double t2, const double t3)
{
    if (position < t1)
    {
        return position / t1;
    }
    if (position < t2)
    {
        return 1.0;
    }
    if (position < t3)
    {
        return (t3 - position) / (t3 - t2);
    }
    return 0.0;
}

double heaviside_envelope(const double position, const double switch_position, const SampleSide side)
{
    if (position < switch_position)
    {
        return 1.0;
    }
    if (position > switch_position)
    {
        return 0.0;
    }
    return side == SampleSide::Minus ? 1.0 : 0.0;
}

double inverse_erfc(const double value)
{
    assert(value > 0.0 && value < 2.0);
    double lower = -1.0;
    double upper = 1.0;
    while (std::erfc(lower) < value)
    {
        lower *= 2.0;
    }
    while (std::erfc(upper) > value)
    {
        upper *= 2.0;
    }
    for (int iteration = 0; iteration < 100; ++iteration)
    {
        const double middle = 0.5 * (lower + upper);
        if (std::erfc(middle) > value)
        {
            lower = middle;
        }
        else
        {
            upper = middle;
        }
    }
    return 0.5 * (lower + upper);
}

double shifted_erf_center(const double steepness, const double left_tail)
{
    assert(steepness > 0.0);
    assert(left_tail > 0.0 && left_tail < 0.5);
    return inverse_erfc(2.0 * left_tail) / steepness;
}

double shifted_erf_envelope(const double time, const double steepness, const double left_tail)
{
    const double center = shifted_erf_center(steepness, left_tail);
    const double raw = 0.5 * std::erfc(steepness * (center - time));
    return (raw - left_tail) / (1.0 - left_tail);
}

} // namespace td_field_time
} // namespace elecstate
