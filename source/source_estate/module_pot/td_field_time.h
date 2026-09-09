#ifndef TD_FIELD_TIME_H
#define TD_FIELD_TIME_H

namespace elecstate
{
namespace td_field_time
{

enum class SampleSide
{
    Interior,
    Minus,
    Plus,
    Public
};

struct PropagationInterval
{
    int endpoint;
    int first_sample;
    int last_sample;
    bool propagates;
    bool active;
};

PropagationInterval make_interval(int endpoint, int tstart, int tend, int ncut);

double sample_position(int sample_index, int ncut);

double trapezoid_envelope(double position, double t1, double t2, double t3);

double heaviside_envelope(double position, double switch_position, SampleSide side);

// Left-tail value c = erfc(k * t0) / 2 of a shifted error-function ramp.
// A return value of zero is valid when c underflows in double precision.
double shifted_erf_left_tail(double steepness, double center);

// Normalized shifted error-function envelope. center and time use the same
// physical time unit; its value is zero at time = 0 and tends to one later.
double shifted_erf_envelope(double time, double steepness, double center);

} // namespace td_field_time
} // namespace elecstate

#endif
