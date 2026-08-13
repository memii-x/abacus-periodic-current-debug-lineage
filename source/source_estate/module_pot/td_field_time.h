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

} // namespace td_field_time
} // namespace elecstate

#endif
