#ifndef MODULE_RT_ZONE_SAMPLING_H
#define MODULE_RT_ZONE_SAMPLING_H

#include <array>
#include <vector>

namespace module_rt
{
// The trial rule is defined in physical coordinates. The formal solve never uses it.
namespace zone_sampling
{
enum class Handoff { Off, Check, Fast, VerifyGrid };
enum class Current { None, Zone, Host };

// Fractional coordinates and the weight of one occupied band. Never
// modify the host list or the weights of a full propagation.
using WeightedPoint = std::array<double, 4>;

struct Sample
{
    int count = 0;
    int stride = 0;
    std::vector<int> indices;
    std::vector<int> local(int first, int length) const;
};

struct Policy
{
    Handoff handoff = Handoff::Off;
    bool micro = false;
    bool read_current = false;
    const char* reason = "off";
    Sample sample;
};

struct Support
{
    bool zone = false;
    Current current = Current::Host;
    bool paired_rows = true;
    bool interval = false;
    bool paired_grid = false;
    bool joint = false;
    bool compatible_mesh = false;
};

// Sum one ballot per worker. All ranks must agree on the consumer as well
// as the transfer mode, before dropping any dense history.
struct Votes
{
    enum Index { Ranks, Micro, Check, Fast, Silent, Verify, SilentVerify,
                 NoZone, NoGrid, Unpaired, HostCurrent, NoCheck, Count };
    int count[Count] = {};
    void add(const Support& support, const char* request);
    Policy decision() const;
};

Sample select_points(const std::vector<WeightedPoint>& points);
std::vector<int> exact_tiles(const std::vector<double>& scores, int layers);
bool return_to_full(double correction, double contraction, double threshold);
} // namespace zone_sampling
} // namespace module_rt
#endif
