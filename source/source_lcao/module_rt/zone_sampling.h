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
    Sample sample;
};

struct Support
{
    bool zone = false;
    bool readout = false;
    bool interval = false;
    bool paired_grid = false;
    bool joint = false;
    bool compatible_mesh = false;
};

Policy choose(const Support& support, const char* handoff);

Sample select_points(const std::vector<WeightedPoint>& points);
std::vector<int> exact_tiles(const std::vector<double>& scores, int layers);
bool return_to_full(double correction, double contraction, double threshold);
} // namespace zone_sampling
} // namespace module_rt
#endif
