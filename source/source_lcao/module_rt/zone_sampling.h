#ifndef MODULE_RT_ZONE_SAMPLING_H
#define MODULE_RT_ZONE_SAMPLING_H

#include <vector>

namespace module_rt
{
// The trial rule is defined in physical coordinates. The formal solve never uses it.
namespace zone_sampling
{
enum class Handoff { Off, Check, Fast };

struct Policy
{
    Handoff handoff;
    bool micro;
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

constexpr int k_count = 8 * 8 * 12;
constexpr int k_stride = 8;
constexpr int sample_count = k_count / k_stride;
constexpr int blocks_z = 8;
constexpr int tile_count = 12 * 12 * blocks_z;
constexpr int full_count = tile_count / 4;
bool matches(int id, double x, double y, double z, double weight);
std::vector<int> local_indices(int first, int count);
std::vector<int> exact_tiles(const std::vector<double>& scores);
} // namespace zone_sampling
} // namespace module_rt
#endif
