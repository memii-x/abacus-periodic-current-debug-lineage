#include "zone_sampling.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace zone_sampling
{
Policy choose(const Support& support, const char* handoff)
{
    Policy result{Handoff::Off, false};
    if (!support.zone)
    {
        return result;
    }
    result.micro = support.interval && support.paired_grid && support.joint && support.compatible_mesh;
    if (support.readout && handoff)
    {
        if (std::strcmp(handoff, "check") == 0)
        {
            result.handoff = Handoff::Check;
        }
        else if (support.paired_grid && std::strcmp(handoff, "fast") == 0)
        {
            result.handoff = Handoff::Fast;
        }
    }
    return result;
}

bool matches(int id, double x, double y, double z, double weight)
{
    return id >= 0 && id < k_count && std::abs(x * 8 - id % 8) <= 1.e-8
           && std::abs(y * 8 - id / 8 % 8) <= 1.e-8 && std::abs(z * 12 - id / 64) <= 1.e-8
           && std::abs(k_count * weight - 1.) <= 1.e-12;
}

std::vector<int> local_indices(int first, int count)
{
    if (first < 0 || first > k_count || count < 0 || count > k_count - first)
    {
        throw std::out_of_range("Invalid trial k range");
    }
    std::vector<int> result;
    for (int i = 0; i < count; ++i)
    {
        const int id = first + i;
        const int y = id / 8 % 8;
        const int z = id / 64;
        if (id % 8 == (3 * y + 2 * z) % 8)
        {
            result.push_back(i);
        }
    }
    return result;
}

std::vector<int> exact_tiles(const std::vector<double>& scores)
{
    if (scores.size() != tile_count)
    {
        throw std::invalid_argument("Incomplete trial mesh");
    }

    // Each physical pair of adjacent z layers keeps its highest-error quarter.
    // Global z-fast tile order breaks ties in the original within-slab order.
    constexpr int slabs = blocks_z / 2;
    std::vector<int> exact(tile_count);
    std::vector<std::pair<double, int>> order;
    order.reserve(tile_count / slabs);
    for (int slab = 0; slab < slabs; ++slab)
    {
        order.clear();
        for (int i = 0; i < tile_count; ++i)
        {
            if ((i % blocks_z) / 2 == slab)
            {
                if (!std::isfinite(scores[i]))
                {
                    throw std::domain_error("Non-finite trial residual");
                }
                order.emplace_back(-scores[i], i);
            }
        }
        std::sort(order.begin(), order.end());
        for (int i = 0; i < full_count / slabs; ++i)
        {
            exact[order[i].second] = 1;
        }
    }
    return exact;
}
} // namespace zone_sampling
} // namespace module_rt
