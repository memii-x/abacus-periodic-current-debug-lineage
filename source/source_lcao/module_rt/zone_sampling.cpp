#include "zone_sampling.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace zone_sampling
{
void Votes::add(const Support& support, const char* request)
{
    ++count[Ranks];
    if (!support.zone)
    {
        ++count[NoZone];
        return;
    }
    count[Micro] += support.interval && support.paired_grid && support.joint && support.compatible_mesh;
    if (!request || !*request || std::strcmp(request, "off") == 0) { return; }
    const bool current = support.current == Current::Zone;
    if (support.current == Current::Host) { ++count[HostCurrent]; }
    else if (!support.paired_rows) { ++count[Unpaired]; }
    else if (std::strcmp(request, "check") == 0)
    {
        if (current) { ++count[Check]; }
        else { ++count[NoCheck]; }
    }
    else if (!support.paired_grid) { ++count[NoGrid]; }
    else if (std::strcmp(request, "fast") == 0) { ++count[current ? Fast : Silent]; }
    else if (std::strcmp(request, "verify_grid") == 0) { ++count[current ? Verify : SilentVerify]; }
}

Policy Votes::decision() const
{
    Policy result;
    const int n = count[Ranks];
    if (!n) { return result; }
    result.micro = count[Micro] == n;
    if (count[Check] == n) { result.handoff = Handoff::Check; }
    else if (count[Fast] == n || count[Silent] == n) { result.handoff = Handoff::Fast; }
    else if (count[Verify] == n || count[SilentVerify] == n) { result.handoff = Handoff::VerifyGrid; }

    result.read_current = count[Fast] == n || count[Verify] == n || count[Check] == n;
    if (result.handoff != Handoff::Off) { result.reason = "ready"; }
    else if (count[NoZone]) { result.reason = "zone_unavailable"; }
    else if (count[HostCurrent]) { result.reason = "host_current"; }
    else if (count[Unpaired]) { result.reason = "spin_layout"; }
    else if (count[NoGrid]) { result.reason = "grid_unavailable"; }
    else if (count[NoCheck]) { result.reason = "no_current_to_check"; }
    else if (count[Check] || count[Fast] || count[Silent] || count[Verify] || count[SilentVerify])
    {
        result.reason = "rank_disagreement";
    }
    return result;
}

namespace
{
// Infer a shifted cyclic axis. Wrapped, centered, and permuted k lists
// must select the same physical points. Reject irregular steps.
bool axis_indices(const std::vector<WeightedPoint>& points, int axis,
                  int& length, std::vector<int>& indices)
{
    const double tolerance = 1.e-8;
    std::vector<double> ticks;
    ticks.reserve(points.size());
    for (const auto& point : points)
    {
        const double x = point[axis];
        if (!std::isfinite(x)) { return false; }
        const double tick = x - std::floor(x);
        ticks.push_back(tick > 1.0 - tolerance ? 0.0 : tick);
    }
    std::sort(ticks.begin(), ticks.end());
    length = 1;
    for (std::size_t i = 1; i < ticks.size(); ++i)
    {
        if (ticks[i] - ticks[i - 1] > tolerance) { ++length; }
    }
    const double offset = ticks.front() * length;
    indices.reserve(points.size());
    for (const auto& point : points)
    {
        const double shifted = (point[axis] - std::floor(point[axis])) * length - offset;
        const double nearest = std::round(shifted);
        if (std::abs(shifted - nearest) > tolerance) { return false; }
        indices.push_back(static_cast<int>(nearest) % length);
    }
    return true;
}
} // namespace

Sample select_points(const std::vector<WeightedPoint>& points)
{
    // At least 32 sample points and at most a quarter of the full map.
    // This cost heuristic only selects the optional response computation.
    const int minimum = 32;
    if (points.size() < 4 * minimum || points.size() > std::numeric_limits<int>::max()) { return {}; }
    const int n = static_cast<int>(points.size());
    for (const auto& point : points)
    {
        if (!std::isfinite(point[3]) || std::abs(n * point[3] - 1.0) > 1.e-12) { return {}; }
    }
    std::array<int, 3> shape;
    std::array<std::vector<int>, 3> indices;
    int remaining = n;
    for (int d = 0; d < 3; ++d)
    {
        if (!axis_indices(points, d, shape[d], indices[d]) || remaining % shape[d]) { return {}; }
        remaining /= shape[d];
    }
    if (remaining != 1) { return {}; }
    std::vector<unsigned char> seen(n);
    for (int i = 0; i < n; ++i)
    {
        const int flat = (indices[2][i] * shape[1] + indices[1][i]) * shape[0] + indices[0][i];
        if (seen[flat]) { return {}; }
        seen[flat] = 1;
    }

    // Choose one point per group, shearing across adjacent lines. The
    // primary axis is divisible by stride, hence every line has equal mass.
    for (int stride = std::min(8, n / minimum); stride >= 4; --stride)
    {
        for (int d = 0; d < 3; ++d)
        {
            if (shape[d] % stride != 0) { continue; }
            Sample result;
            result.count = n;
            result.stride = stride;
            result.indices.reserve(n / stride);
            const int slope = stride % 3 == 0 ? 5 : 3;
            for (int i = 0; i < n; ++i)
            {
                const int y = indices[(d + 1) % 3][i] % stride;
                const int z = indices[(d + 2) % 3][i] % stride;
                if (indices[d][i] % stride == (slope * y + 2 * z) % stride)
                {
                    result.indices.push_back(i);
                }
            }
            return result;
        }
    }
    return {};
}

std::vector<int> Sample::local(int first, int length) const
{
    if (first < 0 || first > count || length < 0 || length > count - first || stride <= 0)
    {
        throw std::out_of_range("Invalid trial k range");
    }
    std::vector<int> result;
    auto it = std::lower_bound(indices.begin(), indices.end(), first);
    for (; it != indices.end() && *it < first + length; ++it) { result.push_back(*it - first); }
    return result;
}

bool return_to_full(double correction, double contraction, double threshold)
{
    // Price a further trial using the most recent measured contraction.
    // Only the subsequent full map may pass the original stopping test.
    return correction >= 0.0 && contraction >= 0.0 && contraction < 0.5
        && std::isfinite(correction) && correction * contraction < 0.5 * threshold;
}

std::vector<int> exact_tiles(const std::vector<double>& scores, int layers)
{
    if (layers <= 0 || scores.empty() || scores.size() > std::numeric_limits<int>::max()
        || scores.size() % layers)
    {
        throw std::invalid_argument("Incomplete trial mesh");
    }
    // Keep the highest-error quarter in each pair of physical z layers.
    // A trailing layer is handled independently. Global z-fast indices
    // break ties without reference to the number of ranks.
    const int tiles = static_cast<int>(scores.size());
    std::vector<int> exact(tiles);
    std::vector<std::pair<double, int>> order;
    for (int z = 0; z < layers; )
    {
        const int stop = z + std::min(2, layers - z);
        order.clear();
        for (int base = 0; base < tiles; base += layers)
        {
            for (int j = z; j < stop; ++j)
            {
                const int i = base + j;
                if (!std::isfinite(scores[i])) { throw std::domain_error("Non-finite trial residual"); }
                order.emplace_back(-scores[i], i);
            }
        }
        std::sort(order.begin(), order.end());
        for (std::size_t i = 0; i < (order.size() + 3) / 4; ++i)
        {
            exact[order[i].second] = 1;
        }
        z = stop;
    }
    return exact;
}
} // namespace zone_sampling
} // namespace module_rt
