#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace ModuleGint
{
// Half-open coordinates, in either big grids or fine mesh points.
struct GridBox
{
    int lo[3];
    int hi[3];
    int length(int d) const { return std::max(0, hi[d] - lo[d]); }
    long long volume() const { return 1LL * length(0) * length(1) * length(2); }

    GridBox overlap(const GridBox& b) const
    {
        GridBox result;
        for (int d = 0; d < 3; ++d)
        {
            result.lo[d] = std::max(lo[d], b.lo[d]);
            result.hi[d] = std::min(hi[d], b.hi[d]);
        }
        return result;
    }

    // The same global intersection visits both layouts in wire order.
    template <class Visit>
    void rows(const GridBox& other, Visit visit) const
    {
        const GridBox common = overlap(other);
        if (!common.volume()) { return; }
        int wire = 0;
        for (int x = common.lo[0]; x < common.hi[0]; ++x)
        {
            for (int y = common.lo[1]; y < common.hi[1]; ++y)
            {
                const int offset = ((x - lo[0]) * length(1) + y - lo[1]) * length(2) + (common.lo[2] - lo[2]);
                visit(offset, wire, common.length(2));
                wire += common.length(2);
            }
        }
    }
};

using FourBoxes = std::array<GridBox, 4>;

// Local integration boxes. The FFT still owns its original z slabs.
// A summed volume table makes each trial cut independent of the mesh volume.
class GridCuts
{
  public:
    GridCuts(int nx, int ny, int nz, const std::vector<int>& widths)
        : domain_{{0, 0, 0}, {nx, ny, nz}}, sy_(ny + 1), sz_(nz + 1),
          sums_((std::size_t(nx) + 1) * sy_ * sz_, 0.0)
    {
        std::size_t i = 0;
        for (int x = 1; x <= nx; ++x)
        {
            for (int y = 1; y <= ny; ++y)
            {
                double line = 0.0;
                for (int z = 1; z <= nz; ++z)
                {
                    const double w = widths[i++];
                    line += w * w;
                    sums_[index(x, y, z)] = line + at(x - 1, y, z) + at(x, y - 1, z) - at(x - 1, y - 1, z);
                }
            }
        }
    }

    bool plan(FourBoxes& fft, FourBoxes& grid) const
    {
        const int nz = domain_.hi[2];
        const auto first = [nz](int r) { return r * (nz / 4) + std::min(r, nz % 4); };
        double peak = 0.0;
        for (int r = 0; r < 4; ++r)
        {
            fft[r] = domain_;
            fft[r].lo[2] = first(r);
            fft[r].hi[2] = first(r + 1);
            peak = std::max(peak, cost(fft[r]));
        }
        if (!peak) { return false; }
        GridBox active = domain_;
        while (!cost(slice(active, 2, active.lo[2] + 1, true))) { ++active.lo[2]; }
        while (!cost(slice(active, 2, active.hi[2] - 1, false))) { --active.hi[2]; }
        long long retained = -1;
        for (int d = 2; d >= 0; --d)
        {
            for (int k = active.lo[d] + 1; k < active.hi[d]; ++k)
            {
                FourBoxes boxes;
                const double a = bisect(slice(active, d, k, true), boxes[0], boxes[1]);
                const double b = bisect(slice(active, d, k, false), boxes[2], boxes[3]);
                const double load = std::max(a, b);
                if (!a || !b || load > peak || (load == peak && retained < 0)) { continue; }
                int order[4] = {0, 1, 2, 3};
                do
                {
                    long long kept = 0;
                    for (int r = 0; r < 4; ++r) { kept += fft[r].overlap(boxes[order[r]]).volume(); }
                    if (load == peak && kept <= retained) { continue; }
                    peak = load;
                    retained = kept;
                    for (int r = 0; r < 4; ++r) { grid[r] = boxes[order[r]]; }
                } while (std::next_permutation(order, order + 4));
            }
        }
        return retained >= 0;
    }

    // Keep the original four-rank search and tie order unchanged. A
    // power-of-two pool can exchange intersections with XOR partners.
    bool plan(int ranks, std::vector<GridBox>& fft, std::vector<GridBox>& grid) const
    {
        if (ranks == 4)
        {
            FourBoxes src, dst;
            if (!plan(src, dst)) { return false; }
            fft.assign(src.begin(), src.end());
            grid.assign(dst.begin(), dst.end());
            return true;
        }
        const int nz = domain_.hi[2];
        if (ranks < 2 || (ranks & (ranks - 1)) || nz < ranks) { return false; }
        fft.assign(ranks, domain_);
        double peak = 0.0;
        const auto first = [=](int r) { return r * (nz / ranks) + std::min(r, nz % ranks); };
        for (int r = 0; r < ranks; ++r)
        {
            fft[r].lo[2] = first(r);
            fft[r].hi[2] = first(r+1);
            peak = std::max(peak, cost(fft[r]));
        }
        if (!peak) { return false; }
        GridBox active = domain_;
        while (!cost(slice(active, 2, active.lo[2] + 1, true))) { ++active.lo[2]; }
        while (!cost(slice(active, 2, active.hi[2] - 1, false))) { --active.hi[2]; }
        long long retained = -1;
        std::vector<GridBox> boxes(ranks);
        for (int d = 2; d >= 0; --d)
        {
            for (int k = active.lo[d] + 1; k < active.hi[d]; ++k)
            {
                const int half = ranks / 2;
                const auto left = slice(active, d, k, true);
                const auto right = slice(active, d, k, false);
                if (std::max(cost(left), cost(right)) > peak * half) { continue; }
                const double a = split(left, boxes.data(), half);
                const double b = split(right, boxes.data() + half, half);
                const double load = std::max(a,b);
                if (!a || !b || load > peak || (load == peak && retained < 0)) { continue; }
                std::vector<GridBox> ordered(ranks);
                const auto kept = assign(fft, boxes, ordered);
                if (load == peak && kept <= retained) { continue; }
                grid.swap(ordered);
                retained = kept;
                peak = load;
            }
        }
        return retained >= 0;
    }

    // Each field is packed on the FFT owner and unpacked on the integration
    // owner. The reverse operation visits the same intersections. Outer
    // vacuum planes omitted by the partition do not travel in either direction.
    bool worth_exchange(const std::vector<GridBox>& fft, const std::vector<GridBox>& grid) const
    {
        if (fft.empty() || grid.size() != fft.size()) { return false; }
        GridBox active = domain_;
        active.lo[2] = grid.front().lo[2];
        active.hi[2] = grid.front().hi[2];
        double after = 0.0;
        for (const auto& box : grid)
        {
            active.lo[2] = std::min(active.lo[2], box.lo[2]);
            active.hi[2] = std::max(active.hi[2], box.hi[2]);
            after = std::max(after, cost(box));
        }
        double before = 0.0;
        double traffic = 0.0;
        double packed = 0.0;
        double remote = 0.0;
        for (std::size_t r = 0; r < fft.size(); ++r)
        {
            before = std::max(before, cost(fft[r]));
            const double send = fft[r].overlap(active).volume();
            const double receive = grid[r].volume();
            const double local = fft[r].overlap(grid[r]).volume();
            const double volume = send + receive;
            const double wire = volume - 2.0 * local;
            packed = std::max(packed, volume);
            remote = std::max(remote, wire);
            traffic = std::max(traffic, volume + wire);
        }
        if (!(before > after && after > 0.0 && packed > 0.0)) { return false; }
        // Width squared estimates pair work. Charge one read and one write
        // per copy, in scalar operations per tile point. Keep the old 15%
        // allowance for fully remote work, scaled by the busy link fraction.
        // This is a scheduling heuristic, not a prediction of elapsed time.
        const double saved = before - after;
        return saved > 2.0 * traffic && saved * packed >= 0.15 * before * remote;
    }

  private:
    GridBox domain_;
    std::size_t sy_, sz_;
    std::vector<double> sums_;

    double split(const GridBox& box, GridBox* out, int count) const
    {
        if (count == 1)
        {
            *out = box;
            return cost(box);
        }
        GridBox left, right;
        if (!bisect(box, left, right)) { return 0.0; }
        const double a = split(left, out, count/2);
        const double b = split(right, out + count/2, count/2);
        return a && b ? std::max(a,b) : 0.0;
    }

    // Hungarian assignment with negative retained volume as the cost.
    // Search one augmenting path per FFT owner. The old subset table needed
    // 2^ranks entries and a mask wide enough to represent the entire pool.
    static long long assign(const std::vector<GridBox>& fft, const std::vector<GridBox>& boxes,
                            std::vector<GridBox>& ordered)
    {
        const int ranks = static_cast<int>(fft.size());
        const auto infinity = std::numeric_limits<long long>::max();
        // Index zero is the temporary root. Boxes and owners are one-based.
        std::vector<long long> row(ranks + 1);
        std::vector<long long> col(ranks + 1);
        std::vector<long long> gap(ranks + 1);
        std::vector<int> matched(ranks + 1);
        std::vector<int> previous(ranks + 1);
        std::vector<char> used(ranks + 1);
        for (int owner = 1; owner <= ranks; ++owner)
        {
            std::fill(gap.begin(), gap.end(), infinity);
            std::fill(used.begin(), used.end(), 0);
            matched[0] = owner;
            int box = 0;
            do
            {
                used[box] = 1;
                const int r = matched[box];
                int next = 0;
                long long step = infinity;
                for (int j = 1; j <= ranks; ++j)
                {
                    if (used[j]) { continue; }
                    const long long cost = -fft[r - 1].overlap(boxes[j - 1]).volume();
                    const long long delta = cost - row[r] - col[j];
                    if (delta < gap[j])
                    {
                        gap[j] = delta;
                        previous[j] = box;
                    }
                    if (gap[j] < step)
                    {
                        step = gap[j];
                        next = j;
                    }
                }
                for (int j = 0; j <= ranks; ++j)
                {
                    if (used[j])
                    {
                        row[matched[j]] += step;
                        col[j] -= step;
                    }
                    else { gap[j] -= step; }
                }
                box = next;
            } while (matched[box]);
            do
            {
                const int from = previous[box];
                matched[box] = matched[from];
                box = from;
            } while (box);
        }
        long long retained = 0;
        for (int j = 1; j <= ranks; ++j)
        {
            const int r = matched[j] - 1;
            ordered[r] = boxes[j - 1];
            retained += fft[r].overlap(ordered[r]).volume();
        }
        return retained;
    }

    std::size_t index(int x, int y, int z) const { return (x * sy_ + y) * sz_ + z; }
    double at(int x, int y, int z) const { return sums_[index(x, y, z)]; }
    double cost(const GridBox& box) const
    {
        const auto plane = [&](int z) {
            return at(box.hi[0], box.hi[1], z) - at(box.hi[0], box.lo[1], z)
                 - at(box.lo[0], box.hi[1], z) + at(box.lo[0], box.lo[1], z);
        };
        return plane(box.hi[2]) - plane(box.lo[2]);
    }

    static GridBox slice(GridBox box, int d, int k, bool left)
    {
        if (left) { box.hi[d] = k; }
        else { box.lo[d] = k; }
        return box;
    }

    double bisect(const GridBox& box, GridBox& left, GridBox& right) const
    {
        const double total = cost(box);
        double best = total;
        for (int d = 2; d >= 0; --d)
        {
            for (int k = box.lo[d] + 1; k < box.hi[d]; ++k)
            {
                const GridBox part = slice(box, d, k, true);
                const double w = cost(part);
                const double peak = std::max(w, total - w);
                if (peak >= best) { continue; }
                best = peak;
                left = part;
                right = slice(box, d, k, false);
            }
        }
        return best < total ? best : 0.0;
    }
};
} // namespace ModuleGint
