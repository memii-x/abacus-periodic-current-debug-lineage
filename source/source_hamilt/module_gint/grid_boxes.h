#pragma once

#include <algorithm>
#include <array>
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

// Four local integration boxes. The FFT still owns its original z slabs.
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

  private:
    GridBox domain_;
    std::size_t sy_, sz_;
    std::vector<double> sums_;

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
