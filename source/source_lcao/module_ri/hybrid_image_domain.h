#ifndef HYBRID_IMAGE_DOMAIN_H
#define HYBRID_IMAGE_DOMAIN_H

#include <RI/global/Tensor.h>
#include <RI/global/Global_Func-2.h>
#include <array>
#include <algorithm>
#include <complex>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace RI_2D_Comm
{
using ImageCell = std::array<int, 3>;

inline ImageCell centered_image(const ImageCell& cell, const ImageCell& period)
{
    ImageCell result;
    for (int d = 0; d < 3; ++d)
    {
        if (period[d] <= 0)
        {
            throw std::invalid_argument("Nonpositive RI image period");
        }
        const long long p = period[d];
        const long long c = cell[d];
        result[d] = static_cast<int>((c % p + 3 * p / 2) % p - p / 2);
    }
    return result;
}

// In all four exchange terms the two fitted pairs and their metric are
// C(a,a2), V(a,b), C(b,b2-b). The densities may differ between terms and
// between iterations. Keep every possible endpoint of those three factors.
// Inputs are LibRI's communicated, screened blocks on THIS contraction rank.
// This projection is not a valid filter on the originating ranks' density.
using ImageSite = std::pair<int, ImageCell>;

inline void retain_sites(std::vector<ImageSite>& sites, const std::set<ImageSite>& allowed)
{
    const auto unused = [&allowed](const ImageSite& site) {
        return allowed.count(site) == 0;
    };
    const auto end = std::remove_if(sites.begin(), sites.end(), unused);
    sites.erase(end, sites.end());
}

template <class Lists, class Blocks>
void restrict_exchange_lists(Lists& lists, const Blocks& cs, const Blocks& vs, const ImageCell& period)
{
    std::set<ImageSite> left;
    std::set<ImageSite> centers;
    std::set<ImageSite> right;
    for (int a : lists.a01)
    {
        const auto c = cs.find(a);
        const auto v = vs.find(a);
        if (c == cs.end() || v == vs.end()) { continue; }
        for (const auto& block : c->second) { left.insert(block.first); }
        for (const auto& block : v->second) { centers.insert(block.first); }
    }
    retain_sites(lists.a2, left);
    retain_sites(lists.b01, centers);
    for (const ImageSite& b : lists.b01)
    {
        const auto c = cs.find(b.first);
        if (c == cs.end()) { continue; }
        for (const auto& block : c->second)
        {
            ImageCell translated;
            for (int d = 0; d < 3; ++d)
            {
                translated[d] = b.second[d] + block.first.second[d];
            }
            const ImageCell cell = centered_image(translated, period);
            right.emplace(block.first.first, cell);
        }
    }
    retain_sites(lists.b2, right);
}

// Use the existing LibRI max-norm threshold, with no additional approximation.
template <typename T>
ImageCell retained_image_extent(std::map<int, std::map<std::pair<int, ImageCell>, RI::Tensor<T>>>& blocks,
                                const double threshold)
{
    ImageCell extent{{0, 0, 0}};
    for (auto& row : blocks)
    {
        for (auto block = row.second.begin(); block != row.second.end();)
        {
            const double norm = block->second.norm(std::numeric_limits<double>::max());
            if (!std::isfinite(norm))
            {
                throw std::runtime_error("Nonfinite hybrid RI integral");
            }
            if (norm <= threshold)
            {
                block = row.second.erase(block);
                continue;
            }
            for (int d = 0; d < 3; ++d)
            {
                const long long value = block->first.second[d];
                const long long magnitude = value < 0 ? -value : value;
                if (magnitude > std::numeric_limits<int>::max() / 8)
                {
                    throw std::overflow_error("Hybrid RI integral displacement too large");
                }
                extent[d] = std::max(extent[d], static_cast<int>(magnitude));
            }
            ++block;
        }
    }
    return extent;
}

// Restrict unwrapped derivative blocks to the exact retained (iat0, iat1, cell)
// support of the screened energy integrals so force/stress derivatives never
// retain contributions from blocks pruned before BvK folding.
template <typename T, std::size_t N>
void restrict_unwrapped_derivatives_to_support(
    std::map<int, std::map<std::pair<int, ImageCell>, std::array<RI::Tensor<T>, N>>>& derivatives,
    const std::map<int, std::map<std::pair<int, ImageCell>, RI::Tensor<T>>>& support)
{
    for (auto row = derivatives.begin(); row != derivatives.end();)
    {
        const auto support_row = support.find(row->first);
        if (support_row == support.end())
        {
            row = derivatives.erase(row);
            continue;
        }
        for (auto block = row->second.begin(); block != row->second.end();)
        {
            if (support_row->second.find(block->first) == support_row->second.end())
            {
                block = row->second.erase(block);
            }
            else
            {
                ++block;
            }
        }
        if (row->second.empty())
        {
            row = derivatives.erase(row);
        }
        else
        {
            ++row;
        }
    }
}

inline ImageCell hybrid_image_period(const ImageCell& c_extent, const ImageCell& v_extent)
{
    ImageCell period;
    for (int d = 0; d < 3; ++d)
    {
        const long long bound = static_cast<long long>(v_extent[d]) + 2LL * c_extent[d];
        // LibRI's centered modulo internally forms 3*period.
        const long long max_bound = (std::numeric_limits<int>::max() / 3LL - 1) / 2;
        if (c_extent[d] < 0 || v_extent[d] < 0 || bound > max_bound)
        {
            throw std::overflow_error("Hybrid RI image domain too large");
        }
        period[d] = static_cast<int>(2 * bound + 1);
    }
    return period;
}

template <typename T>
void unfold_hybrid_images(std::vector<std::map<int, std::map<std::pair<int, ImageCell>, RI::Tensor<T>>>>& density,
                          const ImageCell& physical_period, const ImageCell& image_period,
                          const std::array<double, 3>& mesh_origin,
                          const std::array<double, 3>& input_phase_per_cell)
{
    // Convert each raw source to the ordinary NAO frame BEFORE history mixing.
    // Fuse exp(-i k0.B) and exp(-i A_source.R) into one tensor multiplication.
    // input_phase_per_cell[d] is A_source.(lat0 * lattice_row[d]), in radians.
    // Pass zeros when only unfolding an ordinary density without a field phase.
    // On a regular full mesh, D(R+B) = exp(-i 2*pi*k0.B) D(R).
    // Any mesh point can serve as k0; B is a physical BvK translation.
    for (int d = 0; d < 3; ++d)
    {
        if (physical_period[d] <= 0)
        {
            throw std::invalid_argument("Nonpositive RI image period");
        }
    }
    using RowMap = std::map<std::pair<int, ImageCell>, RI::Tensor<T>>;
    std::vector<RowMap*> row_tasks;
    for (auto& spin : density)
    {
        for (auto& row : spin)
        {
            row_tasks.push_back(&row.second);
        }
    }
    const double two_pi = 2.0 * std::acos(-1.0);
    const std::size_t ntasks = row_tasks.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if (ntasks > 1)
#endif
    for (std::size_t itask = 0; itask < ntasks; ++itask)
    {
        RowMap& row_blocks = *row_tasks[itask];
        std::map<int, std::map<ImageCell, RI::Tensor<T>>> by_atom;
        for (const auto& block : row_blocks)
        {
            by_atom[block.first.first].emplace(block.first.second, block.second);
        }
        RowMap unfolded;
        for (const auto& atom : by_atom)
        {
            for (int x = -image_period[0] / 2; x <= image_period[0] / 2; ++x)
            {
                for (int y = -image_period[1] / 2; y <= image_period[1] / 2; ++y)
                {
                    for (int z = -image_period[2] / 2; z <= image_period[2] / 2; ++z)
                    {
                        const ImageCell cell{{x, y, z}};
                        const ImageCell representative = centered_image(cell, physical_period);
                        const auto source = atom.second.find(representative);
                        if (source != atom.second.end())
                        {
                            double cycles = 0.0;
                            double input_phase = 0.0;
                            for (int d = 0; d < 3; ++d)
                            {
                                cycles += mesh_origin[d] * (cell[d] - representative[d]);
                                input_phase += input_phase_per_cell[d] * cell[d];
                            }
                            const double angle = -two_pi * std::remainder(cycles, 1.0) - input_phase;
                            const std::complex<double> twist = std::exp(std::complex<double>(0.0, angle));
                            const T factor = RI::Global_Func::convert<T>(twist);
                            const auto image = source->second * factor;
                            unfolded.emplace(std::make_pair(atom.first, cell), image);
                        }
                    }
                }
            }
        }
        row_blocks.swap(unfolded);
    }
}

template <typename T>
void decode_hybrid_images(std::map<int, std::map<std::pair<int, ImageCell>, RI::Tensor<T>>>& blocks,
                          const ImageCell& period)
{
    for (auto& row : blocks)
    {
        std::map<std::pair<int, ImageCell>, RI::Tensor<T>> decoded;
        for (const auto& block : row.second)
        {
            const ImageCell cell = centered_image(block.first.second, period);
            const auto inserted = decoded.emplace(std::make_pair(block.first.first, cell), block.second);
            if (!inserted.second)
            {
                throw std::runtime_error("Aliased output in hybrid RI image domain");
            }
        }
        row.second.swap(decoded);
    }
}

using ExchangeSector = std::map<std::pair<int, int>, std::set<ImageCell>>;

inline ImageCell opposite_image(const ImageCell& cell)
{
    return {{-cell[0], -cell[1], -cell[2]}};
}

// A representative sector need not contain (b,a,-R) for every (a,b,R).
// Contract the up/down block on their union before restoring either channel.
inline ExchangeSector with_adjoint_images(const ExchangeSector& sector)
{
    ExchangeSector result = sector;
    for (const auto& pair : sector)
    {
        auto& reverse = result[{pair.first.second, pair.first.first}];
        for (const auto& cell : pair.second) { reverse.insert(opposite_image(cell)); }
    }
    return result;
}

template <typename T>
using ExchangeBlocks = std::map<int, std::map<std::pair<int, ImageCell>, RI::Tensor<T>>>;

// Called on decoded actual images, before MPI redistribution. Each local
// partial sum is sent to the owner of its own (possibly reversed) key.
template <typename T>
ExchangeBlocks<T> take_spin_adjoint(ExchangeBlocks<T>& up_down, const ExchangeSector* sector)
{
    const auto keep = [sector](int first, int second, const ImageCell& cell)
    {
        if (!sector) { return true; }
        const auto pair = sector->find({first, second});
        return pair != sector->end() && pair->second.count(cell) != 0;
    };
    ExchangeBlocks<T> down_up;
    for (auto& row : up_down)
    {
        for (auto block = row.second.begin(); block != row.second.end();)
        {
            const int a = row.first;
            const int b = block->first.first;
            const auto& image = block->first.second;
            const auto reverse = opposite_image(image);
            if (keep(b, a, reverse))
            {
                down_up[b][{a, reverse}] = block->second.conjugate().transpose();
            }
            if (keep(a, b, image)) { ++block; }
            else { block = row.second.erase(block); }
        }
    }
    return down_up;
}
} // namespace RI_2D_Comm
#endif
