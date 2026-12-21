#include "zone_sampling.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace module_rt::zone_sampling;

namespace
{
constexpr int k_count = 8 * 8 * 12;
constexpr int blocks_z = 8;
constexpr int tile_count = 12 * 12 * blocks_z;
constexpr int full_count = tile_count / 4;

std::vector<WeightedPoint> mesh(int nx, int ny, int nz, double offset)
{
    std::vector<WeightedPoint> result;
    for (int k = 0; k < nz; ++k)
    {
        for (int j = 0; j < ny; ++j)
        {
            for (int i = 0; i < nx; ++i)
            {
                result.push_back({{(i + offset) / nx, (j + offset) / ny, (k + offset) / nz,
                                   1.0 / (nx * ny * nz)}});
            }
        }
    }
    return result;
}

void check_k()
{
    // Preserve the established 8 x 8 x 12 diagonal exactly.
    std::vector<int> reference;
    for (int id = 0; id < k_count; ++id)
    {
        if (id % 8 == (3 * ((id / 8) % 8) + 2 * (id / 64)) % 8) { reference.push_back(id); }
    }
    const auto sample = select_points(mesh(8, 8, 12, 0.0));
    assert(sample.indices == reference && sample.stride == 8);
    for (auto points : {mesh(8, 8, 12, 0.0), mesh(6, 6, 6, 0.5), mesh(3, 8, 12, 0.0),
                        mesh(5, 7, 8, 0.5), mesh(16, 12, 1, 0.0), mesh(12, 12, 4, 0.25)})
    {
        const auto expected = select_points(points);
        assert(expected.indices.size() >= 32);
        assert(expected.indices.size() * expected.stride == points.size());
        const int n = static_cast<int>(points.size());
        for (int ranks : {1, 2, 3, 4, 5, 7, 8, 11, 17, 97, 768})
        {
            std::vector<int> ids;
            for (int rank = 0; rank < ranks; ++rank)
            {
                const int start = n * rank / ranks;
                const int end = n * (rank + 1) / ranks;
                for (const int point : expected.local(start, end - start))
                {
                    assert(point >= 0 && point < end - start);
                    ids.push_back(point + start);
                }
            }
            assert(ids == expected.indices);
        }
        std::reverse(points.begin(), points.end());
        for (auto& point : points)
        {
            for (int i = 0; i < 3; ++i) { point[i] -= point[i] > 0.5 ? 1.0 : 0.0; }
        }
        auto permuted = select_points(points).indices;
        for (int& id : permuted) { id = n - 1 - id; }
        std::reverse(permuted.begin(), permuted.end());
        assert(permuted == expected.indices);

        auto other = points;
        other[1] = other[0];
        assert(select_points(other).indices.empty());
        other = points;
        other[0][3] *= 0.5;
        assert(select_points(other).indices.empty());
        other = points;
        other[1][0] += 0.001;
        assert(select_points(other).indices.empty());
        other[1][0] = std::numeric_limits<double>::quiet_NaN();
        assert(select_points(other).indices.empty());
    }
    assert(select_points(mesh(4, 4, 4, 0.0)).indices.empty());
    assert(select_points(mesh(11, 11, 11, 0.0)).indices.empty());
    assert(select_points({}).indices.empty());
    bool rejected = false;
    try { sample.local(-1, 2); }
    catch (const std::out_of_range&) { rejected = true; }
    assert(rejected);
}

void check_mesh()
{
    for (int seed : {0, 1, 7, 937})
    {
        std::vector<double> score(tile_count);
        std::vector<int> reference(tile_count);
        for (int rank = 0; rank < 4; ++rank)
        {
            std::vector<std::pair<double, int>> order;
            for (int i = 0; i < 288; ++i)
            {
                const int id = i / 2 * 8 + 2 * rank + i % 2;
                score[id] = (id * seed) % 257;
                order.emplace_back(-score[id], i);
            }
            std::sort(order.begin(), order.end());
            for (int j = 0; j < 72; ++j)
            {
                const int i = order[j].second;
                reference[i / 2 * 8 + 2 * rank + i % 2] = 1;
            }
        }
        const auto mask = exact_tiles(score, blocks_z);
        assert(mask == reference);
        assert(std::accumulate(mask.begin(), mask.end(), 0) == full_count);
        for (int ranks : {1, 2, 3, 4, 5, 8})
        {
            std::vector<double> combined(tile_count);
            for (int rank = 0; rank < ranks; ++rank)
            {
                for (int i = 0; i < tile_count; ++i)
                {
                    if ((i % blocks_z) * ranks / blocks_z == rank)
                    {
                        combined[i] = score[i];
                    }
                }
            }
            assert(exact_tiles(combined, blocks_z) == reference);
        }
    }
}

Policy choose(const Support& support, const char* request)
{
    Votes votes;
    votes.add(support, request);
    return votes.decision();
}

void check_policy()
{
    assert(return_to_full(2.e-8, .15, 1.e-8));
    assert(!return_to_full(2.e-8, .25, 1.e-8));
    assert(!return_to_full(1.e-9, .60, 1.e-8));
    assert(!return_to_full(std::numeric_limits<double>::infinity(), 0.0, 1.e-8));
    assert(!return_to_full(.1, std::numeric_limits<double>::quiet_NaN(), 1.e-8));
    const auto odd = exact_tiles(std::vector<double>(21, 0.0), 3);
    assert(std::accumulate(odd.begin(), odd.end(), 0) == 6);
    assert(odd[0] && odd[1] && odd[2] && odd[3] && odd[4] && odd[5]);
    bool rejected = false;
    try { exact_tiles({2.0, 1.0, 2.0}, 2); }
    catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
    Support cfg;
    cfg.current = Current::Zone;
    cfg.zone = cfg.interval = cfg.paired_grid = cfg.compatible_mesh = true;
    for (bool predict : {false, true})
    {
        cfg.joint = predict;
        for (const char* name : {"off", "check", "fast"})
        {
            const Policy result = choose(cfg, name);
            assert(result.micro == predict);
            assert((result.handoff == Handoff::Fast) == (name[0] == 'f'));
            assert((result.handoff == Handoff::Check) == (name[0] == 'c'));
        }
    }
    cfg.current = Current::Host;
    assert(choose(cfg, "fast").handoff == Handoff::Off && choose(cfg, "fast").micro);
    cfg.current = Current::None;
    const auto silent = choose(cfg, "fast");
    assert(!silent.read_current && silent.handoff == Handoff::Fast);
    assert(choose(cfg, "check").handoff == Handoff::Off);
    cfg.paired_rows = false;
    assert(choose(cfg, "fast").handoff == Handoff::Off);
    cfg.paired_rows = true;
    Votes votes;
    votes.add(cfg, "fast");
    cfg.current = Current::Zone;
    votes.add(cfg, "fast");
    assert(votes.decision().micro && votes.decision().handoff == Handoff::Off);
    assert(choose(cfg, "fast").read_current);
    cfg.compatible_mesh = false;
    assert(choose(cfg, "fast").handoff == Handoff::Fast && !choose(cfg, "fast").micro);
    assert(choose(cfg, "verify_grid").handoff == Handoff::VerifyGrid);
    cfg.paired_grid = false;
    assert(choose(cfg, "verify_grid").handoff == Handoff::Off);
    cfg.paired_grid = true;
    cfg.zone = false;
    assert(choose(cfg, "fast").handoff == Handoff::Off && !choose(cfg, "fast").micro);
}
} // namespace

int main()
{
    check_k();
    check_mesh();
    check_policy();
    std::cout << "Uniform, shifted, permuted and irregular k lists, mesh and policy checks passed\n";
}
