#include "zone_sampling.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

using namespace module_rt::zone_sampling;

namespace
{
void check_k()
{
    std::vector<int> reference;
    for (int id = 0; id < k_count; ++id)
    {
        const double x = (id % 8) / 8.;
        const double y = (id / 8 % 8) / 8.;
        const double z = (id / 64) / 12.;
        assert(matches(id, x, y, z, 1. / k_count));
        assert(!matches(id, y, x, z, 1. / 767));
        assert(!matches(id, x + 0.5, y, z, 1. / k_count));
        if (id % 8 == (3 * ((id / 8) % 8) + 2 * (id / 64)) % 8)
        {
            reference.push_back(id);
        }
    }
    assert(reference.size() == sample_count);
    for (int ranks : {1, 2, 3, 4, 5, 7, 8, 11, 17, 97, 768})
    {
        std::vector<int> ids;
        for (int rank = 0; rank < ranks; ++rank)
        {
            const int start = k_count * rank / ranks;
            const int end = k_count * (rank + 1) / ranks;
            const auto local = local_indices(start, end - start);
            for (int point : local)
            {
                assert(point >= 0 && point < end - start);
                ids.push_back(point + start);
            }
        }
        assert(ids == reference);
        assert(ids.size() * k_stride == k_count);
    }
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
        const auto mask = exact_tiles(score);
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
            assert(exact_tiles(combined) == reference);
        }
    }
}

void check_policy()
{
    Support cfg;
    cfg.zone = cfg.readout = cfg.interval = cfg.paired_grid = cfg.compatible_mesh = true;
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
    cfg.readout = false;
    assert(choose(cfg, "fast").handoff == Handoff::Off && choose(cfg, "fast").micro);
    cfg.readout = true;
    cfg.compatible_mesh = false;
    assert(choose(cfg, "fast").handoff == Handoff::Fast && !choose(cfg, "fast").micro);
    cfg.zone = false;
    assert(choose(cfg, "fast").handoff == Handoff::Off && !choose(cfg, "fast").micro);
}
} // namespace

int main()
{
    check_k();
    check_mesh();
    check_policy();
    std::cout << "96 k, 288 exact tiles, 6 choices and component fallbacks verified\n";
}
