#pragma once
#include <algorithm>
#include <cstdint>

namespace ModuleGint
{
struct MeshPairWindow
{
    int first;
    int count;
};

// Bound the common support of two atoms by either one short GEMM or the
// original grid. The short size is uniform across the batch for dispatch.
inline MeshPairWindow mesh_pair_window(const std::uint64_t* a, const std::uint64_t* b,
                                       int mesh, int short_size)
{
    const int words = (mesh + 63) / 64;
    int lo = 0;
    while (lo < words && !(a[lo] & b[lo])) { ++lo; }
    if (lo == words) { return {0, 0}; }
    int hi = words - 1;
    while (!(a[hi] & b[hi])) { --hi; }
    int first = 64 * lo;
    for (auto bits = a[lo] & b[lo]; !(bits & 1); bits >>= 1) { ++first; }
    int end = 64 * hi + 64;
    for (auto bits = a[hi] & b[hi]; !(bits >> 63); bits <<= 1) { --end; }
    if (end - first > short_size) { return {0, mesh}; }
    return {std::min(first, mesh - short_size), short_size};
}
}
