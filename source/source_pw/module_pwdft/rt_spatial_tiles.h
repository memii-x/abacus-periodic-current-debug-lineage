#ifndef PW_RT_SPATIAL_TILES_H
#define PW_RT_SPATIAL_TILES_H

#include <array>
#include <cmath>
#include <limits>

namespace pw
{
namespace spatial
{
using Shape = std::array<int, 3>;

inline bool needs_split(int nz, int bz, int ranks)
{
    return bz > 0 && ranks > 0 && nz >= ranks && nz % bz == 0 && nz / bz < ranks;
}

// Estimate work on the busiest z slab. The orbital support box expands
// with tile span. Both axes of a local pair run over that enlarged support.
// A tile carries an estimated 16 point-equivalents of pair setup overhead.
inline double cost(const Shape& b, int nz, int ranks, const std::array<double, 3>& spacing_over_diameter)
{
    const int layers = nz / b[2];
    const int peak = layers / ranks + (layers % ranks != 0);
    const double rows = b[0] * b[1] * b[2];
    double support = 1.0;
    for (int i = 0; i < 3; ++i) { support *= 1.0 + (b[i] - 1) * spacing_over_diameter[i]; }
    return support * support * (1.0 + 16.0 / rows) * peak / layers;
}

// Cost multiplies three support factors, squares the product and scales
// by row and slab counts. Compare both evaluations on the scale of the
// current score so a permutation of equal axes cannot win by roundoff.
inline bool improves(double candidate, double reference)
{
    const double margin = 32.0 * std::numeric_limits<double>::epsilon() * reference;
    return std::isfinite(candidate) && candidate >= 0.0 && std::isfinite(reference)
        && reference - candidate > margin;
}

inline Shape choose(const Shape& mesh, const Shape& original, int ranks,
                    const std::array<double, 3>& spacing_over_diameter)
{
    if (ranks <= 0) { return original; }
    for (int i = 0; i < 3; ++i)
    {
        if (mesh[i] <= 0 || original[i] <= 0 || mesh[i] % original[i]
            || !(spacing_over_diameter[i] > 0.0)) { return original; }
    }
    // A vacant FFT slab vetoes the SCF trial on every rank. Keep the
    // in-plane panels and use the largest z divisor covering the pool.
    if (needs_split(mesh[2], original[2], ranks))
    {
        int depth = mesh[2] / ranks;
        while (mesh[2] % depth != 0) { --depth; }
        return {{original[0], original[1], depth}};
    }
    Shape best = original;
    double score = cost(best, mesh[2], ranks, spacing_over_diameter);
    // Enumerate divisors of the actual grid. Never pad or reinitialise it.
    for (int x = 2; x <= 6; ++x)
    for (int y = 2; y <= 6; ++y)
    for (int z = 2; z <= 6; ++z)
    {
        const int rows = x * y * z;
        if (rows > 125 || mesh[0] % x || mesh[1] % y || mesh[2] % z || mesh[2] / z < ranks) { continue; }
        const Shape b = {{x,y,z}};
        const double value = cost(b, mesh[2], ranks, spacing_over_diameter);
        if (improves(value, score))
        {
            best = b;
            score = value;
        }
    }
    return best;
}
} // namespace spatial
} // namespace pw
#endif
