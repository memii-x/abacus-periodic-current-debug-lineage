#ifndef SOURCE_LCAO_RADIAL_PRODUCTS_H
#define SOURCE_LCAO_RADIAL_PRODUCTS_H

#include <cassert>
#include <cstddef>

namespace radial_products
{
// One lane per independent integral. Consecutive k values of one integral
// must not be reduced in parallel: retain Integral::Simpson_Integral order.
constexpr int lanes = 16;

inline void integrate(const int mesh, const double step, const double* row,
                      const double* products, double* values)
{
    assert(mesh >= 3 && (mesh & 1));
    double sums[lanes] = {};
    for (int i = 1; i < mesh - 2; i += 2)
    {
        const double* odd = products + std::size_t(i) * lanes;
        const double* even = odd + lanes;
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int j = 0; j < lanes; ++j)
        {
            const double a = row[i] * odd[j];
            const double b = row[i + 1] * even[j];
            sums[j] += a + a + b;
        }
    }
    const double* last = products + std::size_t(mesh - 1) * lanes;
    const double* penultimate = last - lanes;
    for (int j = 0; j < lanes; ++j)
    {
        const double a = row[mesh - 2] * penultimate[j];
        sums[j] += a + a;
        sums[j] += sums[j];
        sums[j] += row[0] * products[j] + row[mesh - 1] * last[j];
        values[j] = sums[j] * (step / 3.0);
    }
}
} // namespace radial_products
#endif
