#include "source_hamilt/module_gint/traveling_density.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
using Complex = std::complex<double>;
using Wide = std::complex<long double>;
Wide wide(Complex x) { return Wide(x.real(), x.imag()); }

void check(double scale)
{
    const int bra = 3;
    const int ket = 5;
    const int points = 7;
    std::vector<Complex> left(bra * points);
    std::vector<Complex> right(ket * points);
    std::vector<Complex> dl(left.size());
    std::vector<Complex> dr(right.size());
    std::vector<Complex> dm(bra * ket);
    for (std::size_t i = 0; i < left.size(); ++i)
    {
        left[i] = Complex(std::sin(i + 0.2), std::cos(0.3 * i));
        dl[i] = scale * Complex(std::cos(i + 0.6), std::sin(0.7 * i));
    }
    for (std::size_t i = 0; i < right.size(); ++i)
    {
        right[i] = Complex(std::cos(i + 0.3), std::sin(0.2 * i));
        dr[i] = scale * Complex(std::sin(i + 0.9), std::cos(0.6 * i));
    }
    for (std::size_t i = 0; i < dm.size(); ++i)
    {
        dm[i] = Complex(std::cos(i + 0.8), std::sin(0.4 * i));
    }
    std::vector<double> result(points, 0.0);
    std::vector<Complex> scratch;
    ModuleGint::traveling_density_increment(bra, ket, points, left.data(), dl.data(),
        right.data(), dr.data(), dm.data(), scratch, result.data());
    for (int g = 0; g < points; ++g)
    {
        Wide reference;
        for (int i = 0; i < bra; ++i)
        {
            for (int j = 0; j < ket; ++j)
            {
                const int a = g * bra + i;
                const int b = g * ket + j;
                const Wide product = std::conj(wide(dl[a])) * wide(right[b])
                    + std::conj(wide(left[a])) * wide(dr[b])
                    + std::conj(wide(dl[a])) * wide(dr[b]);
                reference += wide(dm[i * ket + j]) * product;
            }
        }
        const double tolerance = scale == 0.0 ? 0.0 : std::abs(scale) * 3.0e-13;
        EXPECT_NEAR(result[g], static_cast<double>(reference.real()), tolerance);
    }
}
}

TEST(TravelingDensity, RectangularComplexBlock) { check(0.3); }
TEST(TravelingDensity, SmallPhaseIncrement) { check(1.0e-10); }
TEST(TravelingDensity, ExactZeroIncrement) { check(0.0); }
