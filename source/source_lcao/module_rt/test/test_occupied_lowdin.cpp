#include "source_lcao/module_rt/occupied_lowdin.h"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

TEST(OccupiedLowdin, NonorthogonalMetricAndNonprefixSelection)
{
    using Complex = std::complex<double>;
    const std::vector<Complex> s = {2.0, Complex(0.2, -0.1), Complex(0.2, 0.1), 1.5};
    std::vector<Complex> c = {Complex(1.1, 0.1), Complex(0.1, 0.2),
                              Complex(7.0, 2.0), Complex(9.0, 1.0),
                              Complex(0.2, -0.1), Complex(0.9, 0.1)};
    const auto original = c;
    module_rt::occupied_lowdin(2, 3, s, {2, 0}, 1e-12, c);
    EXPECT_EQ(c[2], original[2]);
    EXPECT_EQ(c[3], original[3]);
    const int selected[] = {2, 0};
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            Complex gram(0.0, 0.0);
            for (int row = 0; row < 2; ++row)
            {
                for (int col = 0; col < 2; ++col)
                {
                    gram += std::conj(c[selected[i] * 2 + row]) * s[col * 2 + row] * c[selected[j] * 2 + col];
                }
            }
            const Complex expected = i == j ? Complex(1.0, 0.0) : Complex(0.0, 0.0);
            EXPECT_NEAR(std::abs(gram - expected), 0.0, 2e-14);
        }
    }
}

TEST(OccupiedLowdin, TransactionalRejectionAndEmptySelection)
{
    using Complex = std::complex<double>;
    const std::vector<Complex> s = {1.0, 0.0, 0.0, 1.0};
    std::vector<Complex> c = {1.0, 0.0, 1.0, 0.0};
    const auto original = c;
    EXPECT_THROW(module_rt::occupied_lowdin(2, 2, s, {0, 1}, 1e-12, c), std::runtime_error);
    EXPECT_EQ(c, original);
    EXPECT_THROW(module_rt::occupied_lowdin(2, 2, s, {0, 0}, 1e-12, c), std::invalid_argument);
    EXPECT_EQ(c, original);
    module_rt::occupied_lowdin(2, 2, s, {}, 1e-12, c);
    EXPECT_EQ(c, original);
    c[0] = Complex(std::numeric_limits<double>::infinity(), 0.0);
    const auto invalid = c;
    EXPECT_THROW(module_rt::occupied_lowdin(2, 2, s, {0}, 1e-12, c), std::runtime_error);
    EXPECT_EQ(c, invalid);
}
