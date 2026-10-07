#include "source_lcao/module_rt/occupied_lowdin.h"

#include <gtest/gtest.h>
#include <cmath>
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

TEST(OccupiedLowdin, WeightedCorrectionProtectsHighlyOccupiedColumn)
{
    using Complex = std::complex<double>;
    const std::vector<Complex> overlap = {1.0, 0.0, 0.0, 1.0};
    const std::vector<Complex> original = {1.0, 0.0, 1e-3, 1.0};
    std::vector<Complex> ordinary = original;
    std::vector<Complex> weighted = original;
    module_rt::occupied_lowdin(2, 2, overlap, {0, 1}, 1e-12, ordinary);
    module_rt::occupied_orthonormalize(2, 2, overlap, {0, 1}, {1.0, 1e-6},
                                      1e-12, true, nullptr, weighted);
    const double ordinary_high_change = std::hypot(std::abs(ordinary[0] - original[0]),
                                                   std::abs(ordinary[1] - original[1]));
    const double weighted_high_change = std::hypot(std::abs(weighted[0] - original[0]),
                                                   std::abs(weighted[1] - original[1]));
    EXPECT_GT(ordinary_high_change, 1e-4);
    EXPECT_LT(weighted_high_change, ordinary_high_change * 1e-4);
    module_rt::OccupiedGramDiagnostics repaired;
    module_rt::occupied_orthonormalize(2, 2, overlap, {0, 1}, {1.0, 1e-6},
                                      1e-12, false, &repaired, weighted);
    ASSERT_TRUE(repaired.available);
    EXPECT_LT(repaired.frobenius_error, 1e-13);
    EXPECT_LT(std::abs(repaired.electron_count_error), 1e-13);
}

TEST(OccupiedLowdin, DiagnosticsDoNotChangeSkippedCoefficients)
{
    using Complex = std::complex<double>;
    const std::vector<Complex> overlap = {1.0, 0.0, 0.0, 1.0};
    std::vector<Complex> coefficients = {1.0, 0.0, 0.1, 1.0};
    const auto original = coefficients;
    module_rt::OccupiedGramDiagnostics raw;
    module_rt::occupied_orthonormalize(2, 2, overlap, {0, 1}, {1.0, 1e-6},
                                      1e-12, false, &raw, coefficients);
    EXPECT_EQ(coefficients, original);
    ASSERT_TRUE(raw.available);
    EXPECT_NEAR(raw.max_diagonal_error, 0.01, 1e-14);
    EXPECT_NEAR(raw.max_offdiagonal_error, 0.1, 1e-14);
    EXPECT_GT(raw.frobenius_error, 0.14);
    EXPECT_THROW(module_rt::occupied_orthonormalize(2, 2, overlap, {0, 1}, {1.0, 0.0},
                                                   1e-12, false, &raw, coefficients),
                 std::invalid_argument);
    EXPECT_EQ(coefficients, original);
}

TEST(OccupiedLowdin, ComplexFractionalWeightsObjectiveAndDensitySpectrum)
{
    using Complex = std::complex<double>;
    const std::vector<Complex> s = {1.2, 0.0, 0.0, 0.0, 0.9, 0.0, 0.0, 0.0, 1.4};
    const std::vector<Complex> initial = {1.0, Complex(0.03, 0.02), Complex(-0.02, 0.01),
                                         Complex(0.01, -0.04), 1.0, Complex(0.02, 0.03),
                                         Complex(0.03, 0.01), Complex(-0.02, 0.01), 1.0};
    const std::vector<int> selection = {0, 1, 2};
    const std::vector<double> weights = {0.9, 0.4, 1e-6};
    auto repaired = initial;
    auto ordinary = initial;
    module_rt::occupied_orthonormalize(3, 3, s, selection, weights, 1e-12, true, nullptr, repaired);
    module_rt::occupied_lowdin(3, 3, s, selection, 1e-12, ordinary);
    const auto objective = [&](const std::vector<Complex>& coefficients) {
        double result = 0.0;
        for (int band = 0; band < 3; ++band)
        {
            for (int row = 0; row < 3; ++row)
            {
                result += weights[band] * s[row * 3 + row].real()
                          * std::norm(coefficients[band * 3 + row] - initial[band * 3 + row]);
            }
        }
        return result;
    };
    const double best = objective(repaired);
    EXPECT_LE(best, objective(ordinary) + 2e-14);
    // Independent feasible unitary rotations/phases must not improve the objective.
    for (const double angle : {-0.3, -0.1, 0.1, 0.3})
    {
        auto competitor = repaired;
        const Complex phase = std::polar(1.0, angle);
        for (int row = 0; row < 3; ++row)
        {
            competitor[row] = std::cos(angle) * repaired[row]
                              + std::sin(angle) * phase * repaired[3 + row];
            competitor[3 + row] = -std::sin(angle) * std::conj(phase) * repaired[row]
                                  + std::cos(angle) * repaired[3 + row];
            competitor[6 + row] *= phase;
        }
        EXPECT_LE(best, objective(competitor) + 2e-14);
    }
    module_rt::OccupiedGramDiagnostics gram;
    module_rt::occupied_orthonormalize(3, 3, s, selection, weights, 1e-12, false, &gram, repaired);
    EXPECT_LT(gram.frobenius_error, 5e-14);
    // In the orthonormal basis, rho=S^(1/2) C f C^dagger S^(1/2).
    // Its first three spectral moments must be those of the unchanged weights.
    std::vector<Complex> density(9, 0.0);
    for (int col = 0; col < 3; ++col)
    {
        for (int row = 0; row < 3; ++row)
        {
            for (int band = 0; band < 3; ++band)
            {
                density[col * 3 + row] += weights[band] * repaired[band * 3 + row]
                                          * std::conj(repaired[band * 3 + col])
                                          * std::sqrt(s[row * 3 + row].real() * s[col * 3 + col].real());
            }
        }
    }
    auto power = density;
    for (int exponent = 1; exponent <= 3; ++exponent)
    {
        Complex trace = 0.0;
        double expected = 0.0;
        for (int i = 0; i < 3; ++i)
        {
            trace += power[i * 3 + i];
            expected += std::pow(weights[i], exponent);
        }
        EXPECT_NEAR(trace.real(), expected, 8e-14);
        EXPECT_NEAR(trace.imag(), 0.0, 8e-14);
        std::vector<Complex> next(9, 0.0);
        for (int col = 0; col < 3; ++col)
        {
            for (int row = 0; row < 3; ++row)
            {
                for (int inner = 0; inner < 3; ++inner)
                {
                    next[col * 3 + row] += power[inner * 3 + row] * density[col * 3 + inner];
                }
            }
        }
        power.swap(next);
    }
}
