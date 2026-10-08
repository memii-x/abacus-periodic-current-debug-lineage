#include "../metric_root_jet.h"
#include "../fixed_ion_phase_jet.h"
#include "../actual_map_defect_jet.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Jets = std::array<Matrix, 4>;

Matrix multiply(const int n, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(n) * n);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            for (int i = 0; i < n; ++i)
            {
                out[row + col * n] += a[row + i * n] * b[i + col * n];
            }
        }
    }
    return out;
}

Matrix add(Matrix a, const Matrix& b, const double weight)
{
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        a[i] += weight * b[i];
    }
    return a;
}

Matrix scale(Matrix a, const double weight)
{
    for (Complex& z : a)
    {
        z *= weight;
    }
    return a;
}

double distance(const Matrix& a, const Matrix& b)
{
    double error = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        error = std::hypot(error, std::abs(a[i] - b[i]));
    }
    return error;
}

Jets square_jet(const int n, const Jets& r)
{
    const int binomial[4][4] = {{1, 0, 0, 0}, {1, 1, 0, 0}, {1, 2, 1, 0}, {1, 3, 3, 1}};
    Jets result;
    for (int order = 0; order < 4; ++order)
    {
        result[order].resize(static_cast<std::size_t>(n) * n);
        for (int j = 0; j <= order; ++j)
        {
            const Matrix term = multiply(n, r[j], r[order - j]);
            result[order] = add(result[order], term, binomial[order][j]);
        }
    }
    return result;
}

Jets polynomial_roots()
{
    return {{
        {1.6, Complex(0.1, -0.04), Complex(0.1, 0.04), 1.1},
        {0.1, Complex(0.2, -0.06), Complex(0.2, 0.06), -0.12},
        {0.04, Complex(0.02, -0.08), Complex(0.02, 0.08), 0.06},
        {-0.03, Complex(0.01, 0.02), Complex(0.01, -0.02), 0.05}}};
}

Matrix phase_overlap(const Complex phase)
{
    const Matrix block = {Complex(0.04, 0.02), Complex(-0.05, 0.04),
                          Complex(0.09, -0.03), Complex(0.03, -0.01)};
    Matrix result = {2.2, 0.0, 0.0, 1.7};
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            const int index = row + col * 2;
            const int transposed = col + row * 2;
            result[index] += phase * block[index] + std::conj(phase) * std::conj(block[transposed]);
        }
    }
    return result;
}

Matrix exact_root_at(const double time)
{
    const double angle = 0.5 - 0.6 * time - 0.1 * time * time + 0.03 * time * time * time;
    const Complex phase = std::polar(1.0, angle);
    const Matrix s = phase_overlap(phase);
    const double determinant = (s[0] * s[3] - s[1] * s[2]).real();
    const double d = std::sqrt(determinant);
    const double denominator = std::sqrt((s[0] + s[3]).real() + 2 * d);
    const Matrix identity = {1.0, 0.0, 0.0, 1.0};
    const Matrix numerator = add(s, identity, d);
    const double inverse_denominator = 1 / denominator;
    return scale(numerator, inverse_denominator);
}
}

TEST(MetricRootJet, NoncommutingPolynomialAllOrders)
{
    const Jets expected = polynomial_roots();
    const Jets overlap = square_jet(2, expected);
    const Jets before = overlap;
    const module_rt::MetricRootJetSettings settings;
    const auto result = module_rt::metric_root_jet(2, overlap, settings);
    EXPECT_EQ(result.eigensolves, 1);
    EXPECT_EQ(overlap, before);
    for (int order = 0; order < 4; ++order)
    {
        EXPECT_LT(distance(result.derivatives[order], expected[order]), 3e-13);
        EXPECT_LT(result.reconstruction_residuals[order], 3e-13);
    }
    EXPECT_LT(result.inverse_residual, 3e-13);
    // Omitting the first derivative changes the higher-order inferred roots.
    Jets changed = overlap;
    changed[1] = Matrix(4);
    const auto wrong = module_rt::metric_root_jet(2, changed, settings);
    EXPECT_GT(distance(wrong.derivatives[2], expected[2]), 0.01);
    EXPECT_GT(distance(wrong.derivatives[3], expected[3]), 0.01);
}

TEST(MetricRootJet, ConditionedDiagonalThreeDimensions)
{
    Jets expected;
    for (Matrix& matrix : expected)
    {
        matrix.resize(9);
    }
    const double roots[] = {1.0, 5.0, 20.0};
    const double first[] = {0.2, -0.1, 0.3};
    const double second[] = {0.03, 0.06, -0.02};
    const double third[] = {0.0, 0.1, -0.03};
    for (int i = 0; i < 3; ++i)
    {
        expected[0][i + i * 3] = roots[i];
        expected[1][i + i * 3] = first[i];
        expected[2][i + i * 3] = second[i];
        expected[3][i + i * 3] = third[i];
    }
    const Jets overlap = square_jet(3, expected);
    const module_rt::MetricRootJetSettings settings;
    const auto result = module_rt::metric_root_jet(3, overlap, settings);
    for (int order = 0; order < 4; ++order)
    {
        EXPECT_LT(distance(result.derivatives[order], expected[order]), 2e-13);
    }
    EXPECT_EQ(result.eigensolves, 1);
}

TEST(MetricRootJet, FixedIonPhaseRootAndDefectPipeline)
{
    const std::array<double, 3> displacement = {{1.0, 0.0, 0.0}};
    const std::array<double, 3> a = {{0.13, 0.0, 0.0}};
    const std::array<double, 3> e = {{0.6, 0.0, 0.0}};
    const std::array<double, 3> edot = {{0.2, 0.0, 0.0}};
    const std::array<double, 3> eddot = {{-0.18, 0.0, 0.0}};
    const auto phases = module_rt::fixed_ion_phase_jet(0.37, displacement, a, e, edot, eddot);
    Jets overlap;
    const Matrix base = {2.2, 0.0, 0.0, 1.7};
    for (int order = 0; order < 4; ++order)
    {
        overlap[order] = phase_overlap(phases[order]);
        if (order > 0)
        {
            overlap[order] = add(overlap[order], base, -1.0);
        }
    }
    const module_rt::MetricRootJetSettings settings;
    const auto result = module_rt::metric_root_jet(2, overlap, settings);
    const Matrix exact = exact_root_at(0.0);
    EXPECT_LT(distance(result.derivatives[0], exact), 3e-13);
    const auto central_difference = [&](const double h, const int order) {
        const Matrix plus = exact_root_at(h);
        const double minus_time = -h;
        const Matrix minus = exact_root_at(minus_time);
        if (order == 1)
        {
            const Matrix delta = add(plus, minus, -1.0);
            const double inverse_h = 1 / (2 * h);
            return scale(delta, inverse_h);
        }
        if (order == 2)
        {
            const Matrix sum = add(plus, minus, 1.0);
            const Matrix delta = add(sum, exact, -2.0);
            const double inverse_h2 = 1 / (h * h);
            return scale(delta, inverse_h2);
        }
        const double twice = 2 * h;
        const double minus_twice = -twice;
        const Matrix plus2 = exact_root_at(twice);
        const Matrix minus2 = exact_root_at(minus_twice);
        Matrix delta = add(plus2, plus, -2.0);
        delta = add(delta, minus, 2.0);
        delta = add(delta, minus2, -1.0);
        const double inverse_h3 = 1 / (2 * h * h * h);
        return scale(delta, inverse_h3);
    };
    const Matrix d1 = central_difference(1e-5, 1);
    const Matrix d2 = central_difference(1e-3, 2);
    const Matrix d3 = central_difference(3e-3, 3);
    EXPECT_LT(distance(result.derivatives[1], d1), 2e-10);
    EXPECT_LT(distance(result.derivatives[2], d2), 2e-7);
    EXPECT_LT(distance(result.derivatives[3], d3), 2e-6);
    module_rt::ActualMapJet jet;
    jet.root_derivatives = result.derivatives;
    jet.inverse_root = result.inverse_root;
    const Matrix f = {Complex(0.0, -0.4), 0.0, 0.0, Complex(0.0, -1.3)};
    const Matrix zero(4);
    jet.physical_derivatives = {{f, zero, zero}};
    const Matrix left = multiply(2, result.inverse_root, f);
    const Matrix physical = multiply(2, left, result.derivatives[0]);
    const Matrix connection = multiply(2, result.inverse_root, result.derivatives[1]);
    jet.coefficient_generator = add(physical, connection, -1.0);
    jet.stage_quadratic_coefficient = zero; // specified true-midpoint L0 stage, not production L2
    const auto extracted = module_rt::actual_map_defect_jet(2, jet, 1e-10);
    EXPECT_LT(extracted.first_residual, 3e-13);
    EXPECT_LT(extracted.second_residual, 3e-13);
}

TEST(MetricRootJet, RejectsInvalidInputAndPreservesIt)
{
    const Jets expected = polynomial_roots();
    const Jets overlap = square_jet(2, expected);
    module_rt::MetricRootJetSettings settings;
    EXPECT_THROW(module_rt::metric_root_jet(0, overlap, settings), std::runtime_error);
    auto bad = overlap;
    bad[2][0] += Complex(0.0, 0.1);
    const auto before = bad;
    EXPECT_THROW(module_rt::metric_root_jet(2, bad, settings), std::runtime_error);
    EXPECT_EQ(bad, before);
    bad = overlap;
    bad[0] = {1.0, 0.0, 0.0, 0.0};
    EXPECT_THROW(module_rt::metric_root_jet(2, bad, settings), std::runtime_error);
    bad = overlap;
    bad[3][0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::metric_root_jet(2, bad, settings), std::runtime_error);
    bad = overlap;
    bad[1].resize(3);
    EXPECT_THROW(module_rt::metric_root_jet(2, bad, settings), std::runtime_error);
    settings.eigenvalue_floor = 1000.0;
    EXPECT_THROW(module_rt::metric_root_jet(2, overlap, settings), std::runtime_error);
    settings.eigenvalue_floor = 1e-12;
    settings.residual_tolerance = 0.0;
    EXPECT_THROW(module_rt::metric_root_jet(2, overlap, settings), std::runtime_error);
}
