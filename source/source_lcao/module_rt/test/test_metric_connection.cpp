#include "../metric_connection.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

Matrix multiply(const Matrix& a, const Matrix& b)
{
    Matrix out(4, Complex(0.0, 0.0));
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            for (int k = 0; k < 2; ++k)
            {
                out[col * 2 + row] += a[k * 2 + row] * b[col * 2 + k];
            }
        }
    }
    return out;
}

Matrix adjoint(const Matrix& a)
{
    return {std::conj(a[0]), std::conj(a[2]), std::conj(a[1]), std::conj(a[3])};
}

Matrix combine(const Matrix& a, const Matrix& b, const double sign)
{
    Matrix out(4);
    for (int i = 0; i < 4; ++i)
    {
        out[i] = a[i] + sign * b[i];
    }
    return out;
}

Matrix inverse(const Matrix& a)
{
    const Complex determinant = a[0] * a[3] - a[1] * a[2];
    return {a[3] / determinant, -a[1] / determinant, -a[2] / determinant, a[0] / determinant};
}

void close(const Matrix& a, const Matrix& b, const double tolerance)
{
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        EXPECT_LT(std::abs(a[i] - b[i]), tolerance) << i;
    }
}

struct Example
{
    Matrix r = {2.0, Complex(0.0, -0.3), Complex(0.0, 0.3), 1.4};
    Matrix rdot = {0.2, Complex(0.1, -0.07), Complex(0.1, 0.07), -0.15};
    Matrix f = {Complex(0.0, -0.5), Complex(-0.4, 0.2), Complex(0.4, 0.2), Complex(0.0, -1.7)};
    Matrix s;
    Matrix sdot;
    Matrix lc;

    Example()
    {
        s = multiply(r, r);
        const Matrix left = multiply(r, rdot);
        const Matrix right = multiply(rdot, r);
        sdot = combine(left, right, 1.0);
        const Matrix ir = inverse(r);
        const Matrix fr = multiply(f, r);
        const Matrix lphysical = multiply(ir, fr);
        const Matrix lconnection = multiply(ir, rdot);
        lc = combine(lphysical, lconnection, -1.0);
    }
};
}

TEST(MetricConnection, DiagonalAnalytic)
{
    const Matrix s = {4.0, 0.0, 0.0, 9.0};
    const Matrix sdot = {2.0, 0.0, 0.0, -6.0};
    const Matrix lc = {Complex(-0.25, -0.5), 0.0, 0.0, Complex(1.0 / 3.0, -1.7)};
    const module_rt::MetricConnectionSettings settings;
    const auto result = module_rt::metric_connection(2, s, sdot, lc, settings);
    const Matrix r = {2.0, 0.0, 0.0, 3.0};
    const Matrix ir = {0.5, 0.0, 0.0, 1.0 / 3.0};
    const Matrix rd = {0.5, 0.0, 0.0, -1.0};
    const Matrix f = {Complex(0.0, -0.5), 0.0, 0.0, Complex(0.0, -1.7)};
    close(result.root, r, 1e-13);
    close(result.inverse_root, ir, 1e-13);
    close(result.root_derivative, rd, 1e-13);
    close(result.physical_generator, f, 1e-13);
    EXPECT_DOUBLE_EQ(result.smallest_eigenvalue, 4.0);
    EXPECT_DOUBLE_EQ(result.largest_eigenvalue, 9.0);
}

TEST(MetricConnection, NoncommutingComplexDerivative)
{
    const Example e;
    const module_rt::MetricConnectionSettings settings;
    const auto result = module_rt::metric_connection(2, e.s, e.sdot, e.lc, settings);
    close(result.root, e.r, 2e-13);
    close(result.root_derivative, e.rdot, 2e-13);
    close(result.physical_generator, e.f, 2e-13);
    EXPECT_LT(result.root_residual, 1e-13);
    EXPECT_LT(result.sylvester_residual, 1e-13);
    EXPECT_LT(result.compatibility_residual, 1e-13);
    EXPECT_LT(result.antihermitian_residual, 1e-13);
    const Matrix ir = inverse(e.r);
    const Matrix naive_twice = multiply(e.sdot, ir);
    double wrong_error = 0.0;
    for (int i = 0; i < 4; ++i)
    {
        wrong_error += std::norm(naive_twice[i] / 2.0 - e.rdot[i]);
    }
    EXPECT_GT(std::sqrt(wrong_error), 0.01);
}

TEST(MetricConnection, UnitaryCoordinateCovariance)
{
    const Example e;
    const double angle = 0.6;
    const Complex phase = std::polar(1.0, 0.4);
    const Matrix u = {std::cos(angle), -std::sin(angle) * std::conj(phase),
                      std::sin(angle) * phase, std::cos(angle)};
    const Matrix ua = adjoint(u);
    const auto rotate = [&](const Matrix& a) {
        const Matrix left = multiply(ua, a);
        return multiply(left, u);
    };
    const Matrix s = rotate(e.s);
    const Matrix sd = rotate(e.sdot);
    const Matrix lc = rotate(e.lc);
    const module_rt::MetricConnectionSettings settings;
    const auto result = module_rt::metric_connection(2, s, sd, lc, settings);
    const Matrix expected_r = rotate(e.r);
    const Matrix expected_rd = rotate(e.rdot);
    const Matrix expected_f = rotate(e.f);
    close(result.root, expected_r, 3e-13);
    close(result.root_derivative, expected_rd, 3e-13);
    close(result.physical_generator, expected_f, 3e-13);
}

TEST(MetricConnection, RotatingRootFiniteDifference)
{
    const double t = 0.37;
    const auto root_at = [](const double time) {
        const double c = std::cos(time);
        const double s = std::sin(time);
        const double a = 1.1 + 0.2 * time;
        const double b = 2.0 - 0.1 * time;
        return Matrix{a * c * c + b * s * s, (a - b) * s * c,
                      (a - b) * s * c, a * s * s + b * c * c};
    };
    const double c = std::cos(t);
    const double s = std::sin(t);
    const double a = 1.1 + 0.2 * t;
    const double b = 2.0 - 0.1 * t;
    const Matrix rd = {0.2 * c * c - 0.1 * s * s + 2 * (b - a) * s * c,
                       0.3 * s * c + (a - b) * (c * c - s * s),
                       0.3 * s * c + (a - b) * (c * c - s * s),
                       0.2 * s * s - 0.1 * c * c + 2 * (a - b) * s * c};
    const Matrix r = root_at(t);
    const Matrix metric = multiply(r, r);
    const Matrix left = multiply(r, rd);
    const Matrix right = multiply(rd, r);
    const Matrix md = combine(left, right, 1.0);
    const Matrix ir = inverse(r);
    Matrix lc = multiply(ir, rd);
    for (Complex& value : lc)
    {
        value = -value;
    }
    const module_rt::MetricConnectionSettings settings;
    const auto result = module_rt::metric_connection(2, metric, md, lc, settings);
    close(result.root_derivative, rd, 3e-13);
    const double epsilon = 1e-5;
    const double plus_time = t + epsilon;
    const double minus_time = t - epsilon;
    const Matrix plus = root_at(plus_time);
    const Matrix minus = root_at(minus_time);
    Matrix derivative = combine(plus, minus, -1.0);
    for (Complex& value : derivative)
    {
        value /= 2 * epsilon;
    }
    close(result.root_derivative, derivative, 2e-10);
}

TEST(MetricConnection, RejectsInvalidInputs)
{
    const Example e;
    module_rt::MetricConnectionSettings settings;
    EXPECT_THROW(module_rt::metric_connection(0, e.s, e.sdot, e.lc, settings), std::invalid_argument);
    const Matrix wrong_shape(3);
    EXPECT_THROW(module_rt::metric_connection(2, wrong_shape, e.sdot, e.lc, settings), std::invalid_argument);
    Matrix bad = e.s;
    bad[1] += 0.1;
    EXPECT_THROW(module_rt::metric_connection(2, bad, e.sdot, e.lc, settings), std::invalid_argument);
    bad = e.sdot;
    bad[0] += Complex(0.0, 0.1);
    EXPECT_THROW(module_rt::metric_connection(2, e.s, bad, e.lc, settings), std::invalid_argument);
    bad = e.s;
    bad[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::metric_connection(2, bad, e.sdot, e.lc, settings), std::invalid_argument);
    const Matrix singular = {1.0, 0.0, 0.0, 0.0};
    EXPECT_THROW(module_rt::metric_connection(2, singular, e.sdot, e.lc, settings), std::runtime_error);
    settings.eigenvalue_floor = -1.0;
    EXPECT_THROW(module_rt::metric_connection(2, e.s, e.sdot, e.lc, settings), std::invalid_argument);
    settings = module_rt::MetricConnectionSettings();
    settings.residual_tolerance = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::metric_connection(2, e.s, e.sdot, e.lc, settings), std::invalid_argument);
}

TEST(MetricConnection, RejectsIncompatibleConnection)
{
    const Example e;
    const module_rt::MetricConnectionSettings settings;
    Matrix broken = e.lc;
    broken[0] += 0.01;
    EXPECT_THROW(module_rt::metric_connection(2, e.s, e.sdot, broken, settings), std::runtime_error);
    const Matrix zero_derivative(4, Complex(0.0, 0.0));
    EXPECT_THROW(module_rt::metric_connection(2, e.s, zero_derivative, e.lc, settings), std::runtime_error);
}

TEST(MetricConnection, InputsRemainUnchanged)
{
    const Example e;
    const Matrix s = e.s;
    const Matrix sd = e.sdot;
    const Matrix lc = e.lc;
    const module_rt::MetricConnectionSettings settings;
    const auto result = module_rt::metric_connection(2, s, sd, lc, settings);
    EXPECT_EQ(s, e.s);
    EXPECT_EQ(sd, e.sdot);
    EXPECT_EQ(lc, e.lc);
    Matrix broken = e.lc;
    broken[0] += 0.1;
    const Matrix snapshot = broken;
    EXPECT_THROW(module_rt::metric_connection(2, s, sd, broken, settings), std::runtime_error);
    EXPECT_EQ(broken, snapshot);
    EXPECT_EQ(s, e.s);
    EXPECT_EQ(sd, e.sdot);
    EXPECT_LT(result.antihermitian_residual, 1e-13);
}
