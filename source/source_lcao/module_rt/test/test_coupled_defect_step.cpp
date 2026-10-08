#include "../coupled_defect_step.h"
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

Matrix diagonal_generator(const std::vector<double>& energies)
{
    const int n = energies.size();
    Matrix result(static_cast<std::size_t>(n) * n);
    for (int i = 0; i < n; ++i)
    {
        result[i + i * n] = Complex(0.0, -energies[i]);
    }
    return result;
}

Matrix diagonal_defect(const Matrix& generator, const int n)
{
    Matrix result(generator.size());
    for (int i = 0; i < n; ++i)
    {
        const Complex value = generator[i + i * n];
        result[i + i * n] = value * value * value / 12.0;
    }
    return result;
}

Matrix initial_pair()
{
    Matrix result(8);
    result[0] = std::cos(0.3);
    result[2] = Complex(0.0, std::sin(0.3));
    result[5] = std::cos(0.5);
    result[7] = std::sin(0.5);
    return result;
}

Matrix density(const Matrix& c, const int n, const int m)
{
    Matrix result(static_cast<std::size_t>(n) * n);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            for (int band = 0; band < m; ++band)
            {
                result[row + col * n] += c[row + band * n] * std::conj(c[col + band * n]);
            }
        }
    }
    return result;
}

double distance(const Matrix& a, const Matrix& b)
{
    double square = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        square += std::norm(a[i] - b[i]);
    }
    return std::sqrt(square);
}
}

TEST(CoupledDefectStep, TwoLevelPerturbationHasUnitGain)
{
    const Matrix l = diagonal_generator({0.0, 1.0});
    const Matrix k = diagonal_defect(l, 2);
    const double eta = 1.0e-6;
    const double normalization = std::sqrt(1 + eta * eta);
    const Matrix c = {Complex(1.0 / normalization, 0.0), std::polar(eta / normalization, 0.37)};
    const module_rt::CoupledDefectSettings settings;
    for (const double h : {0.5, 1.0, 2.0})
    {
        const auto result = module_rt::coupled_defect_step(2, 1, c, l, k, h, settings);
        const Complex gain = (result.endpoint[1] / result.endpoint[0]) / (c[1] / c[0]);
        const double phase_argument = (h + h * h * h / 12.0) / 2;
        const Complex reference = Complex(1.0, -phase_argument) / Complex(1.0, phase_argument);
        EXPECT_NEAR(std::abs(gain - reference), 0.0, 1.0e-7);
        EXPECT_NEAR(std::abs(gain), 1.0, 1.0e-7);
        EXPECT_LT(result.endpoint_gram_error, 1.0e-12);
    }
}

TEST(CoupledDefectStep, MultiOccupiedDensityHasFourthOrder)
{
    const std::vector<double> energies = {0.0, 0.4, 1.1, 2.0};
    const Matrix l = diagonal_generator(energies);
    const Matrix k = diagonal_defect(l, 4);
    const Matrix left = initial_pair();
    Matrix exact(left);
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 4; ++row)
        {
            exact[row + band * 4] *= std::exp(Complex(0.0, -energies[row]));
        }
    }
    const Matrix exact_density = density(exact, 4, 2);
    const module_rt::CoupledDefectSettings settings;
    double previous = 0.0;
    for (const int steps : {8, 16, 32, 64})
    {
        Matrix c(left);
        const double h = 1.0 / steps;
        for (int step = 0; step < steps; ++step)
        {
            const auto result = module_rt::coupled_defect_step(4, 2, c, l, k, h, settings);
            c = result.endpoint;
            EXPECT_LT(result.endpoint_gram_error, 1.0e-12);
        }
        const Matrix observed = density(c, 4, 2);
        const double error = distance(observed, exact_density);
        if (previous > 0.0)
        {
            const double order = std::log(previous / error) / std::log(2.0);
            EXPECT_GT(order, 3.85);
            EXPECT_LT(order, 4.15);
        }
        previous = error;
    }
}

TEST(CoupledDefectStep, OccupiedBasisRotationIsCovariant)
{
    const Matrix l = diagonal_generator({0.0, 0.4, 1.1, 2.0});
    const Matrix k = diagonal_defect(l, 4);
    const Matrix c = initial_pair();
    Matrix rotated(c.size());
    const double scale = 1.0 / std::sqrt(2.0);
    for (int i = 0; i < 4; ++i)
    {
        rotated[i] = scale * (c[i] + Complex(0.0, 1.0) * c[i + 4]);
        rotated[i + 4] = scale * (Complex(0.0, 1.0) * c[i] + c[i + 4]);
    }
    const module_rt::CoupledDefectSettings settings;
    const auto first = module_rt::coupled_defect_step(4, 2, c, l, k, 0.25, settings);
    const auto second = module_rt::coupled_defect_step(4, 2, rotated, l, k, 0.25, settings);
    const Matrix p1 = density(first.endpoint, 4, 2);
    const Matrix p2 = density(second.endpoint, 4, 2);
    EXPECT_LT(distance(p1, p2), 1.0e-12);
}

TEST(CoupledDefectStep, ReversalClosesWithoutHistoryAccumulation)
{
    const Matrix l = diagonal_generator({0.0, 0.4, 1.1, 2.0});
    const Matrix k = diagonal_defect(l, 4);
    const Matrix c = initial_pair();
    const module_rt::CoupledDefectSettings settings;
    const auto forward = module_rt::coupled_defect_step(4, 2, c, l, k, 0.25, settings);
    const auto backward = module_rt::coupled_defect_step(4, 2, forward.endpoint, l, k, -0.25, settings);
    EXPECT_LT(distance(backward.endpoint, c), 1.0e-12);
}

TEST(CoupledDefectStep, RejectedClosureDoesNotMutateInput)
{
    const Matrix l = diagonal_generator({0.0, 0.4, 1.1, 2.0});
    const Matrix k = diagonal_defect(l, 4);
    const Matrix c = initial_pair();
    const Matrix before(c);
    module_rt::CoupledDefectSettings settings;
    settings.max_iterations = 1;
    EXPECT_THROW(module_rt::coupled_defect_step(4, 2, c, l, k, 0.5, settings), std::runtime_error);
    EXPECT_EQ(c, before);
}

TEST(CoupledDefectStep, RejectsInvalidContracts)
{
    Matrix l = diagonal_generator({0.0, 1.0});
    const Matrix k = diagonal_defect(l, 2);
    Matrix c = {Complex(1.0, 0.0), Complex(0.0, 0.0)};
    module_rt::CoupledDefectSettings settings;
    EXPECT_THROW(module_rt::coupled_defect_step(0, 1, c, l, k, 0.1, settings), std::runtime_error);
    EXPECT_THROW(module_rt::coupled_defect_step(2, 1, c, l, k, 0.0, settings), std::runtime_error);
    settings.gram_floor = 2.0;
    EXPECT_THROW(module_rt::coupled_defect_step(2, 1, c, l, k, 0.1, settings), std::runtime_error);
    settings.gram_floor = 1.0e-12;
    c[0] = 2.0;
    EXPECT_THROW(module_rt::coupled_defect_step(2, 1, c, l, k, 0.1, settings), std::runtime_error);
    c[0] = 1.0;
    l[0] = 1.0;
    EXPECT_THROW(module_rt::coupled_defect_step(2, 1, c, l, k, 0.1, settings), std::runtime_error);
    l[0] = Complex(0.0, std::numeric_limits<double>::quiet_NaN());
    EXPECT_THROW(module_rt::coupled_defect_step(2, 1, c, l, k, 0.1, settings), std::runtime_error);
}
