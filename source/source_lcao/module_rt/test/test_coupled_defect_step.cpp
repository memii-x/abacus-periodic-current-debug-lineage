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

TEST(CoupledDefectStep, LowRankMatchesDenseComplexSystem)
{
    const Matrix diagonal = diagonal_generator({0.0, 0.4, 1.1, 2.0});
    const Matrix diagonal_k = diagonal_defect(diagonal, 4);
    const Matrix seed = initial_pair();
    Matrix unitary(16);
    for (int col = 0; col < 4; ++col)
    {
        for (int row = 0; row < 4; ++row)
        {
            const double angle = 2.0 * std::acos(-1.0) * row * col / 4.0;
            unitary[row + col * 4] = std::polar(0.5, angle);
        }
    }
    Matrix l(16);
    Matrix k(16);
    Matrix c(8);
    for (int col = 0; col < 4; ++col)
    {
        for (int row = 0; row < 4; ++row)
        {
            for (int mode = 0; mode < 4; ++mode)
            {
                const Complex outer = unitary[row + mode * 4] * std::conj(unitary[col + mode * 4]);
                l[row + col * 4] += outer * diagonal[mode + mode * 4];
                k[row + col * 4] += outer * diagonal_k[mode + mode * 4];
            }
        }
    }
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 4; ++row)
        {
            for (int mode = 0; mode < 4; ++mode)
            {
                c[row + band * 4] += unitary[row + mode * 4] * seed[mode + band * 4];
            }
        }
    }
    const module_rt::CoupledDefectSettings dense;
    module_rt::CoupledDefectSettings low;
    low.solver = module_rt::CoupledDefectSolver::LowRank;
    for (const double h : {0.05, 0.25, 1.0})
    {
        const auto first = module_rt::coupled_defect_step(4, 2, c, l, k, h, dense);
        const auto second = module_rt::coupled_defect_step(4, 2, c, l, k, h, low);
        EXPECT_LT(distance(first.endpoint, second.endpoint), 2.0e-12);
        EXPECT_EQ(second.full_factorizations, 1);
        EXPECT_GE(second.small_factorizations, second.iterations + 1);
        EXPECT_GE(first.full_factorizations, first.iterations + 2);
        EXPECT_LT(second.endpoint_gram_error, 1.0e-12);
    }
    low.max_iterations = 1;
    const Matrix before(c);
    EXPECT_THROW(module_rt::coupled_defect_step(4, 2, c, l, k, 0.5, low), std::runtime_error);
    EXPECT_EQ(c, before);
}

TEST(CoupledDefectStep, LowRankTimeDependentEndpointCurvature)
{
    const std::vector<double> energies = {0.0, 0.4, 1.1, 2.0};
    const Matrix base = diagonal_generator(energies);
    const Matrix left = initial_pair();
    Matrix exact(left);
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 4; ++row)
        {
            exact[row + band * 4] *= std::exp(Complex(0.0, -1.1 * energies[row]));
        }
    }
    const Matrix target = density(exact, 4, 2);
    module_rt::CoupledDefectSettings settings;
    settings.solver = module_rt::CoupledDefectSolver::LowRank;
    double previous = 0.0;
    for (const int steps : {8, 16, 32, 64})
    {
        Matrix c(left);
        const double h = 1.0 / steps;
        for (int step = 0; step < steps; ++step)
        {
            const double t0 = step * h;
            const double t1 = (step + 1) * h;
            const double coefficient = 1.0 + 0.15 * (t0 * t0 + t1 * t1);
            Matrix l(base);
            for (Complex& value : l)
            {
                value *= coefficient;
            }
            Matrix k = diagonal_defect(l, 4);
            for (std::size_t i = 0; i < k.size(); ++i)
            {
                k[i] += 0.6 * base[i] / 12.0;
            }
            const auto result = module_rt::coupled_defect_step(4, 2, c, l, k, h, settings);
            EXPECT_EQ(result.full_factorizations, 1);
            c = result.endpoint;
        }
        const Matrix actual = density(c, 4, 2);
        const double error = distance(actual, target);
        if (previous > 0.0)
        {
            const double order = std::log(previous / error) / std::log(2.0);
            EXPECT_GT(order, 3.8);
            EXPECT_LT(order, 4.2);
        }
        previous = error;
    }
}

TEST(CoupledDefectStep, LowRankThinOccupiedSpaceAndReversal)
{
    const int n = 16;
    std::vector<double> energies(n);
    Matrix c(n);
    const double amplitude = 1.0 / std::sqrt(static_cast<double>(n));
    for (int i = 0; i < n; ++i)
    {
        energies[i] = 2.0 * i / (n - 1.0);
        const double angle = 0.37 * i;
        c[i] = std::polar(amplitude, angle);
    }
    const Matrix l = diagonal_generator(energies);
    const Matrix k = diagonal_defect(l, n);
    const module_rt::CoupledDefectSettings dense;
    module_rt::CoupledDefectSettings low;
    low.solver = module_rt::CoupledDefectSolver::LowRank;
    const auto reference = module_rt::coupled_defect_step(n, 1, c, l, k, 0.5, dense);
    const auto forward = module_rt::coupled_defect_step(n, 1, c, l, k, 0.5, low);
    EXPECT_LT(distance(reference.endpoint, forward.endpoint), 2.0e-12);
    EXPECT_EQ(forward.full_factorizations, 1);
    const auto backward = module_rt::coupled_defect_step(n, 1, forward.endpoint, l, k, -0.5, low);
    EXPECT_LT(distance(backward.endpoint, c), 2.0e-12);
    EXPECT_EQ(backward.full_factorizations, 1);
    EXPECT_LT(forward.endpoint_gram_error, 1.0e-12);
}

TEST(CoupledDefectStep, LowRankMovingFrameEndpointTransport)
{
    const std::vector<double> energies = {0.0, 0.4, 1.1, 2.0};
    const std::vector<double> rates = {-0.4, -0.1, 0.2, 0.5};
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
    const Matrix target = density(exact, 4, 2);
    module_rt::CoupledDefectSettings settings;
    settings.solver = module_rt::CoupledDefectSolver::LowRank;
    double previous = 0.0;
    for (const int steps : {8, 16, 32, 64})
    {
        Matrix c(left);
        const double h = 1.0 / steps;
        for (int step = 0; step < steps; ++step)
        {
            Matrix q(c);
            const double t0 = step * h;
            const double t1 = (step + 1) * h;
            for (int band = 0; band < 2; ++band)
            {
                for (int row = 0; row < 4; ++row)
                {
                    q[row + band * 4] *= std::exp(rates[row] * t0);
                }
            }
            const auto result = module_rt::coupled_defect_step(4, 2, q, l, k, h, settings);
            c = result.endpoint;
            for (int band = 0; band < 2; ++band)
            {
                for (int row = 0; row < 4; ++row)
                {
                    c[row + band * 4] *= std::exp(-rates[row] * t1);
                }
            }
            for (int b0 = 0; b0 < 2; ++b0)
            {
                for (int b1 = 0; b1 < 2; ++b1)
                {
                    Complex gram(0.0, 0.0);
                    for (int row = 0; row < 4; ++row)
                    {
                        gram += std::conj(c[row + b0 * 4]) * c[row + b1 * 4]
                                * std::exp(2.0 * rates[row] * t1);
                    }
                    const double reference = b0 == b1 ? 1.0 : 0.0;
                    EXPECT_LT(std::abs(gram - reference), 2.0e-12);
                }
            }
        }
        for (int band = 0; band < 2; ++band)
        {
            for (int row = 0; row < 4; ++row)
            {
                c[row + band * 4] *= std::exp(rates[row]);
            }
        }
        const Matrix actual = density(c, 4, 2);
        const double error = distance(actual, target);
        if (previous > 0.0)
        {
            const double order = std::log(previous / error) / std::log(2.0);
            EXPECT_GT(order, 3.85);
            EXPECT_LT(order, 4.15);
        }
        previous = error;
    }
}

namespace
{
Matrix product2(const Matrix& a, const Matrix& b)
{
    Matrix result(4);
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            for (int inner = 0; inner < 2; ++inner)
            {
                result[row + col * 2] += a[row + inner * 2] * b[inner + col * 2];
            }
        }
    }
    return result;
}

Matrix commutator2(const Matrix& a, const Matrix& b)
{
    Matrix result = product2(a, b);
    const Matrix second = product2(b, a);
    for (int i = 0; i < 4; ++i)
    {
        result[i] -= second[i];
    }
    return result;
}

Matrix rotating_generator2(const Matrix& base, const double time)
{
    const double angle = 0.35 * time;
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    const Matrix rotation = {cosine, sine, -sine, cosine};
    const Matrix inverse = {cosine, -sine, sine, cosine};
    const Matrix intermediate = product2(rotation, base);
    return product2(intermediate, inverse);
}

Matrix exact_rotating_map2(const Matrix& base, const Matrix& g)
{
    Matrix a(base);
    for (int i = 0; i < 4; ++i)
    {
        a[i] -= g[i];
    }
    const Complex trace_half = (a[0] + a[3]) / 2.0;
    a[0] -= trace_half;
    a[3] -= trace_half;
    const Complex discriminant = std::sqrt(a[0] * a[0] + a[1] * a[2]);
    const Complex factor = std::exp(trace_half);
    const Complex scale = std::sinh(discriminant) / discriminant;
    Matrix exponential(4);
    for (int i = 0; i < 4; ++i)
    {
        exponential[i] = factor * scale * a[i];
    }
    exponential[0] += factor * std::cosh(discriminant);
    exponential[3] += factor * std::cosh(discriminant);
    const double cosine = std::cos(0.35);
    const double sine = std::sin(0.35);
    const Matrix rotation = {cosine, sine, -sine, cosine};
    return product2(rotation, exponential);
}
}

TEST(CoupledDefectStep, LowRankNoncommutingEndpointAverage)
{
    const Matrix base = diagonal_generator({0.0, 1.5});
    const Matrix g = {0.0, 0.35, -0.35, 0.0};
    const Matrix c0 = {std::cos(0.3), Complex(0.0, std::sin(0.3))};
    const Matrix map = exact_rotating_map2(base, g);
    Matrix exact(2);
    for (int row = 0; row < 2; ++row)
    {
        exact[row] = map[row] * c0[0] + map[row + 2] * c0[1];
    }
    const Matrix target = density(exact, 2, 1);
    module_rt::CoupledDefectSettings settings;
    settings.solver = module_rt::CoupledDefectSolver::LowRank;
    for (const bool complete : {false, true})
    {
        double previous = 0.0;
        for (const int steps : {8, 16, 32, 64})
        {
            Matrix c(c0);
            const double h = 1.0 / steps;
            for (int step = 0; step < steps; ++step)
            {
                const double t0 = step * h;
                const double t1 = (step + 1) * h;
                const double tm = (step + 0.5) * h;
                const Matrix left = rotating_generator2(base, t0);
                const Matrix right = rotating_generator2(base, t1);
                const Matrix mid = rotating_generator2(base, tm);
                const Matrix first = commutator2(g, mid);
                const Matrix second = commutator2(g, first);
                const Matrix noncommuting = commutator2(mid, first);
                Matrix l(4);
                for (int i = 0; i < 4; ++i)
                {
                    l[i] = 0.5 * (left[i] + right[i]);
                }
                const Matrix square = product2(l, l);
                Matrix k = product2(square, l);
                for (int i = 0; i < 4; ++i)
                {
                    k[i] = (k[i] + second[i]) / 12.0;
                    if (complete)
                    {
                        k[i] += noncommuting[i] / 12.0;
                    }
                }
                const auto result = module_rt::coupled_defect_step(2, 1, c, l, k, h, settings);
                c = result.endpoint;
                EXPECT_LT(result.endpoint_gram_error, 1.0e-12);
            }
            const Matrix actual = density(c, 2, 1);
            const double error = distance(actual, target);
            if (previous > 0.0)
            {
                const double order = std::log(previous / error) / std::log(2.0);
                const double expected = complete ? 4.0 : 2.0;
                EXPECT_GT(order, expected - 0.15);
                EXPECT_LT(order, expected + 0.15);
            }
            previous = error;
        }
    }
}
