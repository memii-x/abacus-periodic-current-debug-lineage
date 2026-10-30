#include "../actual_map_defect_jet.h"
#include "../actual_map_defect_step.h"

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
    Matrix result(4);
    for (int col = 0; col < 2; ++col)
    {
        for (int row = 0; row < 2; ++row)
        {
            for (int i = 0; i < 2; ++i)
            {
                result[row + col * 2] += a[row + i * 2] * b[i + col * 2];
            }
        }
    }
    return result;
}

Matrix scale(Matrix a, const double weight)
{
    for (Complex& value : a)
    {
        value *= weight;
    }
    return a;
}

Matrix add(Matrix a, const Matrix& b, const double weight)
{
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        a[i] += weight * b[i];
    }
    return a;
}

Matrix comm(const Matrix& a, const Matrix& b)
{
    const Matrix ab = multiply(a, b);
    const Matrix ba = multiply(b, a);
    return add(ab, ba, -1.0);
}

Matrix inverse(const Matrix& a)
{
    const Complex det = a[0] * a[3] - a[1] * a[2];
    return {a[3] / det, -a[1] / det, -a[2] / det, a[0] / det};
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

const Matrix identity = {1.0, 0.0, 0.0, 1.0};
const Matrix zero(4);
const Matrix f = {0.0, 0.0, 0.0, Complex(0.0, -1.3)};
const Matrix b = {0.1, Complex(0.15, -0.08), Complex(0.15, 0.08), 0.25};

Matrix root(const double a)
{
    // Exact 2x2 Hermitian exponential, independent of production eigensolve.
    const double trace_half = 0.175;
    const double radius = std::sqrt(0.075 * 0.075 + 0.15 * 0.15 + 0.08 * 0.08);
    const Matrix traceless = add(b, identity, -trace_half);
    const Matrix diagonal = scale(identity, std::cosh(a * radius));
    const double off_weight = std::sinh(a * radius) / radius;
    const Matrix sum = add(diagonal, traceless, off_weight);
    const double factor = std::exp(a * trace_half);
    return scale(sum, factor);
}

module_rt::ActualMapJet moving_jet(const double a)
{
    module_rt::ActualMapJet jet;
    const double inverse_a = -a;
    jet.root_derivatives[0] = root(a);
    jet.inverse_root = root(inverse_a);
    const Matrix br = multiply(b, jet.root_derivatives[0]);
    const Matrix bbr = multiply(b, br);
    const Matrix bbbr = multiply(b, bbr);
    jet.root_derivatives[1] = scale(br, -0.6);
    jet.root_derivatives[2] = scale(bbr, 0.36);
    jet.root_derivatives[3] = scale(bbbr, -0.216);
    jet.physical_derivatives = {{f, zero, zero}};
    const Matrix left = multiply(jet.inverse_root, f);
    const Matrix physical = multiply(left, jet.root_derivatives[0]);
    jet.coefficient_generator = add(physical, b, 0.6);
    jet.stage_quadratic_coefficient = zero;
    return jet;
}

Matrix density(const Matrix& q)
{
    return {q[0] * std::conj(q[0]), q[1] * std::conj(q[0]),
            q[0] * std::conj(q[1]), q[1] * std::conj(q[1])};
}
}

TEST(ActualMapDefectJet, ScalarExponentialMatchesCubic)
{
    const double j = 0.36;
    const Complex fscalar(0.0, -1.7);
    module_rt::ActualMapJet jet;
    jet.root_derivatives = {{{1.4}, {-j * 1.4}, {j * j * 1.4}, {-j * j * j * 1.4}}};
    jet.inverse_root = {1.0 / 1.4};
    jet.physical_derivatives = {{{fscalar}, {0.0}, {0.0}}};
    jet.coefficient_generator = {fscalar + j};
    jet.stage_quadratic_coefficient = {0.0};
    const auto result = module_rt::actual_map_defect_jet(1, jet, 1e-11);
    const Complex total = fscalar + j;
    EXPECT_LT(std::abs(result.defect[0] - total * total * total / 12.0), 2e-13);
    const Complex exact_cubic = fscalar * fscalar * fscalar / 6.0;
    EXPECT_LT(std::abs(result.raw_cubic_coefficient[0] - result.defect[0] - exact_cubic), 2e-13);
    EXPECT_GT(std::abs(result.defect[0].real()), 0.01); // non-anti-Hermitian K retained
}

TEST(ActualMapDefectJet, NoncommutingMovingFrameMatchesBCH)
{
    const auto jet = moving_jet(-0.2);
    const auto result = module_rt::actual_map_defect_jet(2, jet, 1e-11);
    const Matrix j = scale(b, 0.6);
    const Matrix total = add(f, j, 1.0);
    const Matrix square = multiply(total, total);
    const Matrix cubic = multiply(square, total);
    Matrix reference = scale(cubic, 1.0 / 12);
    const Matrix jf = comm(j, f);
    const Matrix fjf = comm(f, jf);
    const Matrix jjf = comm(j, jf);
    reference = add(reference, fjf, 1.0 / 12);
    reference = add(reference, jjf, 1.0 / 24);
    EXPECT_LT(distance(result.defect, reference), 3e-13);
    EXPECT_LT(result.first_residual, 2e-13);
    EXPECT_LT(result.second_residual, 2e-13);
}

TEST(ActualMapDefectJet, NoncommutingTimeIdentityFrame)
{
    const Matrix g = {0.0, -0.35, 0.35, 0.0};
    const Matrix fdot = comm(g, f);
    const Matrix fddot = comm(g, fdot);
    module_rt::ActualMapJet jet;
    jet.root_derivatives = {{identity, zero, zero, zero}};
    jet.inverse_root = identity;
    jet.physical_derivatives = {{f, fdot, fddot}};
    jet.coefficient_generator = f;
    jet.stage_quadratic_coefficient = scale(fddot, 0.125);
    const auto result = module_rt::actual_map_defect_jet(2, jet, 1e-11);
    const Matrix square = multiply(f, f);
    const Matrix cubic = multiply(square, f);
    Matrix reference = scale(cubic, 1.0 / 12);
    reference = add(reference, fddot, 1.0 / 12);
    const Matrix commutator = comm(f, fdot);
    reference = add(reference, commutator, 1.0 / 12);
    EXPECT_LT(distance(result.defect, reference), 2e-13);
}

TEST(ActualMapDefectJet, GeneralRootJetLocalLimit)
{
    module_rt::ActualMapJet jet;
    jet.root_derivatives = {{
        {1.6, Complex(0.1, -0.04), Complex(0.1, 0.04), 1.1},
        {0.1, Complex(0.2, -0.06), Complex(0.2, 0.06), -0.12},
        {0.04, Complex(0.02, -0.08), Complex(0.02, 0.08), 0.06},
        {-0.03, Complex(0.01, 0.02), Complex(0.01, -0.02), 0.05}}};
    jet.inverse_root = inverse(jet.root_derivatives[0]);
    const Matrix physical = {Complex(0.0, -0.4), Complex(-0.3, 0.2), Complex(0.3, 0.2), Complex(0.0, -1.3)};
    jet.physical_derivatives = {{physical, zero, zero}};
    const Matrix left = multiply(jet.inverse_root, physical);
    const Matrix base = multiply(left, jet.root_derivatives[0]);
    const Matrix connection = multiply(jet.inverse_root, jet.root_derivatives[1]);
    jet.coefficient_generator = add(base, connection, -1.0);
    jet.stage_quadratic_coefficient = {Complex(0.02, 0.01), -0.03, Complex(0.01, 0.02), -0.04};
    const auto result = module_rt::actual_map_defect_jet(2, jet, 1e-11);
    const Matrix f2 = multiply(physical, physical);
    double previous = 1.0;
    for (const double h : {0.1, 0.05, 0.025, 0.0125})
    {
        Matrix plus = jet.root_derivatives[0];
        Matrix minus = jet.root_derivatives[0];
        const double powers[] = {1.0, h / 2, h * h / 8, h * h * h / 48};
        for (int i = 1; i < 4; ++i)
        {
            plus = add(plus, jet.root_derivatives[i], powers[i]);
            const double signed_power = i % 2 == 0 ? powers[i] : -powers[i];
            minus = add(minus, jet.root_derivatives[i], signed_power);
        }
        const Matrix linear = scale(jet.coefficient_generator, h);
        const double h3 = h * h * h;
        const Matrix exponent = add(linear, jet.stage_quadratic_coefficient, h3);
        const Matrix lhs = add(identity, exponent, -0.5);
        const Matrix rhs = add(identity, exponent, 0.5);
        const Matrix ilhs = inverse(lhs);
        const Matrix cn = multiply(ilhs, rhs);
        const Matrix left_map = multiply(plus, cn);
        const Matrix imin = inverse(minus);
        Matrix measured = multiply(left_map, imin);
        measured = add(measured, identity, -1.0);
        measured = add(measured, physical, -h);
        measured = add(measured, f2, -0.5 * h * h);
        const double inverse_h3 = 1 / h3;
        measured = scale(measured, inverse_h3);
        const double error = distance(measured, result.raw_cubic_coefficient);
        EXPECT_LT(error, previous);
        previous = error;
    }
    EXPECT_LT(previous, 0.01);
}

TEST(ActualMapDefectJet, ExtractedDefectFeedsActualAdapter)
{
    const Matrix initial = {std::cos(0.4), std::polar(std::sin(0.4), 0.3)};
    Matrix exact(initial);
    exact[1] *= std::exp(Complex(0.0, -1.3));
    const Matrix exact_p = density(exact);
    module_rt::ActualMapDefectSettings settings;
    settings.solver = module_rt::ActualMapDefectSolver::LowRank;
    double previous = 0.0;
    for (const int steps : {8, 16, 32, 64})
    {
        const double h = 1.0 / steps;
        Matrix q(initial);
        for (int step = 0; step < steps; ++step)
        {
            const double al = -0.1 - 0.6 * step * h;
            const double ar = al - 0.6 * h;
            const double astage = (al + ar) / 2;
            const auto jet = moving_jet(astage);
            const auto extracted = module_rt::actual_map_defect_jet(2, jet, 1e-11);
            const double ial = -al;
            const double iar = -ar;
            module_rt::ActualMapFrames frames;
            frames.left_root = root(al);
            frames.left_inverse_root = root(ial);
            frames.right_root = root(ar);
            frames.right_inverse_root = root(iar);
            frames.stage_root = jet.root_derivatives[0];
            frames.stage_inverse_root = jet.inverse_root;
            const auto result = module_rt::actual_map_defect_step(2, 1, q, jet.coefficient_generator,
                extracted.defect, frames, h, settings);
            q = result.endpoint;
            EXPECT_LT(result.max_cn_backward_error, 2e-13);
        }
        const Matrix p = density(q);
        const double error = distance(p, exact_p);
        if (previous > 0)
        {
            const double order = std::log(previous / error) / std::log(2.0);
            EXPECT_NEAR(order, 4.0, 0.2);
        }
        previous = error;
    }
}

TEST(ActualMapDefectJet, RejectsInvalidAndInconsistentJets)
{
    const auto jet = moving_jet(-0.2);
    EXPECT_THROW(module_rt::actual_map_defect_jet(0, jet, 1e-11), std::runtime_error);
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, jet, 0.0), std::runtime_error);
    auto bad = jet;
    bad.root_derivatives[1][0] += Complex(0.0, 0.1);
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    bad = jet;
    bad.inverse_root[0] += 0.1;
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    bad = jet;
    bad.coefficient_generator[0] += 0.1;
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    bad = jet;
    bad.physical_derivatives[1][0] = 0.1;
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    bad = jet;
    bad.stage_quadratic_coefficient[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    bad = jet;
    bad.root_derivatives[2].resize(3);
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, bad, 1e-11), std::runtime_error);
    EXPECT_EQ(jet.root_derivatives, moving_jet(-0.2).root_derivatives);
}
