#include "../pt_affine_action_jet.h"

#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

Matrix multiply(const int rows, const int cols, const int inner, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(rows) * cols);
    for (int j = 0; j < cols; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            for (int k = 0; k < inner; ++k) { out[i + rows * j] += a[i + rows * k] * b[k + inner * j]; }
        }
    }
    return out;
}

Matrix cross(const int n, const int m, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(m) * m);
    for (int j = 0; j < m; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            for (int k = 0; k < n; ++k) { out[i + m * j] += std::conj(a[k + n * i]) * b[k + n * j]; }
        }
    }
    return out;
}

Matrix sum(const Matrix& a, const Matrix& b, const double weight)
{
    Matrix out(a);
    for (std::size_t i = 0; i < out.size(); ++i) { out[i] += weight * b[i]; }
    return out;
}

Matrix times(const Matrix& a, const Complex weight)
{
    Matrix out(a);
    for (Complex& value : out) { value *= weight; }
    return out;
}

double length(const Matrix& a)
{
    double out = 0.0;
    for (const Complex value : a) { out = std::hypot(out, std::abs(value)); }
    return out;
}

double error(const Matrix& a, const Matrix& b)
{
    return length(sum(a, b, -1.0));
}

Matrix q_fixture()
{
    return {Complex(.6,.1), Complex(.1,.2), Complex(-.2,.1),
            Complex(.2,-.1), Complex(1.1,.05), Complex(.3,.2)};
}

Matrix v_fixture()
{
    return {Complex(.13,-.07), Complex(-.12,.11), Complex(.08,.05),
            Complex(-.04,.09), Complex(.06,-.13), Complex(.1,.07)};
}

Matrix generator(const double shift)
{
    Matrix f(9);
    f[0] = Complex(0, .3 + shift);
    f[4] = Complex(0, -.2 + .4 * shift);
    f[8] = Complex(0, .7 - .2 * shift);
    f[1] = Complex(.2 + .3 * shift, .11);
    f[3] = -std::conj(f[1]);
    f[2] = Complex(-.13, .08 + .2 * shift);
    f[6] = -std::conj(f[2]);
    f[5] = Complex(.17 - .1 * shift, -.09);
    f[7] = -std::conj(f[5]);
    return f;
}

struct Actions
{
    Matrix a0;
    Matrix a1;
    Matrix a2;
};

Actions actions(const Matrix& q, const Matrix& v, const Matrix& f0, const Matrix& f1, const Matrix& f2)
{
    Actions out;
    out.a0 = multiply(3, 2, 3, f0, q);
    const Matrix f0v = multiply(3, 2, 3, f0, v);
    const Matrix f1q = multiply(3, 2, 3, f1, q);
    out.a1 = sum(f1q, f0v, 1.0);
    const Matrix f2q = multiply(3, 2, 3, f2, q);
    const Matrix f1v = multiply(3, 2, 3, f1, v);
    out.a2 = sum(f2q, f1v, 2.0);
    return out;
}

Matrix inverse2(const Matrix& g)
{
    const Complex determinant = g[0] * g[3] - g[1] * g[2];
    Matrix inverse{g[3], -g[1], -g[2], g[0]};
    for (Complex& value : inverse) { value /= determinant; }
    return inverse;
}

// Independent 2x2 adjugate projector oracle. No production Cholesky, solve
// recurrence or derivative formulas are used for this finite-difference value.
Matrix oracle(const Matrix& q, const Matrix& f)
{
    const Matrix g = cross(3, 2, q, q);
    const Matrix inverse = inverse2(g);
    const Matrix a = multiply(3, 2, 3, f, q);
    const Matrix moment = cross(3, 2, q, a);
    const Matrix k = multiply(2, 2, 2, inverse, moment);
    const Matrix qk = multiply(3, 2, 2, q, k);
    return sum(a, qk, -1.0);
}

Matrix polynomial(const Matrix& f0, const Matrix& f1, const Matrix& f2, const double s)
{
    Matrix out = sum(f0, f1, s);
    return sum(out, f2, s * s / 2.0);
}

void report_ok(const module_rt::PtAffineActionJet& result, const int order)
{
    EXPECT_EQ(result.report.order, order);
    EXPECT_EQ(result.report.gram_factorizations, 1);
    EXPECT_EQ(result.report.small_solves, order + 1);
    EXPECT_GT(result.report.gram_rcond, 1e-3);
    for (int j = 0; j <= order; ++j)
    {
        EXPECT_LT(result.report.action_scaled[j], 2e-14);
        EXPECT_LT(result.report.solve_scaled[j], 2e-14);
        EXPECT_LT(result.report.horizontal_scaled[j], 2e-14);
    }
}

double trace_real(const Matrix& m)
{
    return m[0].real() + m[3].real();
}

struct Nonlinear
{
    Matrix h0;
    Matrix observable;
    Matrix drive;
    Nonlinear()
    {
        h0 = times(generator(.1), Complex(0, 1));
        observable = times(generator(-.6), Complex(0, 1));
        drive = times(generator(.9), Complex(0, 1));
    }
    Matrix physical(const double t, const Matrix& q) const
    {
        const Matrix mq = multiply(3, 2, 3, observable, q);
        const double x = trace_real(cross(3, 2, q, mq));
        const double coefficient = (.1 + .07 * t) * x + .4 * x * x;
        const double field = .12 * t * t + .04 * t * t * t;
        const Matrix mean_field = sum(h0, observable, coefficient);
        const Matrix h = sum(mean_field, drive, field);
        return times(h, Complex(0, -1));
    }
    Actions affine(const double t, const Matrix& q, const double dt, const Matrix& v) const
    {
        const Matrix mq = multiply(3, 2, 3, observable, q);
        const Matrix mv = multiply(3, 2, 3, observable, v);
        const double x0 = trace_real(cross(3, 2, q, mq));
        const double x1 = 2.0 * trace_real(cross(3, 2, v, mq));
        const double x2 = 2.0 * trace_real(cross(3, 2, v, mv));
        const double c1 = (.1 + .07 * t + .8 * x0) * x1 + .07 * dt * x0;
        const double c2 = (.1 + .07 * t + .8 * x0) * x2 + .8 * x1 * x1 + .14 * dt * x1;
        const double e1 = (.24 * t + .12 * t * t) * dt;
        const double e2 = (.24 + .24 * t) * dt * dt;
        const Matrix d1 = sum(times(observable, c1), drive, e1);
        const Matrix d2 = sum(times(observable, c2), drive, e2);
        const Matrix f1 = times(d1, Complex(0, -1));
        const Matrix f2 = times(d2, Complex(0, -1));
        const Matrix f0 = physical(t, q);
        return actions(q, v, f0, f1, f2);
    }
};
}

TEST(PtAffineActionJet, DenseNoncommutingAffineDerivativesMatchIndependentProjector)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Matrix f0 = generator(.2);
    const Matrix f1 = generator(-.5);
    const Matrix f2 = generator(.8);
    const Actions a = actions(q, v, f0, f1, f2);
    module_rt::PtAffineActionSettings settings;
    const auto jet = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings);
    report_ok(jet, 2);
    const Matrix value = oracle(q, f0);
    EXPECT_LT(error(jet.value, value), 3e-15);
    std::array<double, 4> first_error;
    std::array<double, 4> second_error;
    for (int i = 0; i < 4; ++i)
    {
        const double epsilon = .02 / std::pow(2.0, i);
        const Matrix qp = sum(q, v, epsilon);
        const Matrix qm = sum(q, v, -epsilon);
        const Matrix fp = polynomial(f0, f1, f2, epsilon);
        const Matrix fm = polynomial(f0, f1, f2, -epsilon);
        const Matrix plus = oracle(qp, fp);
        const Matrix minus = oracle(qm, fm);
        const Matrix first = times(sum(plus, minus, -1.0), 1.0 / (2.0 * epsilon));
        Matrix second = sum(plus, value, -2.0);
        second = times(sum(second, minus, 1.0), 1.0 / (epsilon * epsilon));
        first_error[i] = error(first, jet.first);
        second_error[i] = error(second, jet.second);
        std::cout << "PT_AFFINE_FD epsilon=" << epsilon << " first=" << first_error[i]
                  << " second=" << second_error[i] << '\n';
        if (i > 0)
        {
            EXPECT_GT(first_error[i - 1] / first_error[i], 3.8);
            EXPECT_LT(first_error[i - 1] / first_error[i], 4.2);
            EXPECT_GT(second_error[i - 1] / second_error[i], 3.7);
            EXPECT_LT(second_error[i - 1] / second_error[i], 4.3);
        }
    }
    EXPECT_LT(first_error.back(), 2e-6);
    EXPECT_LT(second_error.back(), 3e-6);
}

TEST(PtAffineActionJet, SeparateEntryOrdersHaveOwnedOutputsAndNoUnrequestedDerivatives)
{
    Matrix q = q_fixture();
    Matrix v = v_fixture();
    const Matrix f0 = generator(.2);
    const Matrix f1 = generator(-.5);
    const Matrix f2 = generator(.8);
    Actions a = actions(q, v, f0, f1, f2);
    const Matrix q_before(q);
    const Matrix v_before(v);
    const Actions before(a);
    module_rt::PtAffineActionSettings settings;
    const auto rhs = module_rt::pt_affine_rhs(3, 2, q, a.a0, settings);
    const auto first = module_rt::pt_affine_first(3, 2, q, v, a.a0, a.a1, settings);
    const auto second = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings);
    report_ok(rhs, 0);
    report_ok(first, 1);
    report_ok(second, 2);
    EXPECT_TRUE(rhs.first.empty());
    EXPECT_TRUE(rhs.second.empty());
    EXPECT_TRUE(first.second.empty());
    EXPECT_EQ(rhs.value, first.value);
    EXPECT_EQ(first.value, second.value);
    EXPECT_EQ(first.first, second.first);
    EXPECT_EQ(q, q_before);
    EXPECT_EQ(v, v_before);
    EXPECT_EQ(a.a0, before.a0);
    EXPECT_EQ(a.a1, before.a1);
    EXPECT_EQ(a.a2, before.a2);
    q.clear();
    v.clear();
    a = Actions();
    EXPECT_FALSE(second.value.empty());
    EXPECT_GT(length(second.first), .01);
    EXPECT_GT(length(second.second), .01);
}

TEST(PtAffineActionJet, MixedTimeDensityChainBuildsAJaAndNonhorizontalGramTangentD)
{
    const Nonlinear model;
    const double t = .7;
    const Matrix q = q_fixture();
    const Matrix f0 = model.physical(t, q);
    const Matrix a0 = multiply(3, 2, 3, f0, q);
    module_rt::PtAffineActionSettings settings;
    const auto rhs = module_rt::pt_affine_rhs(3, 2, q, a0, settings);
    const Actions along = model.affine(t, q, 1.0, rhs.value);
    const auto total = module_rt::pt_affine_second(3, 2, q, rhs.value,
        along.a0, along.a1, along.a2, settings);
    const Actions along_a = model.affine(t, q, 0.0, total.first);
    const auto ja = module_rt::pt_affine_first(3, 2, q, total.first, along_a.a0, along_a.a1, settings);
    const Matrix d = sum(times(ja.first, 1.0 / 12.0), total.second, -1.0 / 24.0);
    const Matrix qhd = cross(3, 2, q, d);
    const Matrix dhq = cross(3, 2, d, q);
    EXPECT_LT(length(sum(qhd, dhq, 1.0)), 3e-14);
    EXPECT_GT(length(qhd), 1e-5); // D is tangent, not generally horizontal.
    std::cout << "PT_AFFINE_D gram=" << length(sum(qhd, dhq, 1.0))
              << " occupied=" << length(qhd) << '\n';
    std::array<double, 3> errors;
    const Matrix center = oracle(q, f0);
    for (int i = 0; i < 3; ++i)
    {
        const double epsilon = .004 / std::pow(2.0, i);
        const Matrix qp = sum(q, rhs.value, epsilon);
        const Matrix qm = sum(q, rhs.value, -epsilon);
        const Matrix fp = model.physical(t + epsilon, qp);
        const Matrix fm = model.physical(t - epsilon, qm);
        const Matrix plus = oracle(qp, fp);
        const Matrix minus = oracle(qm, fm);
        const Matrix first_fd = times(sum(plus, minus, -1.0), 1.0 / (2.0 * epsilon));
        Matrix b_fd = sum(plus, center, -2.0);
        b_fd = times(sum(b_fd, minus, 1.0), 1.0 / (epsilon * epsilon));
        const Matrix ap = sum(q, total.first, epsilon);
        const Matrix am = sum(q, total.first, -epsilon);
        const Matrix fap = model.physical(t, ap);
        const Matrix fam = model.physical(t, am);
        const Matrix ja_plus = oracle(ap, fap);
        const Matrix ja_minus = oracle(am, fam);
        const Matrix ja_fd = times(sum(ja_plus, ja_minus, -1.0), 1.0 / (2.0 * epsilon));
        const Matrix d_fd = sum(times(ja_fd, 1.0 / 12.0), b_fd, -1.0 / 24.0);
        errors[i] = error(d, d_fd);
        std::cout << "PT_AFFINE_MIXED epsilon=" << epsilon << " D=" << errors[i] << '\n';
        EXPECT_LT(error(first_fd, total.first), 20.0 * epsilon * epsilon);
        if (i > 0)
        {
            EXPECT_GT(errors[i - 1] / errors[i], 3.6);
            EXPECT_LT(errors[i - 1] / errors[i], 4.4);
        }
    }
    EXPECT_LT(errors.back(), 1e-5);
    EXPECT_GT(error(d, times(d, -1.0)), .001);
    EXPECT_GT(error(d, times(ja.first, 1.0 / 12.0)), 1e-4);
    const Matrix gram = cross(3, 2, q, q);
    const Matrix inverse_gram = inverse2(gram);
    const Matrix vertical_coefficient = multiply(2, 2, 2, inverse_gram, qhd);
    const Matrix vertical = multiply(3, 2, 2, q, vertical_coefficient);
    const Matrix wrong_horizontal = sum(d, vertical, -1.0);
    EXPECT_GT(error(d, wrong_horizontal), 1e-5);
}

TEST(PtAffineActionJet, MissingCrossAndTaylorHalfRejectAndCompatibleAccelerationStillChangesJet)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Matrix f0 = generator(.2);
    const Matrix f1 = generator(-.5);
    const Matrix f2 = generator(.8);
    const Actions a = actions(q, v, f0, f1, f2);
    module_rt::PtAffineActionSettings settings;
    const Matrix missing_cross1 = multiply(3, 2, 3, f1, q);
    EXPECT_THROW(module_rt::pt_affine_first(3, 2, q, v, a.a0, missing_cross1, settings), std::invalid_argument);
    const Matrix missing_cross2 = multiply(3, 2, 3, f2, q);
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, missing_cross2, settings), std::invalid_argument);
    const Matrix half_second = times(a.a2, .5);
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, half_second, settings), std::invalid_argument);
    const Matrix accidental_acceleration = sum(a.a2, a.a0, .7);
    // This error remains action compatible. Geometry gates cannot prove
    // provenance: an independent affine-path oracle is still essential.
    const auto correct = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings);
    const auto wrong = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1,
        accidental_acceleration, settings);
    const Matrix expected_extra = times(correct.value, .7);
    const Matrix actual_extra = sum(wrong.second, correct.second, -1.0);
    EXPECT_LT(error(expected_extra, actual_extra), 3e-15);
    EXPECT_GT(error(wrong.second, correct.second), .01);
}

TEST(PtAffineActionJet, FullOccupiedMotionVanishesWithoutNormalizingQ)
{
    const Matrix q{Complex(.6,.1),Complex(.2,-.1),Complex(.1,.2),Complex(1.2,.1)};
    const Matrix v{Complex(.1,.04),Complex(-.03,.1),Complex(.07,-.1),Complex(.02,.05)};
    const Matrix f0{Complex(0,.3),Complex(.2,.1),Complex(-.2,.1),Complex(0,-.4)};
    const Matrix f1{Complex(0,-.2),Complex(.1,-.2),Complex(-.1,-.2),Complex(0,.1)};
    const Matrix f2{Complex(0,.6),Complex(-.3,.1),Complex(.3,.1),Complex(0,.2)};
    const Matrix a0 = multiply(2, 2, 2, f0, q);
    const Matrix f1q = multiply(2, 2, 2, f1, q);
    const Matrix f0v = multiply(2, 2, 2, f0, v);
    const Matrix a1 = sum(f1q, f0v, 1.0);
    const Matrix f2q = multiply(2, 2, 2, f2, q);
    const Matrix f1v = multiply(2, 2, 2, f1, v);
    const Matrix a2 = sum(f2q, f1v, 2.0);
    module_rt::PtAffineActionSettings settings;
    const auto result = module_rt::pt_affine_second(2, 2, q, v, a0, a1, a2, settings);
    EXPECT_LT(length(result.value), 3e-15);
    EXPECT_LT(length(result.first), 3e-15);
    EXPECT_LT(length(result.second), 3e-15);
}

TEST(PtAffineActionJet, ConstantOccupiedUnitaryRotationIsCovariant)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Actions a = actions(q, v, generator(.2), generator(-.5), generator(.8));
    const double s = std::sqrt(.5);
    const Matrix u{s, Complex(0,s), Complex(0,s), s};
    const Matrix qu = multiply(3, 2, 2, q, u);
    const Matrix vu = multiply(3, 2, 2, v, u);
    const Matrix a0u = multiply(3, 2, 2, a.a0, u);
    const Matrix a1u = multiply(3, 2, 2, a.a1, u);
    const Matrix a2u = multiply(3, 2, 2, a.a2, u);
    module_rt::PtAffineActionSettings settings;
    const auto result = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings);
    const auto rotated = module_rt::pt_affine_second(3, 2, qu, vu, a0u, a1u, a2u, settings);
    EXPECT_LT(error(rotated.value, multiply(3, 2, 2, result.value, u)), 3e-15);
    EXPECT_LT(error(rotated.first, multiply(3, 2, 2, result.first, u)), 3e-15);
    EXPECT_LT(error(rotated.second, multiply(3, 2, 2, result.second, u)), 3e-15);
}

TEST(PtAffineActionJet, ConditioningGateRejectsPositiveDefiniteIllConditionedGram)
{
    const Matrix q{1.0,0.0,0.0,0.0,1e-7,0.0};
    const Matrix zero(6);
    module_rt::PtAffineActionSettings settings;
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, q, zero, settings), std::invalid_argument);
    settings.minimum_rcond = 1e-15;
    const auto accepted = module_rt::pt_affine_rhs(3, 2, q, zero, settings);
    EXPECT_NEAR(accepted.report.gram_rcond, 1e-14, 1e-27);
    EXPECT_EQ(accepted.value, zero);
    Matrix singular = q;
    singular[4] = 0.0;
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, singular, zero, settings), std::invalid_argument);
}

TEST(PtAffineActionJet, InvalidShapesControlsAndFiniteOverflowFailClosed)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Actions a = actions(q, v, generator(.2), generator(-.5), generator(.8));
    module_rt::PtAffineActionSettings settings;
    Matrix bad(a.a2);
    bad[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, bad, settings), std::invalid_argument);
    bad.pop_back();
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, bad, settings), std::invalid_argument);
    EXPECT_THROW(module_rt::pt_affine_rhs(0, 2, q, a.a0, settings), std::invalid_argument);
    EXPECT_THROW(module_rt::pt_affine_rhs(2, 3, q, a.a0, settings), std::invalid_argument);
    const int huge = std::numeric_limits<int>::max();
    EXPECT_THROW(module_rt::pt_affine_rhs(huge, huge, q, a.a0, settings), std::invalid_argument);
    const std::array<double module_rt::PtAffineActionSettings::*,4> members{{
        &module_rt::PtAffineActionSettings::minimum_rcond, &module_rt::PtAffineActionSettings::action_tolerance,
        &module_rt::PtAffineActionSettings::solve_tolerance, &module_rt::PtAffineActionSettings::horizontal_tolerance}};
    for (const auto member : members)
    {
        for (const double value : {0.0, -1.0, 1.0, std::numeric_limits<double>::infinity(),
                                   std::numeric_limits<double>::quiet_NaN()})
        {
            module_rt::PtAffineActionSettings invalid;
            invalid.*member = value;
            EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, q, a.a0, invalid), std::invalid_argument);
        }
    }
    const Matrix overflow(6, 1e308);
    const Matrix zero(6);
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, overflow, zero, settings), std::invalid_argument);
    EXPECT_THROW(module_rt::pt_affine_first(3, 2, q, overflow, zero, zero, settings), std::invalid_argument);
}

TEST(PtAffineActionJet, GeneralAmbientScalarGrowthProjectsToZeroWithNonidentityGram)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Matrix a0 = times(q, .7);
    const Matrix a1 = times(v, .7);
    const Matrix a2(q.size(), 0.0);
    module_rt::PtAffineActionSettings settings;
    EXPECT_EQ(settings.action_policy, module_rt::PtAffineActionPolicy::StrictRawCompatible);
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a0, a1, a2, settings), std::invalid_argument);
    settings.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    const auto result = module_rt::pt_affine_second(3, 2, q, v, a0, a1, a2, settings);
    EXPECT_EQ(result.report.action_policy, module_rt::PtAffineActionPolicy::GeneralAmbient);
    EXPECT_GT(result.report.action_scaled[0], .1); // Report the rejected Strict quantity honestly.
    EXPECT_LT(length(result.value), 1e-14);
    EXPECT_LT(length(result.first), 1e-14);
    EXPECT_LT(length(result.second), 1e-14);
    for (int order = 0; order < 3; ++order)
    {
        EXPECT_LT(result.report.solve_scaled[order], 2e-14);
        EXPECT_LT(result.report.horizontal_scaled[order], 2e-14);
    }
    EXPECT_EQ(q, q_fixture());
}

TEST(PtAffineActionJet, GeneralNonHermitianJetsMatchIndependentAdjugateProjectorDifferences)
{
    const Matrix q = q_fixture();
    const Matrix v = v_fixture();
    const Matrix hermitian{.4, .12, Complex(.07,.03), .12, -.1,
                           Complex(.05,-.02), Complex(.07,-.03), Complex(.05,.02), .3};
    const Matrix f0 = sum(generator(.2), hermitian, 1.0);
    const Matrix f1 = sum(generator(-.5), hermitian, .3);
    const Matrix f2 = sum(generator(.8), hermitian, -.2);
    const Actions a = actions(q, v, f0, f1, f2);
    module_rt::PtAffineActionSettings settings;
    EXPECT_THROW(module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings), std::invalid_argument);
    settings.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    const auto jet = module_rt::pt_affine_second(3, 2, q, v, a.a0, a.a1, a.a2, settings);
    const Matrix value = oracle(q, f0);
    EXPECT_LT(error(jet.value, value), 5e-15);
    EXPECT_GT(jet.report.action_scaled[0], 1e-3);
    std::array<double, 4> first_error;
    std::array<double, 4> second_error;
    for (int index = 0; index < 4; ++index)
    {
        const double epsilon = .02 / std::pow(2.0, index);
        const Matrix qp = sum(q, v, epsilon);
        const Matrix qm = sum(q, v, -epsilon);
        const Matrix fp = polynomial(f0, f1, f2, epsilon);
        const Matrix fm = polynomial(f0, f1, f2, -epsilon);
        const Matrix plus = oracle(qp, fp);
        const Matrix minus = oracle(qm, fm);
        const Matrix first = times(sum(plus, minus, -1.0), 1.0 / (2.0 * epsilon));
        Matrix second = sum(plus, value, -2.0);
        second = times(sum(second, minus, 1.0), 1.0 / (epsilon * epsilon));
        first_error[index] = error(first, jet.first);
        second_error[index] = error(second, jet.second);
        std::cout << "PT_GENERAL_FD epsilon=" << epsilon << " first=" << first_error[index]
                  << " second=" << second_error[index] << '\n';
        if (index > 0)
        {
            EXPECT_GT(first_error[index - 1] / first_error[index], 3.7);
            EXPECT_LT(first_error[index - 1] / first_error[index], 4.3);
            EXPECT_GT(second_error[index - 1] / second_error[index], 3.6);
            EXPECT_LT(second_error[index - 1] / second_error[index], 4.4);
        }
    }
    EXPECT_LT(first_error.back(), 3e-6);
    EXPECT_LT(second_error.back(), 4e-6);
    for (int order = 0; order < 3; ++order)
    {
        EXPECT_LT(jet.report.solve_scaled[order], 2e-14);
        EXPECT_LT(jet.report.horizontal_scaled[order], 2e-14);
    }
}

TEST(PtAffineActionJet, GeneralScalarShiftPreservesNonlinearClockFixedTimeAndNonhorizontalDefect)
{
    const Matrix q = q_fixture();
    const Nonlinear model;
    const double t = .31;
    const double shift = .43;
    module_rt::PtAffineActionSettings strict;
    module_rt::PtAffineActionSettings general;
    general.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    const Matrix action0 = multiply(3, 2, 3, model.physical(t, q), q);
    const auto rhs = module_rt::pt_affine_rhs(3, 2, q, action0, strict);
    const auto shifted_rhs = module_rt::pt_affine_rhs(3, 2, q, sum(action0, q, shift), general);
    EXPECT_LT(error(rhs.value, shifted_rhs.value), 5e-15);
    const Actions clock = model.affine(t, q, 1.0, rhs.value);
    const auto base = module_rt::pt_affine_second(3, 2, q, rhs.value, clock.a0, clock.a1, clock.a2, strict);
    const Matrix shifted0 = sum(clock.a0, q, shift);
    const Matrix shifted1 = sum(clock.a1, rhs.value, shift);
    const auto shifted = module_rt::pt_affine_second(3, 2, q, rhs.value, shifted0, shifted1, clock.a2, general);
    EXPECT_LT(error(base.value, shifted.value), 5e-15);
    EXPECT_LT(error(base.first, shifted.first), 1e-14);
    EXPECT_LT(error(base.second, shifted.second), 2e-14);
    const Actions fixed = model.affine(t, q, 0.0, base.first);
    const auto ja = module_rt::pt_affine_first(3, 2, q, base.first, fixed.a0, fixed.a1, strict);
    const Matrix fixed0 = sum(fixed.a0, q, shift);
    const Matrix fixed1 = sum(fixed.a1, base.first, shift);
    const auto shifted_ja = module_rt::pt_affine_first(3, 2, q, base.first, fixed0, fixed1, general);
    EXPECT_LT(error(ja.first, shifted_ja.first), 2e-14);
    const Matrix d = sum(times(ja.first, 1.0 / 12.0), base.second, -1.0 / 24.0);
    const Matrix shifted_d = sum(times(shifted_ja.first, 1.0 / 12.0), shifted.second, -1.0 / 24.0);
    EXPECT_LT(error(d, shifted_d), 5e-15);
    const Matrix qhd = cross(3, 2, q, shifted_d);
    const Matrix dhq = cross(3, 2, shifted_d, q);
    EXPECT_LT(length(sum(qhd, dhq, 1.0)), 3e-14);
    EXPECT_GT(length(qhd), 1e-5);
}

TEST(PtAffineActionJet, GeneralAmbientRetainsFiniteConditioningAndPolicyRejections)
{
    const Matrix q = q_fixture();
    const Matrix zero(q.size(), 0.0);
    module_rt::PtAffineActionSettings settings;
    settings.action_policy = static_cast<module_rt::PtAffineActionPolicy>(999);
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, q, zero, settings), std::invalid_argument);
    settings.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    Matrix nonfinite(zero);
    nonfinite[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, q, nonfinite, settings), std::invalid_argument);
    const Matrix ill{1.0,0.0,0.0,0.0,1e-7,0.0};
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, ill, zero, settings), std::invalid_argument);
    settings.action_tolerance = 0.0;
    EXPECT_THROW(module_rt::pt_affine_rhs(3, 2, q, zero, settings), std::invalid_argument);
}
