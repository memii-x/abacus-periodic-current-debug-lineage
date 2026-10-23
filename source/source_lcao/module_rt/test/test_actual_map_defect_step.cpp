#include "../actual_map_defect_step.h"

#include <gtest/gtest.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

Matrix multiply(const int n, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(n) * n);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            for (int inner = 0; inner < n; ++inner)
            {
                result[row + col * n] += a[row + inner * n] * b[inner + col * n];
            }
        }
    }
    return result;
}

Matrix combine(const Matrix& a, const Matrix& b, const double weight)
{
    Matrix result(a);
    for (std::size_t i = 0; i < result.size(); ++i)
    {
        result[i] += weight * b[i];
    }
    return result;
}

Matrix commutator(const int n, const Matrix& a, const Matrix& b)
{
    const Matrix ab = multiply(n, a, b);
    const Matrix ba = multiply(n, b, a);
    return combine(ab, ba, -1.0);
}

Matrix projector(const int n, const int m, const Matrix& q)
{
    Matrix result(static_cast<std::size_t>(n) * n);
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            for (int band = 0; band < m; ++band)
            {
                result[row + col * n] += q[row + band * n] * std::conj(q[col + band * n]);
            }
        }
    }
    return result;
}

double distance(const Matrix& a, const Matrix& b)
{
    double result = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        result = std::hypot(result, std::abs(a[i] - b[i]));
    }
    return result;
}

struct Model
{
    int n;
    std::vector<double> energies;
    std::vector<double> bvalues;
    Matrix unitary;
    Matrix f;
    Matrix b;
    Matrix k;

    explicit Model(const int count) : n(count)
    {
        energies.resize(n);
        bvalues.resize(n);
        unitary.resize(static_cast<std::size_t>(n) * n);
        f.resize(static_cast<std::size_t>(n) * n);
        for (int i = 0; i < n; ++i)
        {
            energies[i] = 2.0 * i / (n - 1);
            bvalues[i] = -0.3 + 0.7 * i / (n - 1);
        }
        if (n == 4)
        {
            energies = {0.0, 0.4, 1.1, 2.0};
            bvalues = {-0.3, -0.1, 0.2, 0.4};
        }
        for (int col = 0; col < n; ++col)
        {
            f[col + col * n] = Complex(0.0, -energies[col]);
            for (int row = 0; row < n; ++row)
            {
                const double angle = 2 * std::acos(-1.0) * row * col / n;
                unitary[row + col * n] = std::polar(1 / std::sqrt(static_cast<double>(n)), angle);
            }
        }
        b = spectral(bvalues);
        Matrix j(b);
        for (Complex& value : j)
        {
            value *= 0.6;
        }
        const Matrix total = combine(f, j, 1.0);
        const Matrix total_square = multiply(n, total, total);
        k = multiply(n, total_square, total);
        for (Complex& value : k)
        {
            value /= 12.0;
        }
        const Matrix jf = commutator(n, j, f);
        const Matrix fjf = commutator(n, f, jf);
        const Matrix jjf = commutator(n, j, jf);
        k = combine(k, fjf, 1.0 / 12);
        k = combine(k, jjf, 1.0 / 24);
    }

    Matrix spectral(const std::vector<double>& values) const
    {
        Matrix result(static_cast<std::size_t>(n) * n);
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                for (int inner = 0; inner < n; ++inner)
                {
                    result[row + col * n] += values[inner] * unitary[row + inner * n]
                                             * std::conj(unitary[col + inner * n]);
                }
            }
        }
        return result;
    }

    Matrix root(const double a) const
    {
        std::vector<double> values(n);
        for (int i = 0; i < n; ++i)
        {
            values[i] = std::exp(a * bvalues[i]);
        }
        return spectral(values);
    }

    module_rt::ActualMapFrames frames(const double time, const double h) const
    {
        const double al = -0.1 - 0.6 * time;
        const double ar = al - 0.6 * h;
        const double astage = (al + ar) / 2;
        const double ial = -al;
        const double iar = -ar;
        const double ias = -astage;
        module_rt::ActualMapFrames result;
        result.left_root = root(al);
        result.left_inverse_root = root(ial);
        result.right_root = root(ar);
        result.right_inverse_root = root(iar);
        result.stage_root = root(astage);
        result.stage_inverse_root = root(ias);
        return result;
    }

    Matrix generator(const module_rt::ActualMapFrames& frames) const
    {
        const Matrix left = multiply(n, frames.stage_inverse_root, f);
        const Matrix physical = multiply(n, left, frames.stage_root);
        return combine(physical, b, 0.6);
    }
};

Matrix initial_pair()
{
    Matrix result(8);
    result[0] = std::cos(0.3);
    result[2] = Complex(0.0, std::sin(0.3));
    result[5] = std::cos(0.5);
    result[7] = std::sin(0.5);
    return result;
}
}

TEST(ActualMapDefectStep, FrozenIndependentRawAndCoupledOracle)
{
    // Frozen from independent NumPy/LAPACK map+returned-endpoint closure.
    // Generator/parameter/script hashes in actual-adapter-oracle-20261009.json.
    const Matrix raw_reference = {
        Complex(0.9553460282791939, -1.3430600083737898e-06),
        Complex(8.3240016422803597e-05, -6.413685772197714e-05),
        Complex(0.079777550498449395, 0.28451621643346109),
        Complex(-5.5938194529683559e-05, 0.00013076965721695418),
        Complex(4.1745454644974291e-05, 9.699325843347297e-05),
        Complex(0.87324299072149947, -0.087589025160870401),
        Complex(0.00026218100087978561, -0.0003020624301535872),
        Complex(0.42293088764372561, -0.2256194472404057)};
    const Matrix coupled_reference = {
        Complex(0.95533661823472493, 0.00013325805530192447),
        Complex(2.2010389618039472e-05, -7.5623449754223533e-06),
        Complex(0.080204806987061839, 0.28442769966340326),
        Complex(9.5867162970041574e-06, -8.3025030447470553e-06),
        Complex(-2.2701068047571089e-05, -5.2389289024329388e-06),
        Complex(0.87339832936495676, -0.085619901960530223),
        Complex(-4.5602766184118146e-07, -1.4364019144584294e-05),
        Complex(0.4212802210678126, -0.22883960592193864)};
    const Model model(4);
    const Matrix q = initial_pair();
    const Matrix zero(16);
    const auto frames = model.frames(0.0, 0.25);
    const Matrix lc = model.generator(frames);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        const auto raw = module_rt::actual_map_defect_step(4, 2, q, lc, zero, frames, 0.25, settings);
        const auto coupled = module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings);
        EXPECT_LT(distance(raw.endpoint, raw_reference), 3e-13);
        EXPECT_LT(distance(coupled.endpoint, coupled_reference), 3e-13);
        EXPECT_LT(coupled.closure_residual, 3e-14);
        EXPECT_LT(coupled.endpoint_gram_error, 2e-13);
        EXPECT_EQ(coupled.root_cholesky_checks, 3);
        EXPECT_LT(coupled.max_cn_backward_error, 2e-13);

        // Change only corrected-endpoint/X closure, not a physical SCF or
        // linear-solve threshold. The same independent frozen endpoint is
        // the oracle at every tolerance, with two occupied columns in N=4.
        const Matrix reference_density = projector(4, 2, coupled_reference);
        double previous_endpoint_error = std::numeric_limits<double>::max();
        double previous_density_error = std::numeric_limits<double>::max();
        int previous_iterations = 0;
        for (const double inner_tolerance : {1e-7, 1e-10, 2e-14})
        {
            settings.relative_tolerance = inner_tolerance;
            const auto candidate = module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings);
            const Matrix density = projector(4, 2, candidate.endpoint);
            const double endpoint_error = distance(candidate.endpoint, coupled_reference);
            const double density_error = distance(density, reference_density);
            const double closure_limit = inner_tolerance * std::sqrt(2.0);
            EXPECT_LE(candidate.closure_residual, closure_limit);
            EXPECT_LT(candidate.endpoint_gram_error, 2e-13);
            EXPECT_LT(candidate.max_cn_backward_error, 2e-13);
            EXPECT_GE(candidate.iterations, previous_iterations);
            // Monotonicity is checked only for this specific oracle fixture,
            // with the independently established oracle roundoff allowance.
            EXPECT_LE(endpoint_error, previous_endpoint_error + 3e-13);
            EXPECT_LE(density_error, previous_density_error + 1e-12);
            previous_endpoint_error = endpoint_error;
            previous_density_error = density_error;
            previous_iterations = candidate.iterations;
            std::cout << "actual-map inner_tolerance=" << inner_tolerance
                      << " solver=" << static_cast<int>(solver)
                      << " iterations=" << candidate.iterations
                      << " closure_residual=" << candidate.closure_residual
                      << " endpoint_error=" << endpoint_error
                      << " density_error=" << density_error << '\n';
        }
        EXPECT_LT(previous_endpoint_error, 3e-13);
        EXPECT_LT(previous_density_error, 1e-12);
    }
}

TEST(ActualMapDefectStep, ExactZeroDefectAcceptsAntipodalRawEndpoint)
{
    // A hand-derived CN rotation through 3*pi/4 maps e1 to (-1,1)/sqrt(2).
    // Rright then maps it to (-1,0)/sqrt(2), whose normalized endpoint is
    // -e1. Raw CN plus endpoint Lowdin is well-defined even though the
    // arithmetic Q midpoint is zero and cannot define a correction frame.
    const Matrix identity = {1.0, 0.0, 0.0, 1.0};
    module_rt::ActualMapFrames frames;
    frames.left_root = identity;
    frames.left_inverse_root = identity;
    frames.stage_root = identity;
    frames.stage_inverse_root = identity;
    frames.right_root = {2.0, 1.0, 1.0, 1.0};
    frames.right_inverse_root = {1.0, -1.0, -1.0, 2.0};
    const double rotation = 2.0 * (1.0 + std::sqrt(2.0));
    const Matrix generator = {0.0, rotation, -rotation, 0.0};
    const Matrix left = {1.0, 0.0};
    Matrix zero(4);
    zero[0] = Complex(-0.0, 0.0);
    zero[3] = Complex(0.0, -0.0);
    const Matrix expected_endpoint = {-1.0, 0.0};
    const Matrix expected_coefficients = {-1.0, 1.0};
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                             module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        const auto result = module_rt::actual_map_defect_step(2, 1, left, generator, zero, frames, 1.0, settings);
        ASSERT_EQ(result.endpoint.size(), 2u);
        const double endpoint_error = distance(result.endpoint, expected_endpoint);
        EXPECT_LT(endpoint_error, 1e-12);
        Matrix coefficients(2);
        coefficients[0] = result.endpoint[0] - result.endpoint[1];
        coefficients[1] = -result.endpoint[0] + 2.0 * result.endpoint[1];
        const double coefficient_error = distance(coefficients, expected_coefficients);
        EXPECT_LT(coefficient_error, 1e-12);
        EXPECT_EQ(result.iterations, 0);
        EXPECT_DOUBLE_EQ(result.closure_residual, 0.0);
        EXPECT_EQ(result.full_cn_factorizations, 1);
        EXPECT_EQ(result.small_factorizations, 0);
        EXPECT_EQ(result.root_cholesky_checks, 3);
        EXPECT_LE(result.endpoint_gram_error, settings.gram_tolerance);
        EXPECT_LE(result.max_cn_backward_error, settings.linear_tolerance);
    }
}

TEST(ActualMapDefectStep, TinyNonzeroDefectStillUsesClosure)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const auto frames = model.frames(0.0, 0.25);
    const Matrix generator = model.generator(frames);
    const Complex tiny_values[] = {Complex(1e-30, 0.0), Complex(0.0, 1e-30)};
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                             module_rt::ActualMapDefectSolver::LowRank})
    {
        for (const Complex value : tiny_values)
        {
            Matrix defect(16);
            defect[1] = value;
            module_rt::ActualMapDefectSettings settings;
            settings.solver = solver;
            const auto result = module_rt::actual_map_defect_step(4, 2, q, generator, defect, frames, 0.25, settings);
            EXPECT_GT(result.iterations, 0);
            if (solver == module_rt::ActualMapDefectSolver::LowRank)
            {
                EXPECT_EQ(result.full_cn_factorizations, 1);
                EXPECT_GT(result.small_factorizations, 0);
            }
            else
            {
                EXPECT_GT(result.full_cn_factorizations, 1);
            }
        }
    }
}

TEST(ActualMapDefectStep, ExactZeroDefectKeepsValidationAndSolveGates)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const auto frames = model.frames(0.0, 0.25);
    const Matrix generator = model.generator(frames);
    const Matrix zero(16);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                             module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        EXPECT_THROW(module_rt::actual_map_defect_step(0, 2, q, generator, zero, frames, 0.25, settings),
                     std::runtime_error);
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, generator, zero, frames, 0.0, settings),
                     std::runtime_error);
        auto bad_frames = frames;
        bad_frames.stage_root[1] += 0.1;
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, generator, zero, bad_frames, 0.25, settings),
                     std::runtime_error);
        Matrix bad_left(q);
        bad_left[0] *= 2.0;
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, bad_left, generator, zero, frames, 0.25, settings),
                     std::runtime_error);
        Matrix nonfinite(generator);
        nonfinite[0] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, nonfinite, zero, frames, 0.25, settings),
                     std::runtime_error);
        const Matrix wrong_shape(15);
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, generator, wrong_shape, frames, 0.25, settings),
                     std::runtime_error);
        auto unresolved = settings;
        unresolved.linear_tolerance = 1e-30;
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, generator, zero, frames, 0.25, unresolved),
                     std::runtime_error);

        // An invertible root pair can still give a raw occupied Gram below
        // the safety floor. Zero K must not skip endpoint normalization.
        const Matrix identity = {1.0, 0.0, 0.0, 1.0};
        module_rt::ActualMapFrames small;
        small.left_root = identity;
        small.left_inverse_root = identity;
        small.stage_root = identity;
        small.stage_inverse_root = identity;
        small.right_root = {1e-7, 0.0, 0.0, 1e-7};
        small.right_inverse_root = {1e7, 0.0, 0.0, 1e7};
        const Matrix left = {1.0, 0.0};
        const Matrix zero_two(4);
        EXPECT_THROW(module_rt::actual_map_defect_step(2, 1, left, zero_two, zero_two, small, 1.0, settings),
                     std::runtime_error);
    }
}

TEST(ActualMapDefectStep, MultiOccupiedActualMapFourthOrder)
{
    const Model model(4);
    const Matrix left = initial_pair();
    Matrix exact(left);
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 4; ++row)
        {
            exact[row + band * 4] *= std::exp(Complex(0.0, -model.energies[row]));
        }
    }
    const Matrix exact_p = projector(4, 2, exact);
    const Matrix zero(16);
    module_rt::ActualMapDefectSettings settings;
    settings.solver = module_rt::ActualMapDefectSolver::LowRank;
    for (const bool compensate : {false, true})
    {
        const Matrix k = compensate ? model.k : zero;
        double previous = 0.0;
        for (const int steps : {8, 16, 32, 64})
        {
            Matrix q(left);
            const double h = 1.0 / steps;
            for (int step = 0; step < steps; ++step)
            {
                const double time = step * h;
                const auto frames = model.frames(time, h);
                const Matrix lc = model.generator(frames);
                const auto result = module_rt::actual_map_defect_step(4, 2, q, lc, k, frames, h, settings);
                q = result.endpoint;
                EXPECT_LT(result.endpoint_gram_error, 2e-12);
                EXPECT_EQ(result.full_cn_factorizations, 1);
                if (compensate)
                {
                    EXPECT_GE(result.small_factorizations, result.iterations + 1);
                }
                else
                {
                    EXPECT_EQ(result.iterations, 0);
                    EXPECT_EQ(result.small_factorizations, 0);
                }
            }
            const Matrix p = projector(4, 2, q);
            const double error = distance(p, exact_p);
            if (previous > 0)
            {
                const double order = std::log(previous / error) / std::log(2.0);
                const double target = compensate ? 4.0 : 2.0;
                EXPECT_NEAR(order, target, 0.2);
            }
            previous = error;
        }
    }
}

TEST(ActualMapDefectStep, DenseLowRankGaugeAndReverse)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const Matrix lc = model.generator(frames);
    module_rt::ActualMapDefectSettings dense;
    module_rt::ActualMapDefectSettings low;
    low.solver = module_rt::ActualMapDefectSolver::LowRank;
    const auto first = module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, h, dense);
    const auto second = module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, h, low);
    EXPECT_LT(distance(first.endpoint, second.endpoint), 3e-13);
    EXPECT_EQ(second.full_cn_factorizations, 1);
    EXPECT_GT(first.full_cn_factorizations, second.full_cn_factorizations);
    Matrix rotated(q.size());
    const double scale = 1 / std::sqrt(2.0);
    for (int row = 0; row < 4; ++row)
    {
        rotated[row] = scale * (q[row] + Complex(0.0, 1.0) * q[row + 4]);
        rotated[row + 4] = scale * (Complex(0.0, 1.0) * q[row] + q[row + 4]);
    }
    const auto rotated_step = module_rt::actual_map_defect_step(4, 2, rotated, lc, model.k, frames, h, low);
    const Matrix p = projector(4, 2, second.endpoint);
    const Matrix rotated_p = projector(4, 2, rotated_step.endpoint);
    EXPECT_LT(distance(p, rotated_p), 3e-13);
    const double reverse_h = -h;
    const auto reverse_frames = model.frames(h, reverse_h);
    const Matrix reverse_lc = model.generator(reverse_frames);
    const auto reverse = module_rt::actual_map_defect_step(4, 2, second.endpoint, reverse_lc,
                                                         model.k, reverse_frames, reverse_h, low);
    const Matrix reverse_p = projector(4, 2, reverse.endpoint);
    const Matrix original_p = projector(4, 2, q);
    EXPECT_LT(distance(reverse_p, original_p), 2e-12);
}

TEST(ActualMapDefectStep, ThinOccupiedSpaceReusesPhysicalCN)
{
    const int n = 16;
    const Model model(n);
    Matrix q(n);
    for (int row = 0; row < n; ++row)
    {
        q[row] = std::polar(0.25, 0.2 * row);
    }
    const double h = 0.2;
    const auto frames = model.frames(0.0, h);
    const Matrix lc = model.generator(frames);
    module_rt::ActualMapDefectSettings dense;
    module_rt::ActualMapDefectSettings low;
    low.solver = module_rt::ActualMapDefectSolver::LowRank;
    const auto first = module_rt::actual_map_defect_step(n, 1, q, lc, model.k, frames, h, dense);
    const auto second = module_rt::actual_map_defect_step(n, 1, q, lc, model.k, frames, h, low);
    EXPECT_LT(distance(first.endpoint, second.endpoint), 2e-12);
    EXPECT_EQ(second.full_cn_factorizations, 1);
    EXPECT_EQ(second.root_cholesky_checks, 3);
    EXPECT_GE(second.small_factorizations, second.iterations + 1);
    EXPECT_LT(second.endpoint_gram_error, 2e-12);
    EXPECT_LT(second.max_cn_backward_error, 2e-13);
}

TEST(ActualMapDefectStep, RejectsBadFramesAndControls)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const auto frames = model.frames(0.0, 0.25);
    const Matrix lc = model.generator(frames);
    module_rt::ActualMapDefectSettings settings;
    EXPECT_THROW(module_rt::actual_map_defect_step(0, 2, q, lc, model.k, frames, 0.25, settings), std::runtime_error);
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.0, settings), std::runtime_error);
    auto bad = frames;
    bad.stage_root[1] += 0.1;
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, bad, 0.25, settings), std::runtime_error);
    bad = frames;
    bad.left_inverse_root[0] += 0.1;
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, bad, 0.25, settings), std::runtime_error);
    bad = frames;
    for (Complex& value : bad.right_root)
    {
        value = -value;
    }
    for (Complex& value : bad.right_inverse_root)
    {
        value = -value;
    }
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, bad, 0.25, settings), std::runtime_error);
    Matrix nonfinite(model.k);
    nonfinite[0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, nonfinite, frames, 0.25, settings), std::runtime_error);
    settings.relaxation = 0.0;
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings), std::runtime_error);
    settings = module_rt::ActualMapDefectSettings();
    settings.solver = static_cast<module_rt::ActualMapDefectSolver>(99);
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings), std::runtime_error);
    settings = module_rt::ActualMapDefectSettings();
    settings.linear_tolerance = 0.0;
    EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings), std::runtime_error);
}

TEST(ActualMapDefectStep, RejectsUnresolvedLinearSolve)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const auto frames = model.frames(0.0, 0.25);
    const Matrix lc = model.generator(frames);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.linear_tolerance = 1e-30; // deliberately unresolved at machine precision
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.25, settings), std::runtime_error);
    }
}

TEST(ActualMapDefectStep, RejectedClosurePreservesInputs)
{
    const Model model(4);
    const Matrix q = initial_pair();
    const Matrix before(q);
    const auto frames = model.frames(0.0, 0.5);
    const auto frames_before = frames;
    const Matrix lc = model.generator(frames);
    const Matrix lc_before(lc);
    const Matrix k_before(model.k);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.max_iterations = 1;
        EXPECT_THROW(module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, 0.5, settings), std::runtime_error);
        EXPECT_EQ(q, before);
        EXPECT_EQ(lc, lc_before);
        EXPECT_EQ(model.k, k_before);
        EXPECT_EQ(frames.left_root, frames_before.left_root);
        EXPECT_EQ(frames.right_root, frames_before.right_root);
        EXPECT_EQ(frames.stage_root, frames_before.stage_root);
        EXPECT_EQ(frames.left_inverse_root, frames_before.left_inverse_root);
        EXPECT_EQ(frames.right_inverse_root, frames_before.right_inverse_root);
        EXPECT_EQ(frames.stage_inverse_root, frames_before.stage_inverse_root);
    }
}
