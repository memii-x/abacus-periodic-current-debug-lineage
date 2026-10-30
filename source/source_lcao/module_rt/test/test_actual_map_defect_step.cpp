#include "../actual_map_defect_step.h"
#include "source_base/constants.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

extern "C" void zgesv_(const int*, const int*, std::complex<double>*, const int*, int*,
                        std::complex<double>*, const int*, int*);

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

TEST(ActualMapDefectStep, AdaptiveSmallStepRetainsFourthOrderProjector)
{
    const Model model(4);
    const Matrix initial = initial_pair();
    Matrix exact(initial);
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 4; ++row)
        {
            exact[row + band * 4] *= std::exp(Complex(0.0, -model.energies[row]));
        }
    }
    const Matrix exact_p = projector(4, 2, exact);
    module_rt::ActualMapDefectSettings settings;
    settings.adaptive_correction = true;
    settings.minimum_correction_scale = 0.125;
    settings.maximum_correction_retries = 3;
    double previous = 0.0;
    for (const int steps : {8, 16, 32, 64})
    {
        Matrix q(initial);
        const double h = 1.0 / steps;
        for (int step = 0; step < steps; ++step)
        {
            const auto frames = model.frames(step * h, h);
            const Matrix generator = model.generator(frames);
            const auto result = module_rt::actual_map_defect_step(
                4, 2, q, generator, model.k, frames, h, settings);
            q = result.endpoint;
            EXPECT_EQ(result.correction_retries, 0);
            EXPECT_DOUBLE_EQ(result.correction_scale_used, 1.0);
        }
        const double error = distance(projector(4, 2, q), exact_p);
        if (previous > 0.0)
        {
            EXPECT_NEAR(std::log(previous / error) / std::log(2.0), 4.0, 0.2);
        }
        previous = error;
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
    module_rt::ActualMapDefectSettings aligned = low;
    aligned.midpoint_policy = module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned;
    const auto aligned_step = module_rt::actual_map_defect_step(4, 2, q, lc, model.k, frames, h, aligned);
    EXPECT_LT(aligned_step.endpoint_gram_error, 2e-12);
    EXPECT_GT(aligned_step.iterations, 0);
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

namespace
{
// Reversible engineering stress fixture, not a material or physical-SCF test.
// The public legacy kernel, its equation and its closure tolerance stay fixed.
struct HighGapModel
{
    explicit HighGapModel(const bool shifted = false) : occupied_energy_zero(shifted)
    {
        const double hartree_ev = 2.0 * ModuleBase::Ry_to_eV;
        epsilon = {{-64.02772058 / hartree_ev, 0.51428760 / hartree_ev}};
        if (shifted)
        {
            epsilon[1] -= epsilon[0];
            epsilon[0] = 0.0;
        }
        generator = Matrix(4);
        defect = Matrix(4);
        for (int i = 0; i < 2; ++i)
        {
            kappa[i] = epsilon[i] * epsilon[i] * epsilon[i] / 12.0;
            generator[3 * i] = Complex(0.0, -epsilon[i]);
            defect[3 * i] = Complex(0.0, kappa[i]);
        }
        const Matrix identity{1.0, 0.0, 0.0, 1.0};
        frames.left_root = identity;
        frames.left_inverse_root = identity;
        frames.stage_root = identity;
        frames.stage_inverse_root = identity;
        frames.right_root = identity;
        frames.right_inverse_root = identity;
    }

    Matrix left(const double seed) const
    {
        return {std::sqrt(1.0 - seed * seed), seed};
    }

    // Closed n=2,m=1 tangent operator for K=i diag(kappa):
    // X_ij=i(2s-kappa_i-kappa_j) u_i conj(u_j), u=(l+e)/||l+e||.
    // This uses no private factor/evaluation routine or production linear solve.
    Matrix candidate(const Matrix& l, const Matrix& e, const double h) const
    {
        Complex u0 = l[0] + e[0];
        Complex u1 = l[1] + e[1];
        const double midpoint_norm = std::hypot(std::abs(u0), std::abs(u1));
        if (midpoint_norm <= 1e-12) { throw std::logic_error("Stress oracle has a singular midpoint"); }
        u0 /= midpoint_norm;
        u1 /= midpoint_norm;
        const double p0 = std::norm(u0);
        const double p1 = std::norm(u1);
        const double delta = kappa[1] - kappa[0];
        const Complex diagonal(0.0, 2.0 * delta * p0 * p1);
        const Complex off_diagonal(0.0, delta * (p1 - p0));
        Matrix z{diagonal, off_diagonal * u1 * std::conj(u0),
                 off_diagonal * u0 * std::conj(u1), -diagonal};
        const double h3 = h * h * h;
        for (auto& value : z) { value *= h3; }
        z[0] += Complex(0.0, -h * epsilon[0]);
        z[3] += Complex(0.0, -h * epsilon[1]);
        const Complex a00 = 1.0 - z[0] / 2.0;
        const Complex a10 = -z[1] / 2.0;
        const Complex a01 = -z[2] / 2.0;
        const Complex a11 = 1.0 - z[3] / 2.0;
        const Complex rhs0 = (1.0 + z[0] / 2.0) * l[0] + z[2] * l[1] / 2.0;
        const Complex rhs1 = z[1] * l[0] / 2.0 + (1.0 + z[3] / 2.0) * l[1];
        const Complex determinant = a00 * a11 - a01 * a10;
        Matrix result{(a11 * rhs0 - a01 * rhs1) / determinant,
                      (a00 * rhs1 - a10 * rhs0) / determinant};
        const double magnitude = std::hypot(std::abs(result[0]), std::abs(result[1]));
        for (auto& value : result) { value /= magnitude; }
        return result;
    }

    Complex multiplier(const double h, const double relaxation) const
    {
        const double a = h * h * h * (kappa[1] - kappa[0]) / 2.0;
        const double b = h * epsilon[1] / 2.0;
        const Complex unrelaxed = Complex(0.0, -a) / Complex(1.0, b);
        return 1.0 - relaxation + relaxation * unrelaxed;
    }

    bool occupied_energy_zero;
    std::array<double, 2> epsilon;
    std::array<double, 2> kappa;
    Matrix generator;
    Matrix defect;
    module_rt::ActualMapFrames frames;
};

struct HighGapScalarBranch
{
    Matrix endpoint;
    long double shift = 0.0L;
    long double upper_bound = 0.0L;
    long double derivative_margin = 0.0L;
    long double residual = 0.0L;
    long double residual_scale = 0.0L;
};

HighGapScalarBranch high_gap_scalar_oracle(const HighGapModel& model, const Matrix& l, const double h)
{
    HighGapScalarBranch result;
    const long double p0 = static_cast<long double>(l[0].real()) * l[0].real();
    const long double p1 = static_cast<long double>(l[1].real()) * l[1].real();
    const long double delta = static_cast<long double>(model.kappa[1]) - model.kappa[0];
    const long double c = static_cast<long double>(h * h * h) / 2.0L;
    const long double a0 = static_cast<long double>(h) * model.epsilon[0] / 2.0L;
    const long double a1 = static_cast<long double>(h) * model.epsilon[1] / 2.0L;
    const auto terms = [&](const long double t) -> std::array<long double, 2> {
        const long double b0 = a0 - c * t;
        const long double b1 = a1 + c * (delta - t);
        return {{-t * p0 / (1.0L + b0 * b0),
                  (delta - t) * p1 / (1.0L + b1 * b1)}};
    };
    const auto g = [&](const long double t) {
        const auto value = terms(t);
        return value[0] + value[1];
    };
    if (p1 > 0.0L)
    {
        // Select only the branch continuous from seed=0, s=kappa_occ.
        // General G can have multiple roots; global uniqueness is not assumed.
        const long double maximum_b0 = std::abs(a0) + c * delta;
        const long double ratio_bound = (p1 / p0) * (1.0L + maximum_b0 * maximum_b0);
        result.upper_bound = delta * ratio_bound / (1.0L + ratio_bound);
        const long double occupied_denominator = 1.0L
            + (std::abs(a0) + c * result.upper_bound) * (std::abs(a0) + c * result.upper_bound);
        const long double occupied_slope_lower = p0
            * (1.0L + a0 * a0 - c * c * result.upper_bound * result.upper_bound)
            / (occupied_denominator * occupied_denominator);
        const long double virtual_slope_upper = p1 * c * c * delta * delta;
        result.derivative_margin = occupied_slope_lower - virtual_slope_upper;
        // G'(t)=-sum p_i[1+a_i^2-c^2(kappa_i-s)^2]/(1+b_i^2)^2.
        // The positive margin proves G'<0 on this narrow branch interval.
        if (!(result.derivative_margin > 0.0L && g(0.0L) > 0.0L && g(result.upper_bound) < 0.0L))
        {
            throw std::logic_error("Small-seed stress branch is not independently bracketed and monotone");
        }
        long double low = 0.0L;
        long double high = result.upper_bound;
        for (int iteration = 0; iteration < 320; ++iteration)
        {
            const long double middle = low + (high - low) / 2.0L;
            if (middle == low || middle == high) { break; }
            const long double value = g(middle);
            if (value == 0.0L) { low = middle; high = middle; break; }
            if (value > 0.0L) { low = middle; }
            else { high = middle; }
        }
        result.shift = low + (high - low) / 2.0L;
    }
    // At seed=0 the endpoint root is exact and deliberately trivial.
    const auto value = terms(result.shift);
    result.residual = std::abs(value[0] + value[1]);
    result.residual_scale = std::abs(value[0]) + std::abs(value[1]);
    const std::array<long double, 2> b{{a0 - c * result.shift, a1 + c * (delta - result.shift)}};
    for (int i = 0; i < 2; ++i)
    {
        const long double denominator = 1.0L + b[i] * b[i];
        const Complex phase(static_cast<double>((1.0L - b[i] * b[i]) / denominator),
                            static_cast<double>(-2.0L * b[i] / denominator));
        result.endpoint.push_back(phase * l[i]);
    }
    return result;
}

void check_high_gap_result(const HighGapModel& model, const Matrix& l, const double h,
                           const HighGapScalarBranch& oracle, const module_rt::ActualMapDefectSettings& settings,
                           const module_rt::ActualMapDefectStep& result)
{
    ASSERT_EQ(result.endpoint.size(), 2u);
    // Original solve tolerance is unchanged. Full complex endpoints distinguish
    // scalar branches; every diagonal scalar root has the same populations.
    EXPECT_LE(result.closure_residual, settings.relative_tolerance);
    const double independent_closure = distance(model.candidate(l, result.endpoint, h), result.endpoint);
    EXPECT_LE(independent_closure, settings.relative_tolerance);
    EXPECT_LT(distance(result.endpoint, oracle.endpoint), 4e-12);
    double total_population = 0.0;
    for (int i = 0; i < 2; ++i)
    {
        const double expected = std::norm(l[i]);
        const double actual = std::norm(result.endpoint[i]);
        // Absolute endpoint closure has a seed-dependent relative population
        // resolution. This changes no nonlinear closure or solver threshold.
        const double population_roundoff = 8.0 * settings.relative_tolerance * std::abs(l[i])
            + 8.0 * settings.relative_tolerance * settings.relative_tolerance;
        EXPECT_NEAR(actual, expected, population_roundoff);
        total_population += actual;
    }
    EXPECT_NEAR(total_population, 1.0, 8.0 * std::numeric_limits<double>::epsilon());
    EXPECT_LE(result.endpoint_gram_error, settings.gram_tolerance);
    EXPECT_LE(result.max_cn_backward_error, settings.linear_tolerance);
}

void run_high_gap_case(const HighGapModel& model, const double timestep_fs, const double seed,
                       const module_rt::ActualMapDefectSettings& settings, const bool allow_controlled_failure)
{
    const double h = timestep_fs / ModuleBase::AU_to_FS;
    const Matrix l = model.left(seed);
    const Matrix before(l);
    const auto oracle = high_gap_scalar_oracle(model, l, h);
    try
    {
        const auto result = module_rt::actual_map_defect_step(2, 1, l, model.generator,
            model.defect, model.frames, h, settings);
        if (result.endpoint.size() != 2u)
        {
            ADD_FAILURE() << "High-gap solver returned an invalid endpoint extent";
            return;
        }
        check_high_gap_result(model, l, h, oracle, settings, result);
        std::cout << "high-gap shift_occ=" << model.occupied_energy_zero << " dt_fs=" << timestep_fs
                  << " seed=" << seed << " solver=" << static_cast<int>(settings.solver)
                  << " relaxation=" << settings.relaxation << " outcome=returned_endpoint"
                  << " iterations=" << result.iterations << " closure=" << result.closure_residual
                  << " independent_closure=" << distance(model.candidate(l, result.endpoint, h), result.endpoint)
                  << " endpoint_error=" << distance(result.endpoint, oracle.endpoint)
                  << " virtual_population=" << std::norm(result.endpoint[1])
                  << " mu_abs=" << std::abs(model.multiplier(h, settings.relaxation))
                  << " zero_seed_trivial=" << (seed == 0.0) << '\n';
    }
    catch (const std::runtime_error& failure)
    {
        const bool closure_failure = std::string(failure.what()).find("corrected-endpoint/X closure failed")
            != std::string::npos;
        if (!allow_controlled_failure)
        {
            ADD_FAILURE() << "Unexpected high-gap solve failure: " << failure.what();
        }
        else
        {
            // This expected default-iteration failure is retained as evidence
            // of stiffness, not counted as a repaired or accepted propagation.
            EXPECT_TRUE(closure_failure);
        }
        std::cout << "high-gap shift_occ=" << model.occupied_energy_zero << " dt_fs=" << timestep_fs
                  << " seed=" << seed << " solver=" << static_cast<int>(settings.solver)
                  << " relaxation=" << settings.relaxation << " outcome="
                  << (allow_controlled_failure && closure_failure ? "controlled_nonconvergence" : "unexpected_failure")
                  << " oracle_closure=" << distance(model.candidate(l, oracle.endpoint, h), oracle.endpoint)
                  << " mu_abs=" << std::abs(model.multiplier(h, settings.relaxation))
                  << " error=" << failure.what() << '\n';
    }
    EXPECT_EQ(l, before);
}
}

TEST(ActualMapDefectStep, HighGapImplicitSmallSeedBranchExistsIndependentlyOfIteration)
{
    const std::array<double, 3> seeds{{1e-4, 1e-6, 0.0}};
    const std::array<double, 2> timesteps_fs{{0.01, 0.04}};
    const module_rt::ActualMapDefectSettings unchanged;
    for (const bool shift : {false, true})
    {
        const HighGapModel model(shift);
        for (const double timestep_fs : timesteps_fs)
        {
            const double h = timestep_fs / ModuleBase::AU_to_FS;
            for (const double seed : seeds)
            {
                const Matrix l = model.left(seed);
                const auto oracle = high_gap_scalar_oracle(model, l, h);
                if (seed > 0.0)
                {
                    EXPECT_GT(oracle.shift, 0.0L);
                    EXPECT_LT(oracle.shift, oracle.upper_bound);
                    EXPECT_GT(oracle.derivative_margin, 0.0L);
                    EXPECT_LE(oracle.residual, 128.0L * std::numeric_limits<long double>::epsilon() * oracle.residual_scale);
                }
                else
                {
                    EXPECT_EQ(oracle.shift, 0.0L);
                    EXPECT_EQ(oracle.residual, 0.0L);
                }
                EXPECT_LE(distance(model.candidate(l, oracle.endpoint, h), oracle.endpoint), unchanged.relative_tolerance);
                for (int i = 0; i < 2; ++i)
                {
                    EXPECT_NEAR(std::norm(oracle.endpoint[i]), std::norm(l[i]),
                        8.0 * std::numeric_limits<double>::epsilon() * std::norm(l[i]));
                }
            }
        }
    }
}

TEST(ActualMapDefectStep, HighGapDefaultFailureIsSeparateFromImplicitEndpointExistence)
{
    const std::array<double, 3> seeds{{1e-4, 1e-6, 0.0}};
    const std::array<double, 2> timesteps_fs{{0.01, 0.04}};
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    const HighGapModel absolute_energies;
    const HighGapModel shifted_energies(true);
    EXPECT_DOUBLE_EQ(shifted_energies.epsilon[1], absolute_energies.epsilon[1] - absolute_energies.epsilon[0]);
    for (const auto solver : solvers)
    {
        for (const double timestep_fs : timesteps_fs)
        {
            for (const double seed : seeds)
            {
                module_rt::ActualMapDefectSettings defaults;
                defaults.solver = solver;
                const bool expected_stiffness = timestep_fs == 0.04 && seed > 0.0;
                run_high_gap_case(absolute_energies, timestep_fs, seed, defaults, expected_stiffness);
                // Shifting the energy zero and recomputing F^3/12 defines a
                // different raw map. Compare to its own small-seed branch,
                // never require its endpoint to equal the unshifted endpoint.
                run_high_gap_case(shifted_energies, timestep_fs, seed, defaults, false);
                if (timestep_fs == 0.04)
                {
                    auto damped = defaults;
                    damped.relaxation = 0.15;
                    damped.max_iterations = 512;
                    EXPECT_DOUBLE_EQ(damped.relative_tolerance, defaults.relative_tolerance);
                    run_high_gap_case(absolute_energies, timestep_fs, seed, damped, false);
                }
            }
        }
    }
}

TEST(ActualMapDefectStep, AdaptiveCorrectionLeavesAlreadyClosedMapUnchanged)
{
    const HighGapModel model;
    const Matrix left = model.left(1e-4);
    const double h = 0.04 / ModuleBase::AU_to_FS;
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                              module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        settings.adaptive_correction = true;
        settings.minimum_correction_scale = 0.125;
        settings.maximum_correction_retries = 3;
        const auto result = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, settings);
        EXPECT_LT(result.endpoint_gram_error, 2e-12);
        EXPECT_EQ(result.correction_retries, 0);
        EXPECT_DOUBLE_EQ(result.correction_scale_used, 1.0);
    }
}

TEST(ActualMapDefectStep, HighGapTransverseJacobianExplainsDampingAndEnergyZeroControl)
{
    const double perturbation = 1e-6;
    const std::array<double, 2> timesteps_fs{{0.01, 0.04}};
    for (const bool shift : {false, true})
    {
        const HighGapModel model(shift);
        const Matrix l = model.left(0.0);
        for (const double timestep_fs : timesteps_fs)
        {
            const double h = timestep_fs / ModuleBase::AU_to_FS;
            const auto fixed = high_gap_scalar_oracle(model, l, h).endpoint;
            for (const double relaxation : {0.5, 0.15})
            {
                const Complex expected = model.multiplier(h, relaxation);
                for (const Complex direction : {Complex(1.0, 0.0), Complex(0.0, 1.0)})
                {
                    Matrix plus{fixed[0] * std::sqrt(1.0 - perturbation * perturbation), perturbation * direction};
                    Matrix minus{plus[0], -perturbation * direction};
                    const auto relaxed = [&](const Matrix& endpoint) {
                        const auto next = model.candidate(l, endpoint, h);
                        Matrix mixed(2);
                        for (int i = 0; i < 2; ++i)
                        {
                            mixed[i] = (1.0 - relaxation) * endpoint[i] + relaxation * next[i];
                        }
                        const double magnitude = std::hypot(std::abs(mixed[0]), std::abs(mixed[1]));
                        for (auto& value : mixed) { value /= magnitude; }
                        return mixed;
                    };
                    const Complex measured = (relaxed(plus)[1] - relaxed(minus)[1]) / (2.0 * perturbation * direction);
                    EXPECT_LT(std::abs(measured - expected), 2e-8);
                }
            }
        }
    }
    const HighGapModel model;
    EXPECT_LT(std::abs(model.multiplier(0.01 / ModuleBase::AU_to_FS, 0.5)), 1.0);
    EXPECT_GT(std::abs(model.multiplier(0.04 / ModuleBase::AU_to_FS, 0.5)), 1.3);
    EXPECT_LT(std::abs(model.multiplier(0.04 / ModuleBase::AU_to_FS, 0.15)), 0.95);
    const HighGapModel shifted(true);
    EXPECT_LT(std::abs(shifted.multiplier(0.04 / ModuleBase::AU_to_FS, 0.5)), 0.4);
}

namespace
{
void check_anderson_work(const module_rt::ActualMapDefectStep& result,
                         const module_rt::ActualMapDefectSettings& settings, const int packed)
{
    EXPECT_GE(result.map_evaluations, result.iterations + 1 + result.fresh_closure_failures);
    EXPECT_EQ(result.anderson_attempts, result.anderson_accepted + result.anderson_rejected);
    EXPECT_EQ(result.svd_factorizations, result.anderson_attempts);
    EXPECT_EQ(result.anderson_accepted + result.fallback_steps, result.iterations - 1);
    EXPECT_GE(result.last_svd_rank, 0);
    EXPECT_LE(result.last_svd_rank, std::min(settings.anderson.history_depth, 2 * packed));
    EXPECT_LE(result.history_resets, result.anderson_rejected);
    if (settings.solver == module_rt::ActualMapDefectSolver::DenseReference)
    {
        EXPECT_EQ(result.full_cn_factorizations, 1 + result.map_evaluations);
        EXPECT_EQ(result.small_factorizations, 0);
    }
    else
    {
        EXPECT_EQ(result.full_cn_factorizations, 1);
        EXPECT_EQ(result.small_factorizations, result.map_evaluations);
    }
    EXPECT_EQ(result.root_cholesky_checks, 3);
}

std::array<int, 14> anderson_counters(const module_rt::ActualMapDefectStep& result)
{
    return {{result.iterations, result.full_cn_factorizations, result.small_factorizations,
        result.root_cholesky_checks, result.map_evaluations, result.svd_factorizations,
        result.last_svd_rank, result.anderson_attempts, result.anderson_accepted,
        result.anderson_rejected, result.history_resets, result.damping_backtracks,
        result.fallback_steps, result.fresh_closure_failures}};
}

void print_anderson_work(const module_rt::ActualMapDefectStep& result, const double timestep_fs,
                         const double seed, const module_rt::ActualMapDefectSettings& settings)
{
    std::cout << "high-gap-AA dt_fs=" << timestep_fs << " seed=" << seed
              << " solver=" << static_cast<int>(settings.solver)
              << " inner_solver=" << static_cast<int>(settings.inner_solver)
              << " iterations=" << result.iterations << " map_evaluations=" << result.map_evaluations
              << " svd_factorizations=" << result.svd_factorizations << " svd_rank=" << result.last_svd_rank
              << " aa_attempts=" << result.anderson_attempts << " aa_accepted=" << result.anderson_accepted
              << " aa_rejected=" << result.anderson_rejected << " history_resets=" << result.history_resets
              << " damping_backtracks=" << result.damping_backtracks << " fallback_steps=" << result.fallback_steps
              << " fresh_closure_failures=" << result.fresh_closure_failures
              << " full_cn=" << result.full_cn_factorizations << " small=" << result.small_factorizations
              << " closure=" << result.closure_residual << " zero_seed_trivial=" << (seed == 0.0) << '\n';
}
}

TEST(ActualMapDefectStep, AndersonHighGapSolvesSameImplicitBranchWithUnchangedClosure)
{
    // Equality to this discrete implicit branch establishes nonlinear-solver
    // correctness only; it does not establish continuum or phase accuracy.
    const HighGapModel model;
    const std::array<double, 2> timesteps_fs{{0.01, 0.04}};
    const std::array<double, 3> seeds{{1e-4, 1e-6, 0.0}};
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        for (const double timestep_fs : timesteps_fs)
        {
            const double h = timestep_fs / ModuleBase::AU_to_FS;
            for (const double seed : seeds)
            {
                const Matrix left = model.left(seed);
                const auto oracle = high_gap_scalar_oracle(model, left, h);
                module_rt::ActualMapDefectSettings settings;
                settings.solver = solver;
                settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
                const auto result = module_rt::actual_map_defect_step(2, 1, left, model.generator,
                    model.defect, model.frames, h, settings);
                check_high_gap_result(model, left, h, oracle, settings, result);
                check_anderson_work(result, settings, 2);
                if (seed > 0.0)
                {
                    EXPECT_GT(result.svd_factorizations, 0);
                    EXPECT_GT(result.anderson_accepted, 0);
                    if (timestep_fs == 0.04) { EXPECT_GT(result.damping_backtracks, 0); }
                }
                else
                {
                    // The invariant one-state case cannot demonstrate that
                    // acceleration handles stiffness in a transverse mode.
                    EXPECT_EQ(result.iterations, 1);
                    EXPECT_EQ(result.map_evaluations, 2);
                    EXPECT_EQ(result.svd_factorizations, 0);
                    EXPECT_DOUBLE_EQ(std::norm(result.endpoint[1]), 0.0);
                }
                print_anderson_work(result, timestep_fs, seed, settings);
            }
        }
    }
}

TEST(ActualMapDefectStep, AndersonHistoryAndWorkCountersResetForEveryInvocation)
{
    const HighGapModel model;
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const Matrix left = model.left(1e-4);
    const auto oracle = high_gap_scalar_oracle(model, left, h);
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        const auto first = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, settings);
        const Matrix zero(4);
        const auto raw = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            zero, model.frames, h, settings);
        EXPECT_EQ(raw.iterations, 0);
        EXPECT_EQ(raw.map_evaluations, 0);
        EXPECT_EQ(raw.svd_factorizations, 0);
        EXPECT_EQ(raw.anderson_attempts, 0);
        EXPECT_EQ(raw.history_resets, 0);
        EXPECT_EQ(raw.fresh_closure_failures, 0);
        const auto repeated = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, settings);
        check_high_gap_result(model, left, h, oracle, settings, repeated);
        check_anderson_work(repeated, settings, 2);
        EXPECT_LT(distance(first.endpoint, repeated.endpoint), 2e-14);
        EXPECT_EQ(anderson_counters(first), anderson_counters(repeated));
    }
}

namespace
{
Matrix anderson_frozen_pair_reference()
{
    // Same independent NumPy/LAPACK oracle as FrozenIndependentRawAndCoupledOracle,
    // including its nonidentity/noncommuting endpoint and stage metrics.
    return {
        Complex(0.95533661823472493, 0.00013325805530192447),
        Complex(2.2010389618039472e-05, -7.5623449754223533e-06),
        Complex(0.080204806987061839, 0.28442769966340326),
        Complex(9.5867162970041574e-06, -8.3025030447470553e-06),
        Complex(-2.2701068047571089e-05, -5.2389289024329388e-06),
        Complex(0.87339832936495676, -0.085619901960530223),
        Complex(-4.5602766184118146e-07, -1.4364019144584294e-05),
        Complex(0.4212802210678126, -0.22883960592193864)};
}

Matrix rotate_anderson_occupied_pair(const Matrix& q)
{
    Matrix result(q.size());
    const double factor = 1.0 / std::sqrt(2.0);
    for (int row = 0; row < 4; ++row)
    {
        result[row] = factor * (q[row] + Complex(0.0, 1.0) * q[row + 4]);
        result[row + 4] = factor * (Complex(0.0, 1.0) * q[row] + q[row + 4]);
    }
    return result;
}
}

TEST(ActualMapDefectStep, AndersonMatchesNonorthogonalMultiOccupiedOracleAndUnitaryGauge)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const Matrix reference = anderson_frozen_pair_reference();
    const auto frames = model.frames(0.0, 0.25);
    const Matrix generator = model.generator(frames);
    const Matrix rotated_left = rotate_anderson_occupied_pair(left);
    const Matrix rotated_reference = rotate_anderson_occupied_pair(reference);
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        const auto result = module_rt::actual_map_defect_step(4, 2, left, generator, model.k,
            frames, 0.25, settings);
        const auto rotated = module_rt::actual_map_defect_step(4, 2, rotated_left, generator, model.k,
            frames, 0.25, settings);
        EXPECT_LT(distance(result.endpoint, reference), 3e-13);
        EXPECT_LT(distance(rotated.endpoint, rotated_reference), 5e-13);
        EXPECT_LT(distance(projector(4, 2, result.endpoint), projector(4, 2, rotated.endpoint)), 1e-12);
        EXPECT_LE(result.closure_residual, settings.relative_tolerance * std::sqrt(2.0));
        EXPECT_LE(rotated.closure_residual, settings.relative_tolerance * std::sqrt(2.0));
        EXPECT_LE(result.endpoint_gram_error, settings.gram_tolerance);
        EXPECT_LE(rotated.endpoint_gram_error, settings.gram_tolerance);
        EXPECT_LE(result.max_cn_backward_error, settings.linear_tolerance);
        EXPECT_LE(rotated.max_cn_backward_error, settings.linear_tolerance);
        check_anderson_work(result, settings, 8);
        check_anderson_work(rotated, settings, 8);
        EXPECT_GT(result.svd_factorizations, 0);
        EXPECT_EQ(left, initial_pair());
    }
}

TEST(ActualMapDefectStep, AndersonGuardAndEvaluatedRejectionsHaveDistinctActualMapCosts)
{
    const HighGapModel model;
    const Matrix left = model.left(1e-4);
    const double h = 0.01 / ModuleBase::AU_to_FS;
    const auto oracle = high_gap_scalar_oracle(model, left, h);
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        module_rt::ActualMapDefectSettings guarded;
        guarded.solver = solver;
        guarded.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        guarded.anderson.coefficient_l1_limit = 1e-30;
        const auto guard_result = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, guarded);
        check_high_gap_result(model, left, h, oracle, guarded, guard_result);
        check_anderson_work(guard_result, guarded, 2);
        EXPECT_GT(guard_result.anderson_rejected, 0);
        EXPECT_GT(guard_result.history_resets, 0);
        EXPECT_EQ(guard_result.anderson_accepted, 0);
        EXPECT_EQ(guard_result.damping_backtracks, 0);
        // A rejected coefficient guard has no map call of its own.
        EXPECT_EQ(guard_result.map_evaluations,
            guard_result.iterations + 1 + guard_result.fresh_closure_failures);
        print_anderson_work(guard_result, 0.01, 1e-4, guarded);

        auto evaluated = guarded;
        evaluated.anderson.coefficient_l1_limit = 10.0;
        evaluated.anderson.sufficient_decrease = 0.97;
        const auto evaluated_result = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, evaluated);
        check_high_gap_result(model, left, h, oracle, evaluated, evaluated_result);
        check_anderson_work(evaluated_result, evaluated, 2);
        EXPECT_GT(evaluated_result.anderson_rejected, 0);
        // Here finite proposals are evaluated and rejected by the residual
        // decrease gate. These evaluations must remain in reported map/CN work.
        EXPECT_GT(evaluated_result.map_evaluations, evaluated_result.iterations + 1
            + evaluated_result.fresh_closure_failures + evaluated_result.damping_backtracks);
        print_anderson_work(evaluated_result, 0.01, 1e-4, evaluated);

        module_rt::ActualMapDefectSettings damped;
        damped.solver = solver;
        damped.relaxation = 0.15;
        damped.max_iterations = 512;
        const double stiff_h = 0.04 / ModuleBase::AU_to_FS;
        const auto stiff_oracle = high_gap_scalar_oracle(model, left, stiff_h);
        const auto legacy = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, stiff_h, damped);
        check_high_gap_result(model, left, stiff_h, stiff_oracle, damped, legacy);
        EXPECT_GT(legacy.fresh_closure_failures, 0);
        EXPECT_EQ(legacy.map_evaluations, legacy.iterations + 1 + legacy.fresh_closure_failures);
        EXPECT_EQ(legacy.svd_factorizations, 0);
        EXPECT_EQ(legacy.anderson_attempts, 0);
        print_anderson_work(legacy, 0.04, 1e-4, damped);
    }
}

TEST(ActualMapDefectStep, AndersonRejectsInvalidSafeguardsWithoutActivatingThemInLegacyMode)
{
    const HighGapModel model;
    const Matrix left = model.left(1e-4);
    const double h = 0.01 / ModuleBase::AU_to_FS;
    const auto oracle = high_gap_scalar_oracle(model, left, h);
    const std::array<module_rt::ActualMapDefectSolver, 2> solvers{{
        module_rt::ActualMapDefectSolver::DenseReference, module_rt::ActualMapDefectSolver::LowRank}};
    for (const auto solver : solvers)
    {
        for (int fault = 0; fault < 15; ++fault)
        {
            SCOPED_TRACE(fault);
            module_rt::ActualMapDefectSettings invalid;
            invalid.solver = solver;
            invalid.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
            if (fault == 0) { invalid.inner_solver = static_cast<module_rt::ActualMapDefectInnerSolver>(99); }
            if (fault == 1) { invalid.anderson.history_depth = 0; }
            if (fault == 2) { invalid.anderson.history_depth = 9; }
            if (fault == 3) { invalid.anderson.svd_relative_cutoff = 0.0; }
            if (fault == 4) { invalid.anderson.svd_relative_cutoff = 1.0; }
            if (fault == 5) { invalid.anderson.svd_relative_cutoff = std::numeric_limits<double>::quiet_NaN(); }
            if (fault == 6) { invalid.anderson.coefficient_l1_limit = 0.0; }
            if (fault == 7) { invalid.anderson.coefficient_l1_limit = std::numeric_limits<double>::infinity(); }
            if (fault == 8) { invalid.anderson.step_limit = 0.5; }
            if (fault == 9) { invalid.anderson.step_limit = std::numeric_limits<double>::quiet_NaN(); }
            if (fault == 10) { invalid.anderson.sufficient_decrease = 0.0; }
            if (fault == 11) { invalid.anderson.sufficient_decrease = 1.0; }
            if (fault == 12) { invalid.anderson.sufficient_decrease = std::numeric_limits<double>::infinity(); }
            if (fault == 13) { invalid.anderson.max_backtracks = -1; }
            if (fault == 14) { invalid.anderson.max_backtracks = 31; }
            EXPECT_THROW(module_rt::actual_map_defect_step(2, 1, left, model.generator,
                model.defect, model.frames, h, invalid), std::runtime_error);
        }
        module_rt::ActualMapDefectSettings legacy;
        legacy.solver = solver;
        legacy.anderson.history_depth = 0;
        legacy.anderson.svd_relative_cutoff = std::numeric_limits<double>::quiet_NaN();
        legacy.anderson.max_backtracks = -1;
        const auto result = module_rt::actual_map_defect_step(2, 1, left, model.generator,
            model.defect, model.frames, h, legacy);
        check_high_gap_result(model, left, h, oracle, legacy, result);
        EXPECT_EQ(result.svd_factorizations, 0);
        EXPECT_EQ(result.anderson_attempts, 0);
        EXPECT_EQ(result.history_resets, 0);
        EXPECT_EQ(result.damping_backtracks, 0);
    }
}

TEST(ActualMapProjectionMidpoint, PhaseAlignedRemovesOccupiedUnitaryMismatch)
{
    // Both matrices are already in one orthonormal coefficient frame.  The
    // endpoint is a 90-degree occupied rotation, so a raw orbital chord is
    // representation dependent while the polar-aligned chord returns left.
    const Matrix left{Complex(1.0, 0.0), Complex(0.0, 0.0),
                      Complex(0.0, 0.0), Complex(1.0, 0.0)};
    const Matrix right{Complex(0.0, 0.0), Complex(1.0, 0.0),
                       Complex(-1.0, 0.0), Complex(0.0, 0.0)};
    const auto chord = module_rt::actual_map_projection_midpoint(
        2, 2, left, right, module_rt::ActualMapMidpointPolicy::OrbitalChord, 1.0e-12);
    const auto aligned = module_rt::actual_map_projection_midpoint(
        2, 2, left, right, module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned, 1.0e-12);
    EXPECT_GT(distance(chord, left), 1.0e-3);
    EXPECT_LT(distance(aligned, left), 1.0e-12);
}

TEST(ActualMapProjectionMidpoint, PhaseAlignedRejectsRankDeficientOverlap)
{
    const Matrix left{Complex(1.0, 0.0), Complex(0.0, 0.0),
                      Complex(0.0, 0.0), Complex(1.0, 0.0)};
    const Matrix rank_deficient{Complex(1.0, 0.0), Complex(0.0, 0.0),
                                Complex(1.0, 0.0), Complex(0.0, 0.0)};
    EXPECT_THROW(module_rt::actual_map_projection_midpoint(
                     2, 2, left, rank_deficient,
                     module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned, 1.0e-12),
                 std::runtime_error);
}

TEST(ActualMapCandidateDefect, ConstantEvaluatorPreservesFixedKernelAndCounters)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const Matrix generator = model.generator(frames);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                               module_rt::ActualMapDefectSolver::LowRank})
    {
        for (const auto inner : {module_rt::ActualMapDefectInnerSolver::RelaxedPicard,
                                 module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson})
        {
            for (const auto midpoint : {module_rt::ActualMapMidpointPolicy::OrbitalChord,
                                        module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned})
            {
                module_rt::ActualMapDefectSettings settings;
                settings.solver = solver;
                settings.inner_solver = inner;
                settings.midpoint_policy = midpoint;
                int calls = 0;
                const auto evaluate = [&](const Matrix& cs) {
                    ++calls;
                    EXPECT_EQ(cs.size(), 8u);
                    for (int column = 0; column < 2; ++column)
                    {
                        for (int row = 0; row < 2; ++row)
                        {
                            Complex gram = 0.0;
                            for (int i = 0; i < 4; ++i)
                            {
                                gram += std::conj(cs[i + row * 4]) * cs[i + column * 4];
                            }
                            const double target = row == column ? 1.0 : 0.0;
                            EXPECT_LT(std::abs(gram - target), 2e-12);
                        }
                    }
                    return model.k;
                };
                const auto fixed = module_rt::actual_map_defect_step(
                    4, 2, left, generator, model.k, frames, h, settings);
                const auto dynamic = module_rt::actual_map_defect_step_with_candidate_defect(
                    4, 2, left, generator, evaluate, frames, h, settings);
                EXPECT_LT(distance(fixed.endpoint, dynamic.endpoint), 2e-13);
                EXPECT_EQ(fixed.candidate_defect_evaluations, 0);
                EXPECT_EQ(calls, dynamic.map_evaluations);
                EXPECT_EQ(dynamic.candidate_defect_evaluations, dynamic.map_evaluations);
                EXPECT_GE(calls, 2);
                EXPECT_EQ(dynamic.correction_scale_used, 1.0);
            }
        }
    }
}

TEST(ActualMapCandidateDefect, ZeroEvaluatorStillReevaluatesFreshClosure)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const Matrix generator = model.generator(frames);
    const Matrix zero(16);
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                               module_rt::ActualMapDefectSolver::LowRank})
    {
        for (const auto inner : {module_rt::ActualMapDefectInnerSolver::RelaxedPicard,
                                 module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson})
        {
            module_rt::ActualMapDefectSettings settings;
            settings.solver = solver;
            settings.inner_solver = inner;
            int calls = 0;
            const auto evaluate = [&](const Matrix&) { ++calls; return zero; };
            const auto raw = module_rt::actual_map_defect_step(
                4, 2, left, generator, zero, frames, h, settings);
            const auto dynamic = module_rt::actual_map_defect_step_with_candidate_defect(
                4, 2, left, generator, evaluate, frames, h, settings);
            EXPECT_LT(distance(raw.endpoint, dynamic.endpoint), 2e-13);
            EXPECT_EQ(raw.map_evaluations, 0);
            EXPECT_EQ(dynamic.iterations, 1);
            EXPECT_EQ(calls, 2);
            EXPECT_EQ(dynamic.candidate_defect_evaluations, 2);
            EXPECT_EQ(dynamic.map_evaluations, 2);
        }
    }
}

TEST(ActualMapCandidateDefect, StateDependentEvaluatorUsesTheReturnedCandidateMidpoint)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const Matrix generator = model.generator(frames);
    Matrix dense_endpoint;
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                               module_rt::ActualMapDefectSolver::LowRank})
    {
        module_rt::ActualMapDefectSettings settings;
        settings.solver = solver;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        int calls = 0;
        Matrix first_cs;
        Matrix last_cs;
        Matrix first_k;
        double maximum_change = 0.0;
        const auto evaluate = [&](const Matrix& cs) {
            ++calls;
            const Matrix p = projector(4, 2, cs);
            const double response = 0.2 * p[1].real() + 0.3 * p[8].imag();
            Matrix k = model.k;
            k[2] += Complex(0.0, response);
            k[8] -= Complex(0.0, response);
            if (first_cs.empty()) { first_cs = cs; first_k = k; }
            maximum_change = std::max(maximum_change, distance(first_cs, cs));
            last_cs = cs;
            return k;
        };
        const auto result = module_rt::actual_map_defect_step_with_candidate_defect(
            4, 2, left, generator, evaluate, frames, h, settings);
        const auto frozen = module_rt::actual_map_defect_step(
            4, 2, left, generator, first_k, frames, h, settings);
        const Matrix returned_cs = module_rt::actual_map_projection_midpoint(
            4, 2, left, result.endpoint, settings.midpoint_policy, settings.gram_floor);
        EXPECT_LT(distance(last_cs, returned_cs), 2e-13);
        EXPECT_GT(maximum_change, 1e-8);
        EXPECT_GT(distance(frozen.endpoint, result.endpoint), 1e-9);
        EXPECT_EQ(result.candidate_defect_evaluations, calls);
        EXPECT_EQ(result.candidate_defect_evaluations, result.map_evaluations);
        if (dense_endpoint.empty()) { dense_endpoint = result.endpoint; }
        else { EXPECT_LT(distance(dense_endpoint, result.endpoint), 2e-12); }
    }
}

TEST(ActualMapCandidateDefect, InvalidCallbacksAndFreshThrowsPreserveLibraryInputs)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const Matrix before = left;
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const auto before_frames = frames;
    const Matrix generator = model.generator(frames);
    const Matrix before_generator = generator;
    const Matrix before_k = model.k;
    Matrix nonfinite = model.k;
    nonfinite[3] = std::numeric_limits<double>::quiet_NaN();
    const std::array<module_rt::ActualMapCandidateDefectEvaluator, 4> invalid{{
        module_rt::ActualMapCandidateDefectEvaluator(),
        [](const Matrix&) { return Matrix(15); },
        [nonfinite](const Matrix&) { return nonfinite; },
        [](const Matrix&) -> Matrix { throw std::logic_error("Candidate defect test failure"); }}};
    for (const auto solver : {module_rt::ActualMapDefectSolver::DenseReference,
                               module_rt::ActualMapDefectSolver::LowRank})
    {
        for (const auto inner : {module_rt::ActualMapDefectInnerSolver::RelaxedPicard,
                                 module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson})
        {
            module_rt::ActualMapDefectSettings settings;
            settings.solver = solver;
            settings.inner_solver = inner;
            for (const auto& evaluate : invalid)
            {
                EXPECT_THROW(module_rt::actual_map_defect_step_with_candidate_defect(
                    4, 2, left, generator, evaluate, frames, h, settings), std::exception);
            }
            int calls = 0;
            const auto throws_on_fresh = [&](const Matrix&) -> Matrix {
                ++calls;
                if (calls == 2) { throw std::logic_error("Fresh candidate defect test failure"); }
                return Matrix(16);
            };
            EXPECT_THROW(module_rt::actual_map_defect_step_with_candidate_defect(
                4, 2, left, generator, throws_on_fresh, frames, h, settings), std::logic_error);
            EXPECT_EQ(calls, 2);
            EXPECT_EQ(left, before);
            EXPECT_EQ(generator, before_generator);
            EXPECT_EQ(model.k, before_k);
            EXPECT_EQ(frames.left_root, before_frames.left_root);
            EXPECT_EQ(frames.left_inverse_root, before_frames.left_inverse_root);
            EXPECT_EQ(frames.stage_root, before_frames.stage_root);
            EXPECT_EQ(frames.stage_inverse_root, before_frames.stage_inverse_root);
            EXPECT_EQ(frames.right_root, before_frames.right_root);
            EXPECT_EQ(frames.right_inverse_root, before_frames.right_inverse_root);
        }
    }
}

TEST(ActualMapCandidateDefect, RejectsAdaptiveOrScaledCorrectionBeforeCallingEvaluator)
{
    const Model model(4);
    const Matrix left = initial_pair();
    const double h = 0.25;
    const auto frames = model.frames(0.0, h);
    const Matrix generator = model.generator(frames);
    int calls = 0;
    const auto evaluate = [&](const Matrix&) { ++calls; return model.k; };
    module_rt::ActualMapDefectSettings settings;
    settings.adaptive_correction = true;
    EXPECT_THROW(module_rt::actual_map_defect_step_with_candidate_defect(
        4, 2, left, generator, evaluate, frames, h, settings), std::runtime_error);
    settings.adaptive_correction = false;
    settings.correction_scale = 0.5;
    EXPECT_THROW(module_rt::actual_map_defect_step_with_candidate_defect(
        4, 2, left, generator, evaluate, frames, h, settings), std::runtime_error);
    EXPECT_EQ(calls, 0);
}

namespace
{
Matrix frozen_product(const int rows, const int columns, const int inner, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(rows) * columns);
    for (int col = 0; col < columns; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            for (int k = 0; k < inner; ++k) { out[row + rows * col] += a[row + rows * k] * b[k + inner * col]; }
        }
    }
    return out;
}
Matrix frozen_gram(const int n, const int columns, const Matrix& q)
{
    Matrix out(static_cast<std::size_t>(columns) * columns);
    for (int col = 0; col < columns; ++col)
    {
        for (int row = 0; row < columns; ++row)
        {
            for (int k = 0; k < n; ++k) { out[row + columns * col] += std::conj(q[k + n * row]) * q[k + n * col]; }
        }
    }
    return out;
}
// Independent dense CN: known anti-Hermitian X is supplied by the fixture,
// never reconstructed using production whitening or the Y/Z factors.
Matrix frozen_dense_oracle(const int n, const int columns, const Matrix& x, const double h, const Matrix& left)
{
    Matrix lhs(x);
    Matrix rhs(x);
    for (std::size_t i = 0; i < x.size(); ++i) { lhs[i] *= -h / 2.0; rhs[i] *= h / 2.0; }
    for (int i = 0; i < n; ++i) { lhs[i + n * i] += 1.0; rhs[i + n * i] += 1.0; }
    Matrix result = frozen_product(n, columns, n, rhs, left);
    std::vector<int> pivots(n);
    int info = 0;
    zgesv_(&n, &columns, lhs.data(), &n, pivots.data(), result.data(), &n, &info);
    EXPECT_EQ(info, 0);
    return result;
}
Matrix frozen_full_midpoint()
{
    return {Complex(.6,0), Complex(.08,-.03), Complex(.08,.03), Complex(1.3,0)};
}
Matrix frozen_full_generator()
{
    return {Complex(0,.3), Complex(-.2,.1), Complex(.2,.1), Complex(0,-.4)};
}
}

TEST(GramTangentCayley, ScalarOccupiedPhaseUsesWholeHAndUnnormalizedMidpoint)
{
    const double h = .4;
    const double omega = .7;
    const Matrix q{Complex(.6,0)};
    const Matrix v{Complex(0,.6*omega)};
    const Matrix left{Complex(.8,.2)};
    const Complex expected = (Complex(1,h*omega/2) / Complex(1,-h*omega/2)) * left[0];
    module_rt::GramTangentCayleySettings settings;
    const auto result = module_rt::gram_tangent_cayley_step(1,1,1,left,q,v,h,settings);
    EXPECT_LT(std::abs(result.endpoint[0]-expected), 2e-14);
    EXPECT_GT(result.report.midpoint_gram_deviation, .6);
    EXPECT_EQ(result.report.gram_factorizations, 1);
    EXPECT_EQ(result.report.small_factorizations, 1);
    EXPECT_EQ(result.report.dense_factorizations, 0);
}

TEST(GramTangentCayley, FullOccupiedNonhorizontalMotionPreservesDependentRhsGram)
{
    const Matrix q = frozen_full_midpoint();
    const Matrix x = frozen_full_generator();
    const Matrix v = frozen_product(2,2,2,x,q);
    Matrix left{Complex(.7,.1),Complex(-.2,.4),Complex(.3,-.2),Complex(1.1,0),Complex(1,-.1),Complex(.9,.4)};
    const Matrix old_left = left;
    const Matrix old_q = q;
    const Matrix old_v = v;
    const Matrix gram = frozen_gram(2,3,left);
    for (const double h : {.4,2.7,12.0})
    {
        const Matrix expected = frozen_dense_oracle(2,3,x,h,left);
        for (const auto solver : {module_rt::ActualMapDefectSolver::LowRank,module_rt::ActualMapDefectSolver::DenseReference})
        {
            module_rt::GramTangentCayleySettings settings;
            settings.solver = solver;
            const auto result = module_rt::gram_tangent_cayley_step(2,2,3,left,q,v,h,settings);
            EXPECT_LT(distance(result.endpoint,expected), 2e-12);
            EXPECT_LT(distance(frozen_gram(2,3,result.endpoint),gram), 2e-12);
            EXPECT_LT(result.report.factor_action_residual_absolute, 2e-13);
            EXPECT_LT(result.report.linear_backward_error, 2e-12);
            EXPECT_GT(result.report.midpoint_gram_deviation, .5);
            EXPECT_EQ(result.report.small_factorizations, solver==module_rt::ActualMapDefectSolver::LowRank ? 1:0);
            EXPECT_EQ(result.report.dense_factorizations, solver==module_rt::ActualMapDefectSolver::DenseReference ? 1:0);
        }
    }
    EXPECT_EQ(left,old_left);
    EXPECT_EQ(q,old_q);
    EXPECT_EQ(v,old_v);
}

TEST(GramTangentCayley, PartialOccupiedFactorsMatchKnownDenseGeneratorForMoreRhsThanBasis)
{
    Matrix q(8);
    const Matrix r = frozen_full_midpoint();
    for (int col=0;col<2;++col) { for (int row=0;row<2;++row) { q[row+4*col]=r[row+2*col]; } }
    Matrix x(16);
    x[0]=Complex(0,.3); x[5]=Complex(0,-.2);
    x[1]=Complex(.2,.07); x[4]=-std::conj(x[1]);
    x[2]=Complex(.11,.04); x[8]=-std::conj(x[2]);
    x[7]=Complex(-.08,.03); x[13]=-std::conj(x[7]);
    const Matrix v = frozen_product(4,2,4,x,q);
    Matrix left(20);
    for (int col=0;col<5;++col) { for (int row=0;row<4;++row) { left[row+4*col]=Complex(.1*(row+1)+.03*col,.02*(row-col)); } }
    const Matrix expected = frozen_dense_oracle(4,5,x,4.1,left);
    module_rt::GramTangentCayleySettings settings;
    const auto result = module_rt::gram_tangent_cayley_step(4,2,5,left,q,v,4.1,settings);
    EXPECT_LT(distance(result.endpoint,expected), 3e-12);
    EXPECT_LT(distance(frozen_gram(4,5,result.endpoint),frozen_gram(4,5,left)), 3e-12);
}

TEST(GramTangentCayley, ZeroVelocityStillRequiresFullRankControlsAndFiniteInputs)
{
    const Matrix q = frozen_full_midpoint();
    const Matrix zero(4);
    const Matrix left{Complex(.3,.2),Complex(.2,0),Complex(.1,0),Complex(.8,.1)};
    module_rt::GramTangentCayleySettings settings;
    const auto result=module_rt::gram_tangent_cayley_step(2,2,2,left,q,zero,.4,settings);
    EXPECT_EQ(result.endpoint,left);
    EXPECT_EQ(result.report.small_factorizations,0);
    Matrix singular=q;
    singular[2]=singular[0]; singular[3]=singular[1];
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,left,singular,zero,.4,settings),std::exception);
    for (const double h : {0.0,-.4,std::numeric_limits<double>::quiet_NaN()})
    { EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,left,q,zero,h,settings),std::exception); }
    Matrix bad=q; bad[0]=std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,left,bad,zero,.4,settings),std::exception);
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,50000,left,q,zero,.4,settings),std::exception);
    settings.linear_tolerance=0;
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,left,q,zero,.4,settings),std::exception);
}

TEST(GramTangentCayley, NonTangentAndInvalidSolverAreRejectedWithoutRepair)
{
    const Matrix q=frozen_full_midpoint();
    Matrix omega{Complex(0,.3),Complex(-.2,.1),Complex(.2,.1),Complex(0,-.4)};
    // Q*Omega is not generally tangent when [G,Omega] is nonzero.
    const Matrix bad=frozen_product(2,2,2,q,omega);
    module_rt::GramTangentCayleySettings settings;
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,q,q,bad,.4,settings),std::exception);
    const Matrix v=frozen_product(2,2,2,omega,q);
    settings.solver=static_cast<module_rt::ActualMapDefectSolver>(9);
    EXPECT_THROW(module_rt::gram_tangent_cayley_step(2,2,2,q,q,v,.4,settings),std::exception);
}
