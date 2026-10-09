#include "source_lcao/module_rt/fixed_ion_folding_jet.h"
#include "source_lcao/module_rt/td_folding.h"
#include "source_base/libm/libm.h"
#include "source_base/matrix3.h"
#include "source_lcao/module_rt/metric_root_jet.h"
#include "source_lcao/module_rt/actual_map_defect_jet.h"
#include "source_lcao/module_rt/actual_map_defect_step.h"

#include <gtest/gtest.h>
#include <iomanip>
#include <iostream>
#include <limits>

namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;

template <typename T>
hamilt::HContainer<T> make_blocks(const T& amplitude)
{
    const int row_begins[] = {0, 2};
    const int column_begins[] = {0, 3};
    hamilt::HContainer<T> container(1);
    for (int sign : {-1, 1})
    {
        const int ry = -sign;
        hamilt::AtomPair<T> pair(0, 0, sign, ry, 0, row_begins, column_begins, 1);
        container.insert_pair(pair);
    }
    container.allocate(nullptr, true);
    auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        auto* values = pair.get_HR_values(r.x, r.y, r.z).get_pointer();
        for (int j = 0; j < 6; ++j)
        {
            values[j] = amplitude * static_cast<double>((ir + 1) * (j + 1));
        }
    }
    return container;
}

template <typename T>
std::vector<Complex> native_fold(const hamilt::HContainer<T>& container,
                                 const Vector& k, const ModuleBase::Matrix3& lattice,
                                 double scale, const Vector& a, int layout)
{
    std::map<ModuleBase::Vector3<int>, Complex> phases;
    const auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const auto r = pair.get_R_index(ir);
        const Vector direct(r.x, r.y, r.z);
        const Vector cartesian = direct * lattice * scale;
        const double argument = a * cartesian;
        double sine = 0.0;
        double cosine = 0.0;
        ModuleBase::libm::sincos(argument, &sine, &cosine);
        phases.emplace(r, Complex(cosine, sine));
    }
    std::vector<Complex> matrix(6);
    const int leading_dimension = layout == 0 ? 3 : 2;
    module_rt::folding_HR_td(container, matrix.data(), k, a, phases, leading_dimension, layout);
    return matrix;
}

template <typename T>
void check_reference(const T& amplitude)
{
    auto container = make_blocks(amplitude);
    const Vector k(0.17, -0.09, 0.04);
    const ModuleBase::Matrix3 lattice(1.1, 0.2, 0.0, -0.3, 0.9, 0.1, 0.1, 0.0, 1.4);
    const double scale = 2.7;
    const Vector a(0.23, -0.14, 0.08);
    const Vector e(0.18, 0.07, -0.05);
    const Vector ed(0.11, -0.04, 0.03);
    const Vector edd(-0.06, 0.02, 0.01);
    std::vector<T> source_before;
    const auto& pair = container.get_atom_pair(0);
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const T* pointer = pair.get_pointer(ir);
        source_before.insert(source_before.end(), pointer, pointer + 6);
    }
    const auto original = native_fold(container, k, lattice, scale, a, 0);
    for (int layout : {0, 1})
    {
        const auto jets = module_rt::fixed_ion_folding_jet(container, k, lattice, scale, a, e, ed, edd, 2, 3, layout);
        const auto native = native_fold(container, k, lattice, scale, a, layout);
        for (int j = 0; j < 6; ++j)
        {
            EXPECT_EQ(jets[0][j], native[j]);
        }
        const double h = 0.002;
        std::array<std::vector<Complex>, 5> values;
        for (int n = -2; n <= 2; ++n)
        {
            const double t = n * h;
            const Vector at = a - e * t - ed * (t * t / 2.0) - edd * (t * t * t / 6.0);
            values[n + 2] = native_fold(container, k, lattice, scale, at, layout);
        }
        for (int j = 0; j < 6; ++j)
        {
            const Complex first = (values[0][j] - 8.0 * values[1][j] + 8.0 * values[3][j] - values[4][j]) / (12.0 * h);
            const Complex second = (-values[0][j] + 16.0 * values[1][j] - 30.0 * values[2][j] + 16.0 * values[3][j] - values[4][j]) / (12.0 * h * h);
            const Complex third = (-values[0][j] + 2.0 * values[1][j] - 2.0 * values[3][j] + values[4][j]) / (2.0 * h * h * h);
            EXPECT_NEAR(std::abs(jets[1][j] - first), 0.0, 1e-8);
            EXPECT_NEAR(std::abs(jets[2][j] - second), 0.0, 1e-7);
            EXPECT_NEAR(std::abs(jets[3][j] - third), 0.0, 5e-5);
        }
    }
    EXPECT_EQ(native_fold(container, k, lattice, scale, a, 0), original);
    std::vector<T> source_after;
    for (int ir = 0; ir < pair.get_R_size(); ++ir)
    {
        const T* pointer = pair.get_pointer(ir);
        source_after.insert(source_after.end(), pointer, pointer + 6);
    }
    EXPECT_EQ(source_after, source_before);
}
}

TEST(FixedIonFoldingJet, ComplexRectangularLayoutsAndTimeDifferences)
{
    check_reference(Complex(0.3, -0.2));
}

TEST(FixedIonFoldingJet, RealRectangularLayoutsAndTimeDifferences)
{
    check_reference(0.7);
}

TEST(FixedIonFoldingJet, ZeroFieldHasZeroTimeJets)
{
    auto container = make_blocks(Complex(0.5, 0.2));
    const Vector zero(0.0, 0.0, 0.0);
    const Vector a(0.13, -0.08, 0.01);
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const auto jets = module_rt::fixed_ion_folding_jet(container, zero, lattice, 2.0, a, zero, zero, zero, 2, 3, 0);
    for (int order = 1; order < 4; ++order)
    {
        for (const auto& value : jets[order])
        {
            EXPECT_EQ(value, Complex(0.0, 0.0));
        }
    }
}

TEST(FixedIonFoldingJet, RejectsInvalidInputWithoutChangingSource)
{
    auto container = make_blocks(0.7);
    const Vector zero(0.0, 0.0, 0.0);
    const ModuleBase::Matrix3 lattice(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const auto before = native_fold(container, zero, lattice, 1.0, zero, 0);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 1, 3, 0), std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 2, 3, 2), std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 0.0, zero, zero, zero, zero, 2, 3, 0), std::invalid_argument);
    const double infinity = std::numeric_limits<double>::infinity();
    const Vector bad(infinity, 0.0, 0.0);
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, bad, zero, zero, 2, 3, 0), std::invalid_argument);
    EXPECT_EQ(native_fold(container, zero, lattice, 1.0, zero, 0), before);
    double* values = container.get_atom_pair(0).get_pointer(0);
    const double saved = values[0];
    values[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::fixed_ion_folding_jet(container, zero, lattice, 1.0, zero, zero, zero, zero, 2, 3, 0), std::invalid_argument);
    EXPECT_TRUE(std::isnan(values[0]));
    values[0] = saved;
    EXPECT_EQ(native_fold(container, zero, lattice, 1.0, zero, 0), before);
}

namespace
{
using Matrix = std::vector<Complex>;

Matrix product2(const Matrix& a, const Matrix& b)
{
    Matrix result(4);
    for (int column = 0; column < 2; ++column)
    {
        for (int row = 0; row < 2; ++row)
        {
            for (int inner = 0; inner < 2; ++inner)
            {
                result[row + 2 * column] += a[row + 2 * inner] * b[inner + 2 * column];
            }
        }
    }
    return result;
}

double difference(const Matrix& a, const Matrix& b)
{
    double value = 0.0;
    for (std::size_t j = 0; j < a.size(); ++j)
    {
        value = std::hypot(value, std::abs(a[j] - b[j]));
    }
    return value;
}

Matrix density2(const Matrix& q)
{
    return {q[0] * std::conj(q[0]), q[1] * std::conj(q[0]),
            q[0] * std::conj(q[1]), q[1] * std::conj(q[1])};
}

struct OverlapModel
{
    Vector k;
    ModuleBase::Matrix3 lattice;
    double scale;
    Vector a;
    Vector e;
    Vector ed;
    Vector edd;
    Matrix block;
    hamilt::HContainer<Complex> real_space;

    OverlapModel()
        : k(0.17, -0.09, 0.04),
          lattice(1.1, 0.2, 0.0, -0.3, 0.9, 0.1, 0.1, 0.0, 1.4),
          scale(2.7), a(0.23, -0.14, 0.08), e(0.18, 0.07, -0.05),
          ed(0.11, -0.04, 0.03), edd(-0.06, 0.02, 0.01), real_space(2)
    {
        // Column-major T; every element belongs to a distinct atom pair,
        // including nonzero local row/column offsets. S_R(-R)=T^dagger.
        block = {Complex(0.04, 0.02), Complex(-0.05, 0.04),
                 Complex(0.09, -0.03), Complex(0.03, -0.01)};
        const int begins[] = {0, 1, 2};
        for (int row = 0; row < 2; ++row)
        {
            for (int column = 0; column < 2; ++column)
            {
                for (int sign : {-1, 0, 1})
                {
                    const int ry = -sign;
                    hamilt::AtomPair<Complex> pair(row, column, sign, ry, 0, begins, begins, 2);
                    real_space.insert_pair(pair);
                }
            }
        }
        real_space.allocate(nullptr, true);
        for (int ip = 0; ip < real_space.size_atom_pairs(); ++ip)
        {
            auto& pair = real_space.get_atom_pair(ip);
            const int row = pair.get_atom_i();
            const int column = pair.get_atom_j();
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                const auto r = pair.get_R_index(ir);
                Complex value = 0.0;
                if (r.x == 0 && row == column)
                {
                    value = row == 0 ? 2.2 : 1.7;
                }
                else if (r.x == 1)
                {
                    value = block[row + 2 * column];
                }
                else if (r.x == -1)
                {
                    value = std::conj(block[column + 2 * row]);
                }
                pair.get_pointer(ir)[0] = value;
            }
        }
    }

    Vector potential(double time) const
    {
        return a - e * time - ed * (time * time / 2.0) - edd * (time * time * time / 6.0);
    }

    Matrix exact_overlap(double time) const
    {
        const Vector direct(1.0, -1.0, 0.0);
        const Vector cartesian = direct * lattice * scale;
        const Vector at = potential(time);
        const double angle = 2.0 * std::acos(-1.0) * (k * direct) + at * cartesian;
        const Complex phase = std::exp(Complex(0.0, angle));
        Matrix result = {2.2, 0.0, 0.0, 1.7};
        for (int column = 0; column < 2; ++column)
        {
            for (int row = 0; row < 2; ++row)
            {
                const int index = row + 2 * column;
                result[index] += phase * block[index] + std::conj(phase * block[column + 2 * row]);
            }
        }
        return result;
    }

    Matrix exact_root(double time) const
    {
        // Independent closed-form positive 2x2 Hermitian principal root.
        Matrix s = exact_overlap(time);
        const double determinant = (s[0] * s[3] - s[1] * s[2]).real();
        const double d = std::sqrt(determinant);
        const double denominator = std::sqrt((s[0] + s[3]).real() + 2.0 * d);
        s[0] += d;
        s[3] += d;
        for (auto& value : s)
        {
            value /= denominator;
        }
        return s;
    }

    Matrix inverse(const Matrix& matrix) const
    {
        const Complex determinant = matrix[0] * matrix[3] - matrix[1] * matrix[2];
        Matrix result = {matrix[3], -matrix[1], -matrix[2], matrix[0]};
        for (auto& value : result)
        {
            value /= determinant;
        }
        return result;
    }

    Matrix snapshot() const
    {
        Matrix values;
        for (int ip = 0; ip < real_space.size_atom_pairs(); ++ip)
        {
            const auto& pair = real_space.get_atom_pair(ip);
            for (int ir = 0; ir < pair.get_R_size(); ++ir)
            {
                values.push_back(pair.get_pointer(ir)[0]);
            }
        }
        return values;
    }
};
}

TEST(FixedIonFoldingJet, MultipleOffsetBlocksFeedRootAndDefectJets)
{
    const OverlapModel model;
    const Matrix before = model.snapshot();
    EXPECT_EQ(model.real_space.size_atom_pairs(), 4);
    const auto overlap = module_rt::fixed_ion_folding_jet(model.real_space, model.k, model.lattice,
        model.scale, model.a, model.e, model.ed, model.edd, 2, 2, 1);
    const Matrix exact_s = model.exact_overlap(0.0);
    EXPECT_LT(difference(overlap[0], exact_s), 3e-15);
    const module_rt::MetricRootJetSettings settings;
    const auto roots = module_rt::metric_root_jet(2, overlap, settings);
    const Matrix exact = model.exact_root(0.0);
    EXPECT_LT(difference(roots.derivatives[0], exact), 3e-14);
    const double h = 0.002;
    std::array<Matrix, 5> values;
    for (int n = -2; n <= 2; ++n)
    {
        const double time = n * h;
        values[n + 2] = model.exact_root(time);
    }
    for (int j = 0; j < 4; ++j)
    {
        const Complex first = (values[0][j] - 8.0 * values[1][j] + 8.0 * values[3][j] - values[4][j]) / (12.0 * h);
        const Complex second = (-values[0][j] + 16.0 * values[1][j] - 30.0 * values[2][j] + 16.0 * values[3][j] - values[4][j]) / (12.0 * h * h);
        const Complex third = (-values[0][j] + 2.0 * values[1][j] - 2.0 * values[3][j] + values[4][j]) / (2.0 * h * h * h);
        EXPECT_NEAR(std::abs(roots.derivatives[1][j] - first), 0.0, 2e-10);
        EXPECT_NEAR(std::abs(roots.derivatives[2][j] - second), 0.0, 2e-8);
        EXPECT_NEAR(std::abs(roots.derivatives[3][j] - third), 0.0, 2e-6);
    }
    EXPECT_EQ(roots.eigensolves, 1);
    module_rt::ActualMapJet jet;
    jet.root_derivatives = roots.derivatives;
    jet.inverse_root = roots.inverse_root;
    const Matrix f = {Complex(0.0, -0.4), 0.0, 0.0, Complex(0.0, -1.3)};
    const Matrix zero(4);
    jet.physical_derivatives = {{f, zero, zero}};
    const Matrix left = product2(roots.inverse_root, f);
    jet.coefficient_generator = product2(left, roots.derivatives[0]);
    const Matrix connection = product2(roots.inverse_root, roots.derivatives[1]);
    for (int j = 0; j < 4; ++j)
    {
        jet.coefficient_generator[j] -= connection[j];
    }
    // This experiment explicitly freezes the true-midpoint coefficient
    // stage L0; L2=0 is NOT production arithmetic-H/S endpoint averaging.
    jet.stage_quadratic_coefficient = zero;
    const auto defect = module_rt::actual_map_defect_jet(2, jet, 1e-10);
    EXPECT_LT(defect.first_residual, 3e-13);
    EXPECT_LT(defect.second_residual, 3e-13);
    auto mistimed = jet;
    mistimed.root_derivatives[1] = zero;
    EXPECT_THROW(module_rt::actual_map_defect_jet(2, mistimed, 1e-10), std::runtime_error);
    std::array<double, 3> raw_errors;
    std::array<double, 3> corrected_errors;
    int index = 0;
    for (double dt : {0.16, 0.08, 0.04})
    {
        module_rt::ActualMapFrames frames;
        const double half = dt / 2.0;
        const double minus_half = -half;
        frames.left_root = model.exact_root(minus_half);
        frames.left_inverse_root = model.inverse(frames.left_root);
        frames.right_root = model.exact_root(half);
        frames.right_inverse_root = model.inverse(frames.right_root);
        frames.stage_root = roots.derivatives[0];
        frames.stage_inverse_root = roots.inverse_root;
        const double amplitude = 1.0 / std::sqrt(2.0);
        const Matrix qleft = {amplitude * std::exp(Complex(0.0, 0.4 * half)),
                              amplitude * std::exp(Complex(0.0, 1.3 * half))};
        const Matrix qexact = {amplitude * std::exp(Complex(0.0, -0.4 * half)),
                               amplitude * std::exp(Complex(0.0, -1.3 * half))};
        module_rt::ActualMapDefectSettings control;
        const auto raw = module_rt::actual_map_defect_step(2, 1, qleft, jet.coefficient_generator, zero, frames, dt, control);
        const auto corrected = module_rt::actual_map_defect_step(2, 1, qleft, jet.coefficient_generator, defect.defect, frames, dt, control);
        control.solver = module_rt::ActualMapDefectSolver::LowRank;
        const auto thin = module_rt::actual_map_defect_step(2, 1, qleft, jet.coefficient_generator, defect.defect, frames, dt, control);
        const Matrix reference_density = density2(qexact);
        const Matrix raw_density = density2(raw.endpoint);
        const Matrix corrected_density = density2(corrected.endpoint);
        const Matrix thin_density = density2(thin.endpoint);
        raw_errors[index] = difference(raw_density, reference_density);
        corrected_errors[index] = difference(corrected_density, reference_density);
        std::cout << std::scientific << std::setprecision(12)
                  << "[OVERLAP_PIPELINE] h=" << dt
                  << " raw_density_error=" << raw_errors[index]
                  << " corrected_density_error=" << corrected_errors[index]
                  << " closure=" << corrected.closure_residual << std::endl;
        EXPECT_LT(difference(corrected_density, thin_density), 3e-14);
        EXPECT_LT(corrected.closure_residual, 1e-12);
        EXPECT_LT(corrected.endpoint_gram_error, 1e-12);
        EXPECT_LT(corrected.max_cn_backward_error, 1e-12);
        EXPECT_EQ(thin.full_cn_factorizations, 1);
        ++index;
    }
    for (int j = 0; j < 2; ++j)
    {
        const double raw_ratio = raw_errors[j] / raw_errors[j + 1];
        const double corrected_ratio = corrected_errors[j] / corrected_errors[j + 1];
        EXPECT_GT(raw_ratio, 7.0);
        EXPECT_LT(raw_ratio, 9.0);
        EXPECT_GT(corrected_ratio, 25.0);
        EXPECT_LT(corrected_ratio, 40.0);
    }
    EXPECT_EQ(model.snapshot(), before);
}

TEST(FixedIonFoldingJet, MissingConjugateOverlapIsRejectedByRootGate)
{
    OverlapModel model;
    auto& pair = model.real_space.get_atom_pair(0);
    pair.get_pointer(0)[0] += Complex(0.0, 0.2);
    const Matrix before = model.snapshot();
    const auto overlap = module_rt::fixed_ion_folding_jet(model.real_space, model.k, model.lattice,
        model.scale, model.a, model.e, model.ed, model.edd, 2, 2, 1);
    const module_rt::MetricRootJetSettings settings;
    EXPECT_THROW(module_rt::metric_root_jet(2, overlap, settings), std::runtime_error);
    EXPECT_EQ(model.snapshot(), before);
}
