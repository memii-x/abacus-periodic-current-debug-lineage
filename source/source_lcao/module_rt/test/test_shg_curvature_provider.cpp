#include "../shg_curvature_provider.h"
#include "../accepted_curvature_time_folding.h"
#include "../output_density_h_probe.h"
#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Container = hamilt::HContainer<Complex>;
using RealContainer = hamilt::HContainer<double>;
using Matrix = std::array<Complex, 4>;
using Vector = ModuleBase::Vector3<double>;

Matrix adjoint(const Matrix& value)
{
    return {{std::conj(value[0]), std::conj(value[2]),
             std::conj(value[1]), std::conj(value[3])}};
}

struct AnalyticModel
{
    bool real = false;
    bool nonmetric_connection = false;
    double base_time = 0.3;
    double h = 0.2;
    double lattice_scale = 1.7;

    Matrix overlap(const int translation) const
    {
        Matrix result;
        if (translation == 0)
        {
            result = {{Complex(1.4, 0.0), Complex(0.11, 0.03),
                       Complex(0.11, -0.03), Complex(1.1, 0.0)}};
        }
        else
        {
            result = {{Complex(0.025, 0.008), Complex(0.012, -0.003),
                       Complex(-0.007, 0.004), Complex(0.018, -0.006)}};
            if (translation < 0) { result = adjoint(result); }
        }
        if (real)
        {
            for (auto& value : result) { value = Complex(value.real(), 0.0); }
        }
        return result;
    }

    Matrix coefficient(const int degree, const int translation) const
    {
        const double scales[] = {0.3, 0.17, -0.06, 0.025};
        Matrix result;
        if (translation == 0)
        {
            result = {{Complex(1.5, 0.0), Complex(0.12, 0.07),
                       Complex(0.12, -0.07), Complex(0.9, 0.0)}};
        }
        else
        {
            result = {{Complex(0.1, 0.03), Complex(-0.07, 0.02),
                       Complex(0.04, -0.05), Complex(0.08, -0.01)}};
            if (translation < 0) { result = adjoint(result); }
        }
        for (auto& value : result)
        {
            value *= scales[degree];
            if (real) { value = Complex(value.real(), 0.0); }
        }
        return result;
    }

    Matrix hbar(const double time, const int translation, const int derivative) const
    {
        Matrix result{};
        for (int degree = derivative; degree < 4; ++degree)
        {
            double factor = 1.0;
            for (int j = 0; j < derivative; ++j) { factor *= degree - j; }
            factor *= std::pow(time, degree - derivative);
            const auto values = coefficient(degree, translation);
            for (int i = 0; i < 4; ++i) { result[i] += factor * values[i]; }
        }
        return result;
    }

    Matrix connection(const int direction, const int translation) const
    {
        const double scale = 0.05 * (direction + 1);
        Matrix result;
        if (translation == 0)
        {
            result = {{Complex(0.7, 0.0), Complex(-0.08, 0.03),
                       Complex(-0.08, -0.03), Complex(0.4, 0.0)}};
        }
        else
        {
            result = {{Complex(0.13, -0.02), Complex(0.04, 0.03),
                       Complex(-0.02, 0.01), Complex(0.09, 0.015)}};
            if (translation < 0) { result = adjoint(result); }
        }
        const auto s = overlap(translation);
        const double displacement = direction == 0 ? lattice_scale * translation : 0.0;
        for (int i = 0; i < 4; ++i)
        {
            result[i] *= scale;
            if (real) { result[i] = Complex(result[i].real(), 0.0); }
            result[i] -= 0.5 * displacement * s[i];
        }
        if (nonmetric_connection && direction == 1 && translation == 0)
        {
            // Deliberately violate the metric-connection identity: a provider
            // must preserve the measured source, never silently project it.
            result[1] += Complex(0.025, 0.009);
        }
        return result;
    }

    Vector field(const double time, const int derivative) const
    {
        const double amplitude[] = {0.08, -0.03, 0.025};
        const double rate[] = {1.4, 0.9, 1.8};
        const double center[] = {0.6, 0.8, 0.7};
        Vector result;
        for (int direction = 0; direction < 3; ++direction)
        {
            const double k = rate[direction];
            const double x = k * (time - center[direction]);
            const double tail = 0.5 * std::erfc(k * center[direction]);
            const double norm = 1.0 - tail;
            if (derivative == 0)
            {
                result[direction] = amplitude[direction] * (0.5 * std::erfc(-x) - tail) / norm;
            }
            else if (derivative == 1)
            {
                result[direction] = amplitude[direction] * k * std::exp(-x * x)
                    / (std::sqrt(ModuleBase::PI) * norm);
            }
            else
            {
                result[direction] = -2.0 * amplitude[direction] * k * k * k
                    * (time - center[direction]) * std::exp(-x * x)
                    / (std::sqrt(ModuleBase::PI) * norm);
            }
        }
        return result;
    }

    Vector potential(const double time) const
    {
        const double amplitude[] = {0.08, -0.03, 0.025};
        const double rate[] = {1.4, 0.9, 1.8};
        const double center[] = {0.6, 0.8, 0.7};
        Vector result(0.1, -0.2, 0.03);
        for (int direction = 0; direction < 3; ++direction)
        {
            const double k = rate[direction];
            const double c = center[direction];
            const double tail = 0.5 * std::erfc(k * c);
            const auto primitive = [k, c, tail](const double t) {
                const double x = k * (t - c);
                return 0.5 * ((t - c) * std::erfc(-x)
                    + std::exp(-x * x) / (k * std::sqrt(ModuleBase::PI))) - tail * t;
            };
            result[direction] -= amplitude[direction] * (primitive(time) - primitive(0.0)) / (1.0 - tail);
        }
        return result;
    }

    Matrix hamiltonian_ha(const double time, const int translation, const int derivative) const
    {
        auto result = hbar(time, translation, derivative);
        const auto e = field(time, derivative);
        for (int direction = 0; direction < 3; ++direction)
        {
            const auto d = connection(direction, translation);
            for (int i = 0; i < 4; ++i) { result[i] += e[direction] * d[i]; }
        }
        return result;
    }
};

template <typename T, typename Function>
hamilt::HContainer<T> make_container(const Function& values, const bool reversed)
{
    const int begins[] = {0, 2};
    const std::array<int, 3> standard{{0, 1, -1}};
    const std::array<int, 3> reverse{{-1, 1, 0}};
    const auto& order = reversed ? reverse : standard;
    hamilt::HContainer<T> result(1);
    hamilt::AtomPair<T> pair(0, 0, order[0], 0, 0, begins, begins, 1);
    for (int i = 1; i < 3; ++i) { pair.get_HR_values(order[i], 0, 0); }
    result.insert_pair(pair);
    result.allocate(nullptr, true);
    for (const int r : standard)
    {
        const auto matrix = values(r);
        auto* target = result.find_matrix(0, 0, ModuleBase::Vector3<int>(r, 0, 0))->get_pointer();
        for (int i = 0; i < 4; ++i) { target[i] = matrix[i]; }
    }
    return result;
}

std::vector<Complex> snapshot(const Container& source)
{
    std::vector<Complex> result;
    for (const int r : {0, 1, -1})
    {
        const auto* block = source.find_matrix(0, 0, ModuleBase::Vector3<int>(r, 0, 0));
        if (block == nullptr) { throw std::logic_error("Missing test block"); }
        result.insert(result.end(), block->get_pointer(), block->get_pointer() + 4);
    }
    return result;
}

double distance(const std::vector<Complex>& first, const std::vector<Complex>& second)
{
    if (first.size() != second.size()) { throw std::logic_error("Reference shape mismatch"); }
    double result = 0.0;
    for (std::size_t i = 0; i < first.size(); ++i) { result = std::hypot(result, std::abs(first[i] - second[i])); }
    return result;
}

module_rt::CurvatureHistoryStamp stamp(const AnalyticModel& model, const int step)
{
    module_rt::CurvatureHistoryStamp result;
    result.electronic_step = step;
    result.source_version = step + 1;
    result.frame_epoch = 7;
    result.time = model.base_time + step * model.h;
    result.timestep = model.h;
    result.identity = {37, 2, 3};
    return result;
}

module_rt::CurvatureAcceptance accepted(const double closure)
{
    // Analytic fixture data are exact by construction. These explicit values
    // test the evidence contract; they are not estimates for a material SCF.
    module_rt::CurvatureAcceptance result;
    result.physical_scf_converged = true;
    result.h_closure_residual = closure;
    result.h_closure_limit = 1.0;
    result.h_error_bound = 1e-20;
    result.h_error_budget = 1e-12;
    return result;
}

module_rt::MeasuredCurvatureAcceptance measured(const AnalyticModel& model, const int step, const double closure)
{
    module_rt::MeasuredCurvatureAcceptance result;
    result.physical_scf_converged = true;
    result.independent_output_h_measured = true;
    result.electronic_step = step;
    result.scf_iteration = 2;
    result.source_version = stamp(model, step).source_version;
    result.h_closure_residual = closure;
    result.h_closure_limit = 1.0;
    return result;
}

module_rt::CurvatureTrialEvidence trial_evidence()
{
    module_rt::CurvatureTrialEvidence result;
    result.h_closure_measured = true;
    result.h_closure_residual = 0.0;
    result.h_closure_limit = 1.0;
    result.h_error_bound_measured = true;
    result.h_error_bound = 1e-20;
    result.h_error_budget = 1e-12;
    return result;
}

module_rt::ShgCurvatureMidpoint midpoint(const AnalyticModel& model, const int step)
{
    module_rt::ShgCurvatureMidpoint result;
    result.time_ha = model.base_time + (step - 0.5) * model.h;
    result.vector_potential = model.potential(result.time_ha);
    result.electric_field = model.field(result.time_ha, 0);
    result.field_derivative = model.field(result.time_ha, 1);
    result.field_second_derivative = model.field(result.time_ha, 2);
    return result;
}

module_rt::OutputDensityHResidual residual(const AnalyticModel& model, const int step,
                                          const Container& trial, const bool reversed)
{
    (void)model;
    const auto delta = [step](const int r) {
        const double value = 0.013 * (1.0 + r * r) + 0.001 * step;
        return std::array<double, 4>{{value, value + 0.002, value + 0.002, value + 0.004}};
    };
    module_rt::OutputDensityHResidual result;
    auto matrix = make_container<double>(delta, reversed);
    result.delta_hr_ry.reset(new RealContainer(std::move(matrix)));
    result.available = true;
    result.step = step;
    result.iteration = 2;
    for (int i = 0; i < result.delta_hr_ry->get_nnr(); ++i)
    {
        result.delta_hr_fro_ry = std::hypot(result.delta_hr_fro_ry, result.delta_hr_ry->get_wrapper()[i]);
    }
    const auto values = snapshot(trial);
    for (const auto& value : values) { result.trial_hr_fro_ry = std::hypot(result.trial_hr_fro_ry, std::abs(value)); }
    result.normalized_residual = result.delta_hr_fro_ry / std::max(1.0, result.trial_hr_fro_ry);
    return result;
}

Container trial_hamiltonian(const AnalyticModel& model, const int step, const bool with_delta,
                            const bool reversed)
{
    const double time = stamp(model, step).time;
    const auto values = [&model, time, step, with_delta](const int r) {
        auto matrix = model.hamiltonian_ha(time, r, 0);
        for (int i = 0; i < 4; ++i)
        {
            matrix[i] *= 2.0;
            if (with_delta)
            {
                const int row = i / 2;
                const int column = i % 2;
                matrix[i] -= 0.013 * (1.0 + r * r) + 0.001 * step + 0.002 * (row + column);
            }
        }
        return matrix;
    };
    return make_container<Complex>(values, reversed);
}

struct Fixture
{
    explicit Fixture(const AnalyticModel& selected = AnalyticModel()) : model(selected)
    {
        const auto s = [this](const int r) { return model.overlap(r); };
        auto matrix = make_container<Complex>(s, false);
        overlap.reset(new Container(std::move(matrix)));
        for (int direction = 0; direction < 3; ++direction)
        {
            const auto d = [this, direction](const int r) { return model.connection(direction, r); };
            auto value = make_container<Complex>(d, direction == 1);
            connection[direction].reset(new Container(std::move(value)));
        }
        const std::array<const Container*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
        history.reset(new module_rt::ShgCurvatureHistory(view, *overlap));
    }

    void append(const int step)
    {
        auto h = trial_hamiltonian(model, step, true, step % 2 == 1);
        auto delta = residual(model, step, h, step % 2 == 0);
        const auto original_h = snapshot(h);
        const auto* delta_pointer = delta.delta_hr_ry->get_wrapper();
        const std::vector<double> original_delta(delta_pointer,
            delta_pointer + delta.delta_hr_ry->get_nnr());
        const auto node = stamp(model, step);
        const auto e = model.field(node.time, 0);
        const auto evidence = accepted(delta.normalized_residual);
        history->append_output(h, *overlap, delta, e, node, 2, evidence);
        EXPECT_EQ(snapshot(h), original_h);
        EXPECT_TRUE(delta.available);
        EXPECT_EQ(delta.delta_hr_ry->get_wrapper(), delta_pointer);
        for (int i = 0; i < delta.delta_hr_ry->get_nnr(); ++i)
        {
            EXPECT_DOUBLE_EQ(delta.delta_hr_ry->get_wrapper()[i], original_delta[i]);
        }
    }

    module_rt::AcceptedCurvatureFoldedJets fold(const int step, const bool reversed) const
    {
        auto h = trial_hamiltonian(model, step, false, reversed);
        const auto node = stamp(model, step);
        const auto e = model.field(node.time, 0);
        const auto evidence = trial_evidence();
        const auto mid = midpoint(model, step);
        const Vector k(0.11, -0.2, 0.05);
        ModuleBase::Matrix3 lattice;
        lattice.Identity();
        const auto original = snapshot(h);
        auto result = history->fold_trial(h, *overlap, e, node, evidence, k, lattice,
            model.lattice_scale, mid, 2, 2, 1);
        EXPECT_EQ(snapshot(h), original);
        return result;
    }

    void append_exploratory(const int step)
    {
        auto h = trial_hamiltonian(model, step, true, step % 2 == 1);
        auto delta = residual(model, step, h, step % 2 == 0);
        const auto original_h = snapshot(h);
        const auto node = stamp(model, step);
        const auto evidence = measured(model, step, delta.normalized_residual);
        history->append_output_exploratory(h, *overlap, delta, model.field(node.time, 0), node, 2, evidence);
        EXPECT_EQ(snapshot(h), original_h);
        EXPECT_TRUE(delta.available);
    }

    module_rt::AcceptedCurvatureFoldedJets fold_exploratory(const int step, const bool reversed) const
    {
        auto h = trial_hamiltonian(model, step, false, reversed);
        const auto node = stamp(model, step);
        const auto mid = midpoint(model, step);
        const Vector k(0.11, -0.2, 0.05);
        ModuleBase::Matrix3 lattice;
        lattice.Identity();
        const auto original_h = snapshot(h);
        auto result = history->fold_exploratory(h, *overlap, model.field(node.time, 0), node,
            k, lattice, model.lattice_scale, mid, 2, 2, 1);
        EXPECT_EQ(snapshot(h), original_h);
        return result;
    }

    AnalyticModel model;
    std::unique_ptr<Container> overlap;
    std::array<std::unique_ptr<Container>, 3> connection;
    std::unique_ptr<module_rt::ShgCurvatureHistory> history;
};

module_rt::AcceptedCurvatureFoldedJets oracle(const AnalyticModel& model, const int step)
{
    module_rt::AcceptedCurvatureFoldedJets result;
    const auto mid = midpoint(model, step);
    for (auto& values : result.hamiltonian.total_derivatives) { values.resize(4); }
    for (auto& values : result.overlap.total_derivatives) { values.resize(4); }
    result.overlap_third.third_derivative.resize(4);
    result.hamiltonian.fixed_phase_second_derivative.resize(4);
    result.hamiltonian.phase_shift.resize(4);
    result.overlap.fixed_phase_second_derivative.resize(4);
    result.overlap.phase_shift.resize(4);
    const Complex minus_i(0.0, -1.0);
    for (const int r : {0, 1, -1})
    {
        const double displacement = model.lattice_scale * r;
        const double angle = ModuleBase::TWO_PI * 0.11 * r + mid.vector_potential.x * displacement;
        const Complex phase = std::polar(1.0, angle);
        const double omega = mid.electric_field.x * displacement;
        const double omega_dot = mid.field_derivative.x * displacement;
        const double omega_second = mid.field_second_derivative.x * displacement;
        const Complex first_phase = minus_i * omega;
        const Complex second_phase(-omega * omega, -omega_dot);
        const Complex third_phase(-3.0 * omega * omega_dot, omega * omega * omega - omega_second);
        const auto s = model.overlap(r);
        const auto h0 = model.hamiltonian_ha(mid.time_ha, r, 0);
        const auto h1 = model.hamiltonian_ha(mid.time_ha, r, 1);
        const auto h2 = model.hamiltonian_ha(mid.time_ha, r, 2);
        for (int row = 0; row < 2; ++row)
        {
            for (int column = 0; column < 2; ++column)
            {
                const int index = row * 2 + column;
                const int folded = column * 2 + row;
                result.hamiltonian.total_derivatives[0][folded] += phase * h0[index];
                result.hamiltonian.total_derivatives[1][folded] += phase * (h1[index] + first_phase * h0[index]);
                result.hamiltonian.total_derivatives[2][folded]
                    += phase * (h2[index] + 2.0 * first_phase * h1[index] + second_phase * h0[index]);
                result.hamiltonian.fixed_phase_second_derivative[folded] += phase * h2[index];
                result.hamiltonian.phase_shift[folded] += Complex(0.0, omega_dot) * phase * h0[index];
                result.overlap.total_derivatives[0][folded] += phase * s[index];
                result.overlap.total_derivatives[1][folded] += phase * first_phase * s[index];
                result.overlap.total_derivatives[2][folded] += phase * second_phase * s[index];
                result.overlap_third.third_derivative[folded] += phase * third_phase * s[index];
                result.overlap.phase_shift[folded] += Complex(0.0, omega_dot) * phase * s[index];
            }
        }
    }
    return result;
}

void expect_jets(const module_rt::AcceptedCurvatureFoldedJets& actual,
                 const module_rt::AcceptedCurvatureFoldedJets& expected)
{
    for (int derivative = 0; derivative < 3; ++derivative)
    {
        EXPECT_LT(distance(actual.hamiltonian.total_derivatives[derivative],
                           expected.hamiltonian.total_derivatives[derivative]), 3e-12);
        EXPECT_LT(distance(actual.overlap.total_derivatives[derivative],
                           expected.overlap.total_derivatives[derivative]), 3e-13);
    }
    EXPECT_LT(distance(actual.overlap_third.third_derivative, expected.overlap_third.third_derivative), 3e-13);
    EXPECT_LT(distance(actual.hamiltonian.fixed_phase_second_derivative,
                       expected.hamiltonian.fixed_phase_second_derivative), 3e-12);
    EXPECT_LT(distance(actual.hamiltonian.phase_shift, expected.hamiltonian.phase_shift), 3e-13);
    EXPECT_LT(distance(actual.overlap.phase_shift, expected.overlap.phase_shift), 3e-13);
    for (const auto& value : actual.overlap.fixed_phase_second_derivative) { EXPECT_EQ(value, Complex(0.0, 0.0)); }
    EXPECT_TRUE(actual.hamiltonian_third.third_derivative.empty());
}
}

TEST(ShgCurvatureProvider, RemovesEndpointConnectionAndRestoresAnalyticErfJets)
{
    Fixture fixture;
    for (int step = 0; step < 3; ++step) { fixture.append(step); }
    const auto before = fixture.history->copy_reduced_hamiltonian(0);
    const auto preserved = snapshot(*before);
    const auto source_overlap = snapshot(*fixture.overlap);
    std::array<std::vector<Complex>, 3> source_connection;
    for (int direction = 0; direction < 3; ++direction) { source_connection[direction] = snapshot(*fixture.connection[direction]); }
    const auto actual = fixture.fold(3, true);
    const auto expected = oracle(fixture.model, 3);
    expect_jets(actual, expected);
    expect_jets(fixture.fold(3, false), expected);
    EXPECT_EQ(fixture.history->size(), 3u);
    EXPECT_EQ(fixture.history->stamp(0).electronic_step, 2);
    EXPECT_EQ(fixture.history->acceptance(0).h_error_bound, 1e-20);
    const auto after = fixture.history->copy_reduced_hamiltonian(0);
    EXPECT_EQ(snapshot(*after), preserved);
    EXPECT_EQ(snapshot(*fixture.overlap), source_overlap);
    for (int direction = 0; direction < 3; ++direction) { EXPECT_EQ(snapshot(*fixture.connection[direction]), source_connection[direction]); }
    const double time = stamp(fixture.model, 2).time;
    const auto exact_values = [&fixture, time](const int r) { return fixture.model.hbar(time, r, 0); };
    const auto exact = make_container<Complex>(exact_values, true);
    EXPECT_LT(distance(snapshot(*after), snapshot(exact)), 2e-14);

    // A full-H finite difference is a distinct, incorrect derivative provider:
    // the erf field is not the cubic polynomial interpolated by the stencil.
    const double weights[] = {3.0, -7.0, 5.0, -1.0};
    std::vector<Complex> wrong_second(4);
    const auto mid = midpoint(fixture.model, 3);
    for (const int r : {0, 1, -1})
    {
        Matrix derivative{};
        for (int node = 0; node < 4; ++node)
        {
            const double node_time = stamp(fixture.model, 3 - node).time;
            const auto h = fixture.model.hamiltonian_ha(node_time, r, 0);
            for (int i = 0; i < 4; ++i)
            {
                derivative[i] += weights[node] * h[i] / (2.0 * fixture.model.h * fixture.model.h);
            }
        }
        const double angle = ModuleBase::TWO_PI * 0.11 * r + mid.vector_potential.x * fixture.model.lattice_scale * r;
        const auto phase = std::polar(1.0, angle);
        for (int row = 0; row < 2; ++row)
        {
            for (int column = 0; column < 2; ++column)
            {
                wrong_second[column * 2 + row] += phase * derivative[row * 2 + column];
            }
        }
    }
    EXPECT_GT(distance(wrong_second, expected.hamiltonian.fixed_phase_second_derivative), 1e-5);
}

TEST(ShgCurvatureProvider, AcceptedOnlyRollingHistoryAndOwnedFrameSurviveCallerChanges)
{
    Fixture fixture;
    for (int step = 0; step < 5; ++step) { fixture.append(step); }
    ASSERT_EQ(fixture.history->size(), 3u);
    EXPECT_EQ(fixture.history->stamp(0).electronic_step, 4);
    EXPECT_EQ(fixture.history->stamp(2).electronic_step, 2);
    auto copied = fixture.history->copy_reduced_hamiltonian(0);
    const auto preserved = snapshot(*copied);
    copied->set_zero();
    const auto fresh = fixture.history->copy_reduced_hamiltonian(0);
    EXPECT_EQ(snapshot(*fresh), preserved);
    for (auto& matrix : fixture.connection) { matrix->set_zero(); }
    // The constructor captured its own immutable D matrices.
    expect_jets(fixture.fold(5, true), oracle(fixture.model, 5));
    fixture.history->reset();
    EXPECT_EQ(fixture.history->size(), 0u);
    EXPECT_THROW(fixture.fold(5, false), std::invalid_argument);
    fixture.append(8);
    EXPECT_EQ(fixture.history->size(), 1u);
}

TEST(ShgCurvatureProvider, PreservesMeasuredConnectionInsteadOfProjectingMetricResidual)
{
    AnalyticModel model;
    model.nonmetric_connection = true;
    Fixture fixture(model);
    for (int step = 0; step < 3; ++step) { fixture.append(step); }
    const auto actual = fixture.fold(3, true);
    const auto expected = oracle(model, 3);
    expect_jets(actual, expected);
    model.nonmetric_connection = false;
    const auto projected = oracle(model, 3);
    EXPECT_GT(distance(expected.hamiltonian.total_derivatives[0],
                       projected.hamiltonian.total_derivatives[0]), 1e-5);
}

TEST(ShgCurvatureProvider, RejectsUnacceptedStaleAndMalformedResidualWithoutHistoryMutation)
{
    Fixture fixture;
    fixture.append(0);
    auto h = trial_hamiltonian(fixture.model, 1, true, false);
    auto delta = residual(fixture.model, 1, h, true);
    const auto node = stamp(fixture.model, 1);
    const auto e = fixture.model.field(node.time, 0);
    auto evidence = accepted(delta.normalized_residual);
    evidence.physical_scf_converged = false;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    evidence = accepted(delta.normalized_residual);
    delta.step = 0;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    delta.step = 1;
    delta.iteration = 3;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    delta.iteration = 2;
    delta.available = false;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    delta.available = true;
    evidence.h_closure_residual = 0.0;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    evidence = accepted(delta.normalized_residual);
    delta.normalized_residual *= 2.0;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    delta.normalized_residual *= 0.5;
    evidence.h_error_bound = 2.0 * evidence.h_error_budget;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    EXPECT_EQ(fixture.history->size(), 1u);
    EXPECT_EQ(fixture.history->stamp(0).electronic_step, 0);
    evidence = accepted(delta.normalized_residual);
    fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence);
    EXPECT_EQ(fixture.history->size(), 2u);
}

TEST(ShgCurvatureProvider, RejectsZeroReportedClosureForTinyNonzeroMeasuredRatio)
{
    Fixture fixture;
    auto h = trial_hamiltonian(fixture.model, 0, true, false);
    auto delta = residual(fixture.model, 0, h, true);
    const double target_norm = 1e-15 * std::max(1.0, delta.trial_hr_fro_ry);
    const double scale = target_norm / delta.delta_hr_fro_ry;
    delta.delta_hr_fro_ry = 0.0;
    for (int i = 0; i < delta.delta_hr_ry->get_nnr(); ++i)
    {
        delta.delta_hr_ry->get_wrapper()[i] *= scale;
        delta.delta_hr_fro_ry = std::hypot(delta.delta_hr_fro_ry, delta.delta_hr_ry->get_wrapper()[i]);
    }
    const double measured_ratio = delta.delta_hr_fro_ry / std::max(1.0, delta.trial_hr_fro_ry);
    EXPECT_NEAR(measured_ratio, 1e-15, 1e-29);
    delta.normalized_residual = 0.0;
    const auto node = stamp(fixture.model, 0);
    const auto e = fixture.model.field(node.time, 0);
    auto evidence = accepted(0.0);
    evidence.h_closure_limit = 1e-16;
    // An absolute epsilon tolerance scaled by max(1, ratio) would allow both
    // false zero reports and let a ten-times-too-large closure pass the gate.
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    delta.normalized_residual = measured_ratio;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    evidence.h_closure_residual = measured_ratio;
    EXPECT_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence), std::invalid_argument);
    EXPECT_EQ(fixture.history->size(), 0u);
    evidence.h_closure_limit = 2e-15;
    EXPECT_NO_THROW(fixture.history->append_output(h, *fixture.overlap, delta, e, node, 2, evidence));
    EXPECT_EQ(fixture.history->size(), 1u);
}

TEST(ShgCurvatureProvider, RejectsChangedMetricTrialClockAndMissingEvidence)
{
    Fixture fixture;
    for (int step = 0; step < 3; ++step) { fixture.append(step); }
    auto h = trial_hamiltonian(fixture.model, 3, false, false);
    const auto node = stamp(fixture.model, 3);
    const auto e = fixture.model.field(node.time, 0);
    auto mid = midpoint(fixture.model, 3);
    auto evidence = trial_evidence();
    const Vector k(0.11, -0.2, 0.05);
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const auto run = [&]() {
        return fixture.history->fold_trial(h, *fixture.overlap, e, node, evidence, k,
            lattice, fixture.model.lattice_scale, mid, 2, 2, 1);
    };
    auto* s = fixture.overlap->find_matrix(0, 0, ModuleBase::Vector3<int>(0, 0, 0))->get_pointer();
    s[0] += 0.01;
    EXPECT_THROW(run(), std::invalid_argument);
    s[0] -= 0.01;
    // Restore the exact bit pattern instead of assuming addition/subtraction
    // round-trips to a frozen metric's bytewise equality contract.
    s[0] = fixture.model.overlap(0)[0];
    mid.time_ha += fixture.model.h;
    EXPECT_THROW(run(), std::invalid_argument);
    mid = midpoint(fixture.model, 3);
    evidence.h_error_bound_measured = false;
    EXPECT_THROW(run(), std::invalid_argument);
    evidence = trial_evidence();
    evidence.h_closure_measured = false;
    EXPECT_THROW(run(), std::invalid_argument);
    evidence = trial_evidence();
    mid.field_derivative.x = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(run(), std::invalid_argument);
    mid = midpoint(fixture.model, 3);
    expect_jets(run(), oracle(fixture.model, 3));
    EXPECT_EQ(fixture.history->size(), 3u);
}

TEST(ShgCurvatureProvider, RealFramesAndHamiltoniansPromoteWithoutChangingUnits)
{
    AnalyticModel model;
    model.real = true;
    const auto s = [&model](const int r) {
        const auto value = model.overlap(r);
        return std::array<double, 4>{{value[0].real(), value[1].real(), value[2].real(), value[3].real()}};
    };
    auto overlap = make_container<double>(s, true);
    std::array<std::unique_ptr<RealContainer>, 3> connection;
    for (int direction = 0; direction < 3; ++direction)
    {
        const auto d = [&model, direction](const int r) {
            const auto value = model.connection(direction, r);
            return std::array<double, 4>{{value[0].real(), value[1].real(), value[2].real(), value[3].real()}};
        };
        auto matrix = make_container<double>(d, direction == 0);
        connection[direction].reset(new RealContainer(std::move(matrix)));
    }
    const std::array<const RealContainer*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
    module_rt::ShgCurvatureHistory history(view, overlap);
    module_rt::ShgCurvatureHistory measured_history(view, overlap);
    for (int step = 0; step < 3; ++step)
    {
        auto complex_h = trial_hamiltonian(model, step, true, false);
        auto delta = residual(model, step, complex_h, true);
        const auto h = [&model, step](const int r) {
            const double time = stamp(model, step).time;
            const auto value = model.hamiltonian_ha(time, r, 0);
            std::array<double, 4> result;
            for (int i = 0; i < 4; ++i)
            {
                result[i] = 2.0 * value[i].real() - 0.013 * (1.0 + r * r)
                    - 0.001 * step - 0.002 * (i / 2 + i % 2);
            }
            return result;
        };
        auto trial = make_container<double>(h, step % 2 == 0);
        const auto node = stamp(model, step);
        const auto e = model.field(node.time, 0);
        const auto evidence = accepted(delta.normalized_residual);
        history.append_output(trial, overlap, delta, e, node, 2, evidence);
        const auto measured_evidence = measured(model, step, delta.normalized_residual);
        measured_history.append_output_exploratory(trial, overlap, delta, e, node, 2, measured_evidence);
    }
    const auto h = [&model](const int r) {
        const double time = stamp(model, 3).time;
        const auto value = model.hamiltonian_ha(time, r, 0);
        return std::array<double, 4>{{2.0 * value[0].real(), 2.0 * value[1].real(),
                                      2.0 * value[2].real(), 2.0 * value[3].real()}};
    };
    auto trial = make_container<double>(h, true);
    const auto node = stamp(model, 3);
    const auto e = model.field(node.time, 0);
    const auto evidence = trial_evidence();
    const auto mid = midpoint(model, 3);
    const Vector k(0.11, -0.2, 0.05);
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const auto actual = history.fold_trial(trial, overlap, e, node, evidence, k,
        lattice, model.lattice_scale, mid, 2, 2, 1);
    expect_jets(actual, oracle(model, 3));
    const auto exploratory = measured_history.fold_exploratory(trial, overlap, e, node, k,
        lattice, model.lattice_scale, mid, 2, 2, 1);
    expect_jets(exploratory, oracle(model, 3));
}

TEST(ShgCurvatureProvider, RejectsMalformedFrameAndOwnsEmptyLocalFrame)
{
    Fixture fixture;
    const std::array<const Container*, 3> good{{fixture.connection[0].get(), fixture.connection[1].get(), fixture.connection[2].get()}};
    auto null_view = good;
    null_view[1] = nullptr;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(null_view, *fixture.overlap), std::invalid_argument);
    auto restricted = make_container<Complex>([&fixture](const int r) { return fixture.model.connection(0, r); }, false);
    ASSERT_EQ(restricted.size_R_loop(), 3u);
    ASSERT_TRUE(restricted.fix_R(0, 0, 0));
    ASSERT_GE(restricted.get_current_R(), 0);
    auto bad = good;
    bad[0] = &restricted;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(bad, *fixture.overlap), std::invalid_argument);
    restricted.unfix_R();
    restricted.fix_gamma();
    EXPECT_THROW(module_rt::ShgCurvatureHistory(bad, *fixture.overlap), std::invalid_argument);
    const int begins[] = {0, 2};
    Container incomplete(1);
    const hamilt::AtomPair<Complex> pair(0, 0, 0, 0, 0, begins, begins, 1);
    incomplete.insert_pair(pair);
    incomplete.allocate(nullptr, true);
    const auto d0 = fixture.model.connection(0, 0);
    std::copy(d0.begin(), d0.end(), incomplete.get_wrapper());
    bad[0] = &incomplete;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(bad, *fixture.overlap), std::invalid_argument);
    auto malformed = make_container<Complex>([&fixture](const int r) { return fixture.model.connection(0, r); }, false);
    malformed.get_wrapper()[0] = Complex(std::numeric_limits<double>::quiet_NaN(), 0.0);
    bad[0] = &malformed;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(bad, *fixture.overlap), std::invalid_argument);
    Parallel_Orbitals other_owner;
    other_owner.nrow = 2;
    other_owner.ncol = 2;
    other_owner.nloc = 4;
    other_owner.atom_begin_row = {0, 2};
    other_owner.atom_begin_col = {0, 2};
    Container other_empty(&other_owner);
    bad[0] = &other_empty;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(bad, *fixture.overlap), std::invalid_argument);

    Container empty(0);
    empty.allocate(nullptr, true);
    const std::array<const Container*, 3> empty_view{{&empty, &empty, &empty}};
    module_rt::ShgCurvatureHistory history(empty_view, empty);
    for (int step = 0; step < 3; ++step)
    {
        module_rt::OutputDensityHResidual delta;
        delta.available = true;
        delta.step = step;
        delta.iteration = 2;
        delta.delta_hr_ry.reset(new RealContainer(0));
        delta.delta_hr_ry->allocate(nullptr, true);
        const auto node = stamp(fixture.model, step);
        const auto e = fixture.model.field(node.time, 0);
        const auto evidence = accepted(0.0);
        history.append_output(empty, empty, delta, e, node, 2, evidence);
    }
    const auto node = stamp(fixture.model, 3);
    const auto e = fixture.model.field(node.time, 0);
    const auto evidence = trial_evidence();
    const auto mid = midpoint(fixture.model, 3);
    const Vector k(0.11, -0.2, 0.05);
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const auto folded = history.fold_trial(empty, empty, e, node, evidence, k,
        lattice, fixture.model.lattice_scale, mid, 0, 0, 1);
    for (const auto& values : folded.hamiltonian.total_derivatives) { EXPECT_TRUE(values.empty()); }
    for (const auto& values : folded.overlap.total_derivatives) { EXPECT_TRUE(values.empty()); }
    EXPECT_TRUE(folded.overlap_third.third_derivative.empty());
}

TEST(ShgCurvatureProvider, RejectsBorrowedLayoutChangesBeforeRealPromotion)
{
    // Construct real 2x2 data before changing the borrowed layout. A promotion
    // that allocates from the changed trace and then copies the old linear nnr
    // would write four entries into a smaller allocation.
    Parallel_Orbitals layout;
    layout.nrow = 2;
    layout.ncol = 2;
    layout.nloc = 4;
    layout.atom_begin_row = {0, 2};
    layout.atom_begin_col = {0, 2};
    RealContainer source(&layout);
    const hamilt::AtomPair<double> pair(0, 0, 0, 0, 0, &layout);
    source.insert_pair(pair);
    source.allocate(nullptr, true);
    for (int i = 0; i < 4; ++i) { source.get_wrapper()[i] = 1.0 + 0.1 * i; }
    const std::array<const RealContainer*, 3> frame{{&source, &source, &source}};
    EXPECT_NO_THROW(module_rt::ShgCurvatureHistory(frame, source));
    layout.atom_begin_row.back() = 1;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(frame, source), std::invalid_argument);
    layout.nrow = 1;
    layout.nloc = 2;
    EXPECT_THROW(module_rt::ShgCurvatureHistory(frame, source), std::invalid_argument);
    layout.nrow = 2;
    layout.nloc = 4;
    layout.atom_begin_row.back() = 2;
    EXPECT_NO_THROW(module_rt::ShgCurvatureHistory(frame, source));

    Parallel_Orbitals empty_layout;
    empty_layout.nrow = 0;
    empty_layout.ncol = 0;
    empty_layout.nloc = 0;
    empty_layout.atom_begin_row = {0};
    empty_layout.atom_begin_col = {0};
    RealContainer empty(&empty_layout);
    empty.allocate(nullptr, true);
    const std::array<const RealContainer*, 3> empty_frame{{&empty, &empty, &empty}};
    EXPECT_NO_THROW(module_rt::ShgCurvatureHistory(empty_frame, empty));
}

TEST(ShgCurvatureProvider, AllowsDistinctHamiltonianAndOverlapTopologies)
{
    Fixture fixture;
    const int begins[] = {0, 2};
    Container local_overlap(1);
    const hamilt::AtomPair<Complex> pair(0, 0, 0, 0, 0, begins, begins, 1);
    local_overlap.insert_pair(pair);
    local_overlap.allocate(nullptr, true);
    const auto s0 = fixture.model.overlap(0);
    std::copy(s0.begin(), s0.end(), local_overlap.get_wrapper());
    const std::array<const Container*, 3> view{{fixture.connection[0].get(), fixture.connection[1].get(), fixture.connection[2].get()}};
    // This checks shape ownership only, not physical B/S compatibility; D and
    // SR can have distinct production sparse support.
    module_rt::ShgCurvatureHistory history(view, local_overlap);
    for (int step = 0; step < 3; ++step)
    {
        auto h = trial_hamiltonian(fixture.model, step, true, step % 2 == 0);
        auto delta = residual(fixture.model, step, h, true);
        const auto node = stamp(fixture.model, step);
        const auto e = fixture.model.field(node.time, 0);
        const auto evidence = accepted(delta.normalized_residual);
        history.append_output(h, local_overlap, delta, e, node, 2, evidence);
    }
    auto h = trial_hamiltonian(fixture.model, 3, false, false);
    const auto node = stamp(fixture.model, 3);
    const auto e = fixture.model.field(node.time, 0);
    const auto mid = midpoint(fixture.model, 3);
    const auto evidence = trial_evidence();
    const Vector k(0.11, -0.2, 0.05);
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const auto actual = history.fold_trial(h, local_overlap, e, node, evidence, k,
        lattice, fixture.model.lattice_scale, mid, 2, 2, 1);
    auto expected = oracle(fixture.model, 3);
    for (auto& derivative : expected.overlap.total_derivatives) { derivative.assign(4, Complex(0.0, 0.0)); }
    expected.overlap_third.third_derivative.assign(4, Complex(0.0, 0.0));
    expected.overlap.phase_shift.assign(4, Complex(0.0, 0.0));
    for (int row = 0; row < 2; ++row)
    {
        for (int column = 0; column < 2; ++column)
        {
            expected.overlap.total_derivatives[0][column * 2 + row] = s0[row * 2 + column];
        }
    }
    expect_jets(actual, expected);
}

TEST(ShgCurvatureProvider, FoldsRealBlacsLayoutWithEmptyColumnShards)
{
#ifdef __MPI
    struct Grid
    {
        Grid()
        {
            int rank = 0;
            int size = 0;
            Cblacs_pinfo(&rank, &size);
            Cblacs_get(-1, 0, &context);
            char order[] = "R";
            Cblacs_gridinit(&context, order, 1, size);
        }
        ~Grid() { Cblacs_gridexit(context); }
        int context = 0;
    } grid;
    Parallel_Orbitals layout;
    // Two global basis functions in a single block: MPI2 rank one has rows
    // but no local columns. Atomic traces are populated by the real owner.
    layout.set(2, 2, 2, grid.context);
    const int atom_starts[] = {0, 1};
    layout.set_atomic_trace(atom_starts, 2, 2);
    const auto make_local = [&layout](const Matrix& values) -> RealContainer {
        RealContainer result(&layout);
        for (int row = 0; row < 2; ++row)
        {
            for (int column = 0; column < 2; ++column)
            {
                if (layout.is_invalid_atom_pair(row, column)) { continue; }
                const hamilt::AtomPair<double> pair(row, column, 0, 0, 0, &layout);
                result.insert_pair(pair);
            }
        }
        result.allocate(nullptr, true);
        for (int i = 0; i < result.size_atom_pairs(); ++i)
        {
            auto& pair = result.get_atom_pair(i);
            pair.get_HR_values(0).get_pointer()[0] = values[2 * pair.get_atom_i() + pair.get_atom_j()].real();
        }
        return result;
    };
    const auto hbar = [](const double time, const int derivative) -> Matrix {
        const Matrix coefficients[] = {
            {{0.4, 0.07, 0.07, 0.3}}, {{0.2, -0.01, -0.01, 0.1}},
            {{-0.04, 0.02, 0.02, 0.03}}, {{0.01, -0.003, -0.003, 0.02}}};
        Matrix result{};
        for (int degree = derivative; degree < 4; ++degree)
        {
            double factor = std::pow(time, degree - derivative);
            for (int order = 0; order < derivative; ++order) { factor *= degree - order; }
            for (int i = 0; i < 4; ++i) { result[i] += factor * coefficients[degree][i]; }
        }
        return result;
    };
    AnalyticModel model;
    const Matrix s{{1.2, 0.05, 0.05, 0.9}};
    auto overlap = make_local(s);
    std::array<Matrix, 3> d;
    std::array<std::unique_ptr<RealContainer>, 3> connection;
    for (int direction = 0; direction < 3; ++direction)
    {
        d[direction] = {{0.03, 0.002, 0.002, 0.02}};
        for (auto& value : d[direction]) { value *= direction + 1; }
        auto matrix = make_local(d[direction]);
        connection[direction].reset(new RealContainer(std::move(matrix)));
    }
    const std::array<const RealContainer*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
    module_rt::ShgCurvatureHistory history(view, overlap);
    const auto full_h = [&model, &hbar, &d](const double time, const int derivative) -> Matrix {
        auto result = hbar(time, derivative);
        const auto e = model.field(time, derivative);
        for (int direction = 0; direction < 3; ++direction)
        {
            for (int i = 0; i < 4; ++i) { result[i] += e[direction] * d[direction][i]; }
        }
        return result;
    };
    const Matrix delta_values{{0.02, 0.003, 0.003, 0.015}};
    for (int step = 0; step < 3; ++step)
    {
        const auto node = stamp(model, step);
        auto h = full_h(node.time, 0);
        for (int i = 0; i < 4; ++i) { h[i] = 2.0 * h[i] - delta_values[i]; }
        auto trial = make_local(h);
        auto matrix = make_local(delta_values);
        module_rt::OutputDensityHResidual delta;
        delta.available = true;
        delta.step = step;
        delta.iteration = 2;
        delta.delta_hr_ry.reset(new RealContainer(std::move(matrix)));
        // The fixture knows the complete two-by-two matrices on every rank;
        // these are global native norms, including on an empty local shard.
        for (int i = 0; i < 4; ++i)
        {
            delta.delta_hr_fro_ry = std::hypot(delta.delta_hr_fro_ry, std::abs(delta_values[i]));
            delta.trial_hr_fro_ry = std::hypot(delta.trial_hr_fro_ry, std::abs(h[i]));
        }
        delta.normalized_residual = delta.delta_hr_fro_ry / std::max(1.0, delta.trial_hr_fro_ry);
        const auto evidence = accepted(delta.normalized_residual);
        history.append_output(trial, overlap, delta, model.field(node.time, 0), node, 2, evidence);
    }
    const auto node = stamp(model, 3);
    auto h = full_h(node.time, 0);
    for (auto& value : h) { value *= 2.0; }
    auto trial = make_local(h);
    const auto mid = midpoint(model, 3);
    ModuleBase::Matrix3 lattice;
    lattice.Identity();
    const auto actual = history.fold_trial(trial, overlap, model.field(node.time, 0), node,
        trial_evidence(), Vector(0.11, -0.2, 0.05), lattice, model.lattice_scale,
        mid, layout.nrow, layout.ncol, 1);
    EXPECT_EQ(history.size(), 3u);
    EXPECT_EQ(trial.get_paraV(), &layout);
    EXPECT_EQ(actual.hamiltonian.total_derivatives[0].size(), static_cast<std::size_t>(layout.nloc));
    for (int derivative = 0; derivative < 3; ++derivative)
    {
        const auto expected_h = full_h(mid.time_ha, derivative);
        for (int column = 0; column < layout.ncol; ++column)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                const int global = 2 * layout.local2global_row(row) + layout.local2global_col(column);
                const int local = column * layout.nrow + row;
                EXPECT_NEAR(std::abs(actual.hamiltonian.total_derivatives[derivative][local] - expected_h[global]), 0.0, 3e-12);
                EXPECT_NEAR(std::abs(actual.overlap.total_derivatives[derivative][local]
                    - (derivative == 0 ? s[global] : Complex(0.0, 0.0))), 0.0, 3e-13);
                EXPECT_EQ(actual.overlap_third.third_derivative[local], Complex(0.0, 0.0));
            }
        }
    }
    EXPECT_TRUE(actual.hamiltonian_third.third_derivative.empty());
#else
    GTEST_SKIP() << "Real BLACS distribution requires the MPI build";
#endif
}

TEST(ShgCurvatureProvider, MeasuredHistoryRestoresAnalyticJetsWithoutPretendingErrorBounds)
{
    Fixture fixture;
    EXPECT_THROW(fixture.fold_exploratory(3, false), std::invalid_argument);
    for (int step = 0; step < 3; ++step) { fixture.append_exploratory(step); }
    const auto preserved = fixture.history->copy_reduced_hamiltonian(0);
    for (int age = 0; age < 3; ++age)
    {
        EXPECT_EQ(fixture.history->evidence_kind(age), module_rt::CurvatureEvidenceKind::measured_exploratory);
        const auto evidence = fixture.history->measured_acceptance(age);
        EXPECT_TRUE(evidence.physical_scf_converged);
        EXPECT_TRUE(evidence.independent_output_h_measured);
        EXPECT_EQ(evidence.electronic_step, 2 - age);
        EXPECT_EQ(evidence.scf_iteration, 2);
        EXPECT_GT(evidence.h_closure_residual, 0.0);
        EXPECT_THROW(fixture.history->acceptance(age), std::invalid_argument);
    }
    const auto expected = oracle(fixture.model, 3);
    expect_jets(fixture.fold_exploratory(3, true), expected);
    expect_jets(fixture.fold_exploratory(3, false), expected);
    EXPECT_THROW(fixture.fold(3, false), std::invalid_argument);
    EXPECT_EQ(fixture.history->size(), 3u);
    EXPECT_EQ(fixture.history->stamp(0).electronic_step, 2);
    const auto after = fixture.history->copy_reduced_hamiltonian(0);
    EXPECT_EQ(snapshot(*after), snapshot(*preserved));
    const double time = stamp(fixture.model, 2).time;
    const auto exact = make_container<Complex>([&fixture, time](const int r) {
        return fixture.model.hbar(time, r, 0);
    }, true);
    EXPECT_LT(distance(snapshot(*after), snapshot(exact)), 2e-14);
    fixture.append_exploratory(3);
    fixture.append_exploratory(4);
    EXPECT_EQ(fixture.history->size(), 3u);
    EXPECT_EQ(fixture.history->stamp(2).electronic_step, 2);
    expect_jets(fixture.fold_exploratory(5, true), oracle(fixture.model, 5));
}

TEST(ShgCurvatureProvider, MeasuredAppendRejectsUnassociatedAndUnclosedEvidence)
{
    Fixture fixture;
    auto h = trial_hamiltonian(fixture.model, 0, true, false);
    auto delta = residual(fixture.model, 0, h, true);
    const auto node = stamp(fixture.model, 0);
    const auto e = fixture.model.field(node.time, 0);
    auto evidence = measured(fixture.model, 0, delta.normalized_residual);
    const auto append = [&]() {
        fixture.history->append_output_exploratory(h, *fixture.overlap, delta, e, node, 2, evidence);
    };
    evidence.physical_scf_converged = false;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.independent_output_h_measured = false;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.electronic_step = 1;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.scf_iteration = 3;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    ++evidence.source_version;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.h_closure_residual = 0.0;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.h_closure_limit = 0.0;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence.h_closure_limit = 0.5 * delta.normalized_residual;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    evidence.h_closure_residual = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(append(), std::invalid_argument);
    evidence = measured(fixture.model, 0, delta.normalized_residual);
    delta.step = 1;
    EXPECT_THROW(append(), std::invalid_argument);
    delta.step = 0;
    delta.available = false;
    EXPECT_THROW(append(), std::invalid_argument);
    EXPECT_EQ(fixture.history->size(), 0u);
    delta.available = true;
    EXPECT_NO_THROW(append());
    EXPECT_EQ(fixture.history->size(), 1u);
    EXPECT_EQ(fixture.history->measured_acceptance(0).h_closure_residual, delta.normalized_residual);
}

TEST(ShgCurvatureProvider, MeasuredAppendRejectsFalseZeroTinyClosure)
{
    Fixture fixture;
    auto h = trial_hamiltonian(fixture.model, 0, true, false);
    auto delta = residual(fixture.model, 0, h, true);
    const double scale = 1e-15 * std::max(1.0, delta.trial_hr_fro_ry) / delta.delta_hr_fro_ry;
    delta.delta_hr_fro_ry = 0.0;
    for (int i = 0; i < delta.delta_hr_ry->get_nnr(); ++i)
    {
        delta.delta_hr_ry->get_wrapper()[i] *= scale;
        delta.delta_hr_fro_ry = std::hypot(delta.delta_hr_fro_ry, delta.delta_hr_ry->get_wrapper()[i]);
    }
    const double measured_ratio = delta.delta_hr_fro_ry / std::max(1.0, delta.trial_hr_fro_ry);
    EXPECT_NEAR(measured_ratio, 1e-15, 1e-29);
    const auto node = stamp(fixture.model, 0);
    const auto e = fixture.model.field(node.time, 0);
    auto evidence = measured(fixture.model, 0, 0.0);
    evidence.h_closure_limit = 1e-16;
    const auto append = [&]() {
        fixture.history->append_output_exploratory(h, *fixture.overlap, delta, e, node, 2, evidence);
    };
    delta.normalized_residual = 0.0;
    EXPECT_THROW(append(), std::invalid_argument);
    delta.normalized_residual = measured_ratio;
    EXPECT_THROW(append(), std::invalid_argument);
    evidence.h_closure_residual = measured_ratio;
    EXPECT_THROW(append(), std::invalid_argument);
    EXPECT_EQ(fixture.history->size(), 0u);
    evidence.h_closure_limit = 2e-15;
    EXPECT_NO_THROW(append());
    EXPECT_EQ(fixture.history->size(), 1u);
}

TEST(ShgCurvatureProvider, RequiresExplicitResetToChangeEvidenceKind)
{
    Fixture strict;
    strict.append(0);
    EXPECT_THROW(strict.append_exploratory(1), std::invalid_argument);
    EXPECT_EQ(strict.history->evidence_kind(0), module_rt::CurvatureEvidenceKind::provided_bound);
    EXPECT_THROW(strict.history->measured_acceptance(0), std::invalid_argument);
    strict.append(1);
    strict.append(2);
    EXPECT_THROW(strict.fold_exploratory(3, false), std::invalid_argument);
    Fixture exploratory;
    exploratory.append_exploratory(0);
    EXPECT_THROW(exploratory.append(1), std::invalid_argument);
    EXPECT_EQ(exploratory.history->size(), 1u);
    EXPECT_EQ(exploratory.history->evidence_kind(0), module_rt::CurvatureEvidenceKind::measured_exploratory);
    exploratory.history->reset();
    exploratory.append(0);
    EXPECT_EQ(exploratory.history->evidence_kind(0), module_rt::CurvatureEvidenceKind::provided_bound);
    strict.history->reset();
    strict.append_exploratory(0);
    EXPECT_EQ(strict.history->evidence_kind(0), module_rt::CurvatureEvidenceKind::measured_exploratory);
}

namespace
{
void expect_readiness_history_unchanged(const module_rt::ShgCurvatureHistory& history,
                                       const module_rt::CurvatureHistoryStamp& previous,
                                       const std::vector<Complex>& previous_h,
                                       const module_rt::MeasuredCurvatureAcceptance& previous_evidence)
{
    EXPECT_EQ(history.size(), 1u);
    if (history.size() != 1u) { return; }
    const auto current = history.stamp(0);
    EXPECT_EQ(current.electronic_step, previous.electronic_step);
    EXPECT_EQ(current.source_version, previous.source_version);
    EXPECT_EQ(current.frame_epoch, previous.frame_epoch);
    EXPECT_EQ(current.identity, previous.identity);
    EXPECT_DOUBLE_EQ(current.time, previous.time);
    EXPECT_DOUBLE_EQ(current.timestep, previous.timestep);
    const auto retained = history.copy_reduced_hamiltonian(0);
    const auto current_h = snapshot(*retained);
    EXPECT_EQ(current_h, previous_h);
    const auto evidence = history.measured_acceptance(0);
    EXPECT_EQ(evidence.physical_scf_converged, previous_evidence.physical_scf_converged);
    EXPECT_EQ(evidence.independent_output_h_measured, previous_evidence.independent_output_h_measured);
    EXPECT_EQ(evidence.electronic_step, previous_evidence.electronic_step);
    EXPECT_EQ(evidence.scf_iteration, previous_evidence.scf_iteration);
    EXPECT_EQ(evidence.source_version, previous_evidence.source_version);
    EXPECT_DOUBLE_EQ(evidence.h_closure_residual, previous_evidence.h_closure_residual);
    EXPECT_DOUBLE_EQ(evidence.h_closure_limit, previous_evidence.h_closure_limit);
}

template <typename T>
hamilt::HContainer<T> readiness_extra_translation(const hamilt::HContainer<T>& source)
{
    const int begins[] = {0, 2};
    const std::array<int, 4> order{{2, -1, 1, 0}};
    hamilt::HContainer<T> result(1);
    hamilt::AtomPair<T> pair(0, 0, order[0], 0, 0, begins, begins, 1);
    for (std::size_t i = 1; i < order.size(); ++i) { pair.get_HR_values(order[i], 0, 0); }
    result.insert_pair(pair);
    result.allocate(nullptr, true);
    const std::array<int, 3> old_translations{{0, 1, -1}};
    for (const int r : old_translations)
    {
        const ModuleBase::Vector3<int> key(r, 0, 0);
        const auto* input = source.find_matrix(0, 0, key)->get_pointer();
        auto* output = result.find_matrix(0, 0, key)->get_pointer();
        std::copy(input, input + 4, output);
    }
    return result;
}
}

TEST(ShgCurvatureProvider, MeasuredReadinessDefersOnlyValidClosureWithoutPublishingHistory)
{
    Fixture fixture;
    auto h = trial_hamiltonian(fixture.model, 0, true, true);
    const auto original_h = snapshot(h);
    auto delta = residual(fixture.model, 0, h, false);
    const auto node = stamp(fixture.model, 0);
    const double ratio = delta.delta_hr_fro_ry / std::max(1.0, delta.trial_hr_fro_ry);
    ASSERT_GT(ratio, 0.0);
    const double below = 0.5 * ratio;
    const double above = 2.0 * ratio;
    const auto& readonly = *fixture.history;
    EXPECT_FALSE(readonly.measured_output_closure_ready(h, *fixture.overlap, delta, node, 2, below));
    EXPECT_TRUE(readonly.measured_output_closure_ready(h, *fixture.overlap, delta, node, 2, ratio));
    EXPECT_TRUE(readonly.measured_output_closure_ready(h, *fixture.overlap, delta, node, 2, above));
    EXPECT_EQ(readonly.size(), 0u);
    EXPECT_EQ(snapshot(h), original_h);
    auto evidence = measured(fixture.model, 0, ratio);
    evidence.h_closure_limit = above;
    const auto field = fixture.model.field(node.time, 0);
    fixture.history->append_output_exploratory(h, *fixture.overlap, delta, field, node, 2, evidence);
    const auto previous = readonly.stamp(0);
    const auto previous_owner = readonly.copy_reduced_hamiltonian(0);
    const auto previous_h = snapshot(*previous_owner);
    const auto previous_evidence = readonly.measured_acceptance(0);
    auto next_h = trial_hamiltonian(fixture.model, 1, true, false);
    auto next_delta = residual(fixture.model, 1, next_h, true);
    const auto next_node = stamp(fixture.model, 1);
    const double next_below = 0.5 * next_delta.normalized_residual;
    const double next_above = 2.0 * next_delta.normalized_residual;
    EXPECT_FALSE(readonly.measured_output_closure_ready(next_h, *fixture.overlap,
        next_delta, next_node, 2, next_below));
    EXPECT_TRUE(readonly.measured_output_closure_ready(next_h, *fixture.overlap,
        next_delta, next_node, 2, next_above));
    expect_readiness_history_unchanged(readonly, previous, previous_h, previous_evidence);
}

TEST(ShgCurvatureProvider, MeasuredReadinessRejectsInvalidMetadataBeforeAnySoftDeferral)
{
    Fixture fixture;
    fixture.append_exploratory(0);
    const auto& readonly = *fixture.history;
    const auto previous = readonly.stamp(0);
    const auto previous_owner = readonly.copy_reduced_hamiltonian(0);
    const auto previous_h = snapshot(*previous_owner);
    const auto previous_evidence = readonly.measured_acceptance(0);
    const auto original_overlap = snapshot(*fixture.overlap);
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (int fault = 0; fault < 31; ++fault)
    {
        SCOPED_TRACE(fault);
        auto h = trial_hamiltonian(fixture.model, 1, true, false);
        const auto original_h = snapshot(h);
        auto delta = residual(fixture.model, 1, h, true);
        auto node = stamp(fixture.model, 1);
        int iteration = 2;
        double limit = 0.5 * delta.normalized_residual;
        if (fault == 0) { delta.available = false; }
        if (fault == 1) { delta.delta_hr_ry.reset(); }
        if (fault == 2) { ++delta.step; }
        if (fault == 3) { ++delta.iteration; }
        if (fault == 4) { delta.delta_hr_fro_ry = -1.0; }
        if (fault == 5) { delta.delta_hr_fro_ry = infinity; }
        if (fault == 6) { delta.delta_hr_fro_ry = nan; }
        if (fault == 7) { delta.trial_hr_fro_ry = -1.0; }
        if (fault == 8) { delta.trial_hr_fro_ry = infinity; }
        if (fault == 9) { delta.trial_hr_fro_ry = nan; }
        if (fault == 10) { delta.normalized_residual = -1.0; }
        if (fault == 11) { delta.normalized_residual = infinity; }
        if (fault == 12) { delta.normalized_residual = nan; }
        if (fault == 13) { delta.normalized_residual = 0.0; }
        if (fault == 14) { delta.normalized_residual *= 1.01; }
        if (fault == 15) { node.electronic_step = -1; }
        if (fault == 16) { node.source_version = 0; }
        if (fault == 17) { node.frame_epoch = 0; }
        if (fault == 18) { node.identity.clear(); }
        if (fault == 19) { node.time = nan; }
        if (fault == 20) { node.time = infinity; }
        if (fault == 21) { node.timestep = 0.0; }
        if (fault == 22) { node.timestep = -1.0; }
        if (fault == 23) { node.timestep = nan; }
        if (fault == 24) { node.timestep = infinity; }
        if (fault == 25) { iteration = 0; }
        if (fault == 26) { iteration = -1; }
        if (fault == 27) { limit = 0.0; }
        if (fault == 28) { limit = -1.0; }
        if (fault == 29) { limit = nan; }
        if (fault == 30) { limit = infinity; }
        EXPECT_THROW(readonly.measured_output_closure_ready(h, *fixture.overlap,
            delta, node, iteration, limit), std::invalid_argument);
        EXPECT_EQ(snapshot(h), original_h);
        EXPECT_EQ(snapshot(*fixture.overlap), original_overlap);
        expect_readiness_history_unchanged(readonly, previous, previous_h, previous_evidence);
    }
}

TEST(ShgCurvatureProvider, MeasuredReadinessRejectsFalseZeroEvenForTinyValidNormRatio)
{
    Fixture fixture;
    auto h = trial_hamiltonian(fixture.model, 0, true, false);
    auto delta = residual(fixture.model, 0, h, true);
    const double scale = 1e-15 * std::max(1.0, delta.trial_hr_fro_ry) / delta.delta_hr_fro_ry;
    delta.delta_hr_fro_ry = 0.0;
    for (int i = 0; i < delta.delta_hr_ry->get_nnr(); ++i)
    {
        delta.delta_hr_ry->get_wrapper()[i] *= scale;
        delta.delta_hr_fro_ry = std::hypot(delta.delta_hr_fro_ry, delta.delta_hr_ry->get_wrapper()[i]);
    }
    const double measured_ratio = delta.delta_hr_fro_ry / std::max(1.0, delta.trial_hr_fro_ry);
    EXPECT_NEAR(measured_ratio, 1e-15, 1e-29);
    const double limit = 1e-16;
    const auto node = stamp(fixture.model, 0);
    const auto& readonly = *fixture.history;
    delta.normalized_residual = 0.0;
    EXPECT_THROW(readonly.measured_output_closure_ready(h, *fixture.overlap,
        delta, node, 2, limit), std::invalid_argument);
    delta.normalized_residual = measured_ratio;
    EXPECT_FALSE(readonly.measured_output_closure_ready(h, *fixture.overlap, delta, node, 2, limit));
    EXPECT_TRUE(readonly.measured_output_closure_ready(h, *fixture.overlap, delta, node, 2, measured_ratio));
    EXPECT_EQ(readonly.size(), 0u);
}

TEST(ShgCurvatureProvider, MeasuredReadinessRejectsInvalidFrameEvenWhenClosureWouldDefer)
{
    Fixture fixture;
    fixture.append_exploratory(0);
    const auto& readonly = *fixture.history;
    const auto previous = readonly.stamp(0);
    const auto previous_owner = readonly.copy_reduced_hamiltonian(0);
    const auto previous_h = snapshot(*previous_owner);
    const auto previous_evidence = readonly.measured_acceptance(0);
    const auto original_overlap = snapshot(*fixture.overlap);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (int fault = 0; fault < 6; ++fault)
    {
        SCOPED_TRACE(fault);
        auto h = trial_hamiltonian(fixture.model, 1, true, false);
        auto delta = residual(fixture.model, 1, h, true);
        const auto node = stamp(fixture.model, 1);
        const double limit = 0.5 * delta.normalized_residual;
        const auto overlap_values = [&fixture](const int r) { return fixture.model.overlap(r); };
        auto changed_overlap = make_container<Complex>(overlap_values, true);
        const Container* current_overlap = fixture.overlap.get();
        const Container* current_h = &h;
        std::unique_ptr<Container> wrong_h;
        if (fault == 0)
        {
            changed_overlap.get_wrapper()[0] += Complex(0.01, 0.0);
            current_overlap = &changed_overlap;
        }
        if (fault == 1)
        {
            auto changed_h = readiness_extra_translation(h);
            wrong_h.reset(new Container(std::move(changed_h)));
            current_h = wrong_h.get();
        }
        if (fault == 2)
        {
            auto changed_delta = readiness_extra_translation(*delta.delta_hr_ry);
            delta.delta_hr_ry.reset(new RealContainer(std::move(changed_delta)));
        }
        if (fault == 3) { h.get_wrapper()[0] = Complex(nan, 0.0); }
        if (fault == 4) { delta.delta_hr_ry->get_wrapper()[0] = nan; }
        if (fault == 5)
        {
            changed_overlap.get_wrapper()[0] = Complex(nan, 0.0);
            current_overlap = &changed_overlap;
        }
        EXPECT_THROW(readonly.measured_output_closure_ready(*current_h, *current_overlap,
            delta, node, 2, limit), std::invalid_argument);
        EXPECT_EQ(snapshot(*fixture.overlap), original_overlap);
        expect_readiness_history_unchanged(readonly, previous, previous_h, previous_evidence);
    }
}

TEST(ShgCurvatureProvider, RealMeasuredReadinessUsesSameLimitWithoutPublishing)
{
    AnalyticModel model;
    model.real = true;
    const auto real_overlap = [&model](const int r) {
        const auto values = model.overlap(r);
        std::array<double, 4> result;
        for (int i = 0; i < 4; ++i) { result[i] = values[i].real(); }
        return result;
    };
    auto overlap = make_container<double>(real_overlap, true);
    std::array<std::unique_ptr<RealContainer>, 3> connection;
    for (int direction = 0; direction < 3; ++direction)
    {
        const auto real_connection = [&model, direction](const int r) {
            const auto values = model.connection(direction, r);
            std::array<double, 4> result;
            for (int i = 0; i < 4; ++i) { result[i] = values[i].real(); }
            return result;
        };
        auto matrix = make_container<double>(real_connection, direction == 1);
        connection[direction].reset(new RealContainer(std::move(matrix)));
    }
    const std::array<const RealContainer*, 3> view{{connection[0].get(), connection[1].get(), connection[2].get()}};
    const module_rt::ShgCurvatureHistory history(view, overlap);
    const auto complex_h = trial_hamiltonian(model, 0, true, true);
    const auto real_hamiltonian = [&complex_h](const int r) {
        const ModuleBase::Vector3<int> key(r, 0, 0);
        const auto* values = complex_h.find_matrix(0, 0, key)->get_pointer();
        std::array<double, 4> result;
        for (int i = 0; i < 4; ++i) { result[i] = values[i].real(); }
        return result;
    };
    const auto h = make_container<double>(real_hamiltonian, false);
    const auto delta = residual(model, 0, complex_h, true);
    const auto node = stamp(model, 0);
    const double below = 0.5 * delta.normalized_residual;
    const double above = 2.0 * delta.normalized_residual;
    EXPECT_FALSE(history.measured_output_closure_ready(h, overlap, delta, node, 2, below));
    EXPECT_TRUE(history.measured_output_closure_ready(h, overlap, delta, node, 2, above));
    EXPECT_EQ(history.size(), 0u);
}
