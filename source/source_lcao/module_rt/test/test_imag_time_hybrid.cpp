#include "source_lcao/module_rt/imag_time_hybrid_force.h"

#include "source_base/module_external/lapack_connector.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <random>
#include <sstream>

namespace
{
using Matrix = ModuleBase::ComplexMatrix;
using Complex = std::complex<double>;
using module_rt::HybridFieldGeometry;
using module_rt::HybridFiniteFieldOperator;
using module_rt::ImagTimeHybridResult;
using module_rt::KSpaceMatrices;
using Position = std::array<double, 6>;
const Complex imaginary(0.0, 1.0);
const double pi = std::acos(-1.0);
const double cell = 4.2;
const double force_au_to_ev_angstrom = 51.422067476;
const Position reference = {{0.02, 0.05, -0.09, -0.06, 0.08, 0.04}};

std::string scientific(const double value)
{
    std::ostringstream stream;
    stream << std::scientific << std::setprecision(16) << value;
    return stream.str();
}

Matrix adjoint(const Matrix& matrix)
{
    return ModuleBase::transpose(matrix, true);
}

Matrix identity(const int size)
{
    Matrix result(size, size);
    result.set_as_identity_matrix();
    return result;
}

double real_trace(const Matrix& matrix)
{
    return std::real(ModuleBase::trace(matrix));
}

void set_pair(Matrix& matrix, const int row, const int col, const Complex value)
{
    matrix(row, col) = value;
    matrix(col, row) = std::conj(value);
}

Matrix lowest_spinors(Matrix hamiltonian)
{
    const int rows = hamiltonian.nr;
    const int workspace_size = 2 * rows;
    std::vector<double> eigenvalues(rows);
    std::vector<Complex> work(workspace_size);
    std::vector<double> real_work(3 * rows);
    int info = 0;
    LapackConnector::zheev('V', 'U', rows, hamiltonian, rows, eigenvalues.data(), work.data(), workspace_size,
                          real_work.data(), &info);
    EXPECT_EQ(info, 0);
    EXPECT_GT(eigenvalues[2] - eigenvalues[1], 0.5);
    Matrix occupied(rows, 2);
    for (int row = 0; row < rows; ++row)
    {
        occupied(row, 0) = hamiltonian(row, 0);
        occupied(row, 1) = hamiltonian(row, 1);
    }
    return occupied;
}

// Synthetic two-site spinor insulator in a nonorthogonal ordinary Bloch AO
// frame. Overlaps come from u_k = exp(-ik tau) A(k,R), including the wrapped link.
struct Chain
{
    const int size;
    const double field;
    const double hubbard_u;
    const Position r;
    HybridFieldGeometry geometry;
    std::array<HybridFieldGeometry, 6> d_geometry;
    KSpaceMatrices hamiltonian;
    std::array<KSpaceMatrices, 6> d_hamiltonian;
    KSpaceMatrices projectors;
    std::array<KSpaceMatrices, 6> d_projectors;
    KSpaceMatrices initial;

    Chain(const int size_in, const double field_in, const double u_in, const Position& position)
        : size(size_in), field(field_in), hubbard_u(u_in), r(position)
    {
        const double spacing = 2.0 * pi / (cell * size);
        const double q0 = coordinate(0);
        const double q1 = coordinate(1);
        for (int ik = 0; ik < size; ++ik)
        {
            const double theta = 2.0 * pi * (ik + 0.21) / size;
            const Complex z = std::polar(1.0, theta);
            const Matrix a = ao_scales(theta);
            const Matrix b = ao_scales(theta + 2.0 * pi / size);
            const Matrix tau = centers();
            Matrix phase(4, 4);
            for (int row = 0; row < 4; ++row)
            {
                phase(row, row) = std::exp(-imaginary * spacing * tau(row, row));
            }
            const Matrix h0 = physical_hamiltonian(z, q0, q1);
            geometry.metric.push_back(a * a);
            geometry.source_dipole.push_back(field * (a * tau * a));
            geometry.cross_overlap[0].push_back(a * phase * b);
            initial.push_back(inverse_scales(a) * lowest_spinors(h0));
            hamiltonian.push_back(a * h0 * a);
            Matrix projector(2, 4);
            const Complex orbital_phase = std::polar(1.0, 0.2 * std::sin(theta) + 0.34 * q1);
            for (int spin = 0; spin < 2; ++spin)
            {
                projector(spin, spin) = 0.69 + 0.11 * q0;
                projector(spin, spin + 2) = (0.26 + 0.08 * q1) * orbital_phase;
            }
            projectors.push_back(projector * a);
            for (int dof = 0; dof < 6; ++dof)
            {
                const int site = dof / 3;
                const double dq = coordinate_weight(dof % 3);
                const Matrix da = scale_derivative(theta, site, dq);
                const Matrix db = scale_derivative(theta + 2.0 * pi / size, site, dq);
                Matrix dtau(4, 4);
                if (dof % 3 == 0)
                {
                    dtau(2 * site, 2 * site) = 1.0;
                    dtau(2 * site + 1, 2 * site + 1) = 1.0;
                }
                HybridFieldGeometry& dg = d_geometry[dof];
                dg.metric.push_back(da * a + a * da);
                dg.source_dipole.push_back(field * (da * tau * a + a * dtau * a + a * tau * da));
                const Matrix dphase = -imaginary * spacing * dtau * phase;
                dg.cross_overlap[0].push_back(da * phase * b + a * dphase * b + a * phase * db);
                const Matrix dh0 = dq * h_derivative(z, site);
                d_hamiltonian[dof].push_back(da * h0 * a + a * dh0 * a + a * h0 * da);
                Matrix dp(2, 4);
                for (int spin = 0; spin < 2; ++spin)
                {
                    if (site == 0)
                    {
                        dp(spin, spin) = 0.11 * dq;
                    }
                    else
                    {
                        const Complex slope = 0.08 + imaginary * 0.34 * (0.26 + 0.08 * q1);
                        dp(spin, spin + 2) = dq * orbital_phase * slope;
                    }
                }
                d_projectors[dof].push_back(dp * a + projector * da);
            }
        }
    }

    static double coordinate_weight(const int cart)
    {
        const std::array<double, 3> weights = {{1.0, 0.4, -0.3}};
        return weights[cart];
    }

    double coordinate(const int site) const
    {
        double result = 0.0;
        for (int cart = 0; cart < 3; ++cart)
        {
            result += coordinate_weight(cart) * r[3 * site + cart];
        }
        return result;
    }

    Matrix ao_scales(const double theta) const
    {
        Matrix scales(4, 4);
        for (int row = 0; row < 4; ++row)
        {
            const int site = row / 2;
            const double phase = theta + 0.77 * site;
            scales(row, row) = 1.0 + 0.12 * std::cos(phase) + 0.16 * coordinate(site) * std::sin(phase);
        }
        return scales;
    }

    Matrix inverse_scales(const Matrix& scales) const
    {
        Matrix result(4, 4);
        for (int row = 0; row < 4; ++row)
        {
            result(row, row) = 1.0 / scales(row, row);
        }
        return result;
    }

    Matrix scale_derivative(const double theta, const int site, const double dq) const
    {
        Matrix derivative(4, 4);
        const double value = 0.16 * dq * std::sin(theta + 0.77 * site);
        derivative(2 * site, 2 * site) = value;
        derivative(2 * site + 1, 2 * site + 1) = value;
        return derivative;
    }

    Matrix centers() const
    {
        Matrix tau(4, 4);
        tau(0, 0) = 0.15 + r[0];
        tau(1, 1) = tau(0, 0);
        tau(2, 2) = 1.40 + r[3];
        tau(3, 3) = tau(2, 2);
        return tau;
    }

    Matrix h_derivative(const Complex z, const int site) const
    {
        Matrix output(4, 4);
        const double sign = site == 0 ? 1.0 : -1.0;
        output(2 * site, 2 * site) = 0.13;
        output(2 * site + 1, 2 * site + 1) = 0.09;
        set_pair(output, 0, 2, 0.18 * sign + 0.05 * z);
        set_pair(output, 1, 3, -0.06 * sign + 0.11 * z);
        set_pair(output, 0, 3, 0.11 * imaginary * sign * z);
        set_pair(output, 1, 2, -0.08 * imaginary * std::conj(z));
        return output;
    }

    Matrix physical_hamiltonian(const Complex z, const double q0, const double q1) const
    {
        Matrix output(4, 4);
        output(0, 0) = -0.70 + 0.08 * z.real();
        output(1, 1) = -0.60 - 0.06 * z.real();
        output(2, 2) = 0.48 - 0.07 * z.real();
        output(3, 3) = 0.64 + 0.05 * z.real();
        set_pair(output, 0, 2, 0.38 + 0.22 * z);
        set_pair(output, 1, 3, 0.33 + 0.29 * z);
        set_pair(output, 0, 3, 0.12 * imaginary + 0.10 * z);
        set_pair(output, 1, 2, -0.13 * imaginary + 0.07 * std::conj(z));
        return output + q0 * h_derivative(z, 0) + q1 * h_derivative(z, 1);
    }

    HybridFiniteFieldOperator field_operator() const
    {
        const std::array<int, 3> mesh = {{size, 1, 1}};
        const std::array<std::array<double, 3>, 3> lattice = {{{{cell, 0.0, 0.0}}, {{0.0, 2.0, 0.0}}, {{0.0, 0.0, 2.0}}}};
        const std::array<double, 3> electric = {{field, 0.0, 0.0}};
        return HybridFiniteFieldOperator(mesh, lattice, electric, geometry);
    }

    Matrix occupation(const KSpaceMatrices& spinors) const
    {
        Matrix occupation(2, 2);
        for (int ik = 0; ik < size; ++ik)
        {
            const Matrix amplitude = projectors[ik] * spinors[ik];
            occupation += amplitude * adjoint(amplitude);
        }
        return (1.0 / size) * occupation;
    }

    Matrix u_potential(const Matrix& occupation) const
    {
        return hubbard_u * (0.5 * identity(2) - occupation);
    }

    module_rt::MaterialEvaluation material(const KSpaceMatrices& spinors) const
    {
        const Matrix ns = occupation(spinors);
        const Matrix potential = u_potential(ns);
        module_rt::MaterialEvaluation evaluation;
        evaluation.energy = ionic_energy() + 0.5 * hubbard_u * real_trace(ns - ns * ns);
        for (int ik = 0; ik < size; ++ik)
        {
            const Matrix& c = spinors[ik];
            const Matrix hc = hamiltonian[ik] * c;
            evaluation.energy += real_trace(adjoint(c) * hc) / size;
            evaluation.gradient.push_back(hc + adjoint(projectors[ik]) * potential * projectors[ik] * c);
        }
        return evaluation;
    }

    double ionic_energy() const
    {
        double energy = -field * (2.0 * r[0] + r[3]);
        for (const double component : r)
        {
            energy += 0.13 * component * component;
        }
        return energy;
    }

    double ionic_force(const int dof) const
    {
        const double electric_force = dof == 0 ? 2.0 * field : (dof == 3 ? field : 0.0);
        return electric_force - 0.26 * r[dof];
    }

    double material_derivative(const KSpaceMatrices& spinors, const int dof, const bool include_u) const
    {
        double result = 0.0;
        const Matrix potential = u_potential(occupation(spinors));
        for (int ik = 0; ik < size; ++ik)
        {
            const Matrix& c = spinors[ik];
            result += real_trace(adjoint(c) * d_hamiltonian[dof][ik] * c);
            if (include_u)
            {
                const Matrix amplitude = projectors[ik] * c;
                const Matrix change = d_projectors[dof][ik] * c;
                result += 2.0 * real_trace(potential * change * adjoint(amplitude));
            }
        }
        return result / size;
    }

    ImagTimeHybridResult solve(const KSpaceMatrices& start) const
    {
        const HybridFiniteFieldOperator op = field_operator();
        const auto objective = [this](const KSpaceMatrices& orbitals) { return material(orbitals); };
        return module_rt::solve_imag_time_hybrid(op, objective, start, 2e-12, 240);
    }

    module_rt::HybridForceTerms force(const ImagTimeHybridResult& solution, const int dof, const bool include_u) const
    {
        const double derivative = material_derivative(solution.occupied, dof, include_u);
        const double force_ion = ionic_force(dof);
        return module_rt::imag_time_hybrid_force(solution, d_geometry[dof], derivative, force_ion);
    }
};

Matrix random_unitary(std::mt19937& generator)
{
    std::normal_distribution<double> normal;
    const Complex a(normal(generator), normal(generator));
    const Complex b(normal(generator), normal(generator));
    const double scale = std::sqrt(std::norm(a) + std::norm(b));
    Matrix unitary(2, 2);
    unitary(0, 0) = a / scale;
    unitary(0, 1) = b / scale;
    unitary(1, 0) = -std::conj(b) / scale;
    unitary(1, 1) = std::conj(a) / scale;
    const Complex phase = std::polar(1.0, normal(generator));
    return phase * unitary;
}

Complex det2(const Matrix& matrix)
{
    return matrix(0, 0) * matrix(1, 1) - matrix(0, 1) * matrix(1, 0);
}

double berry_reference(const Chain& model, const KSpaceMatrices& spinors)
{
    Complex product(1.0, 0.0);
    for (int ik = 0; ik < model.size; ++ik)
    {
        const int next = (ik + 1) % model.size;
        const Matrix overlap = adjoint(spinors[ik]) * model.geometry.cross_overlap[0][ik] * spinors[next];
        const Complex determinant = det2(overlap);
        product *= determinant / std::abs(determinant);
    }
    return -model.field * cell / (2.0 * pi) * std::arg(product);
}

template <typename Apply>
Matrix assemble_operator(const KSpaceMatrices& like, Apply apply)
{
    const int block_size = like.front().size;
    const int dimension = static_cast<int>(like.size()) * block_size;
    Matrix dense(dimension, dimension);
    const Matrix zero(like.front().nr, like.front().nc);
    for (int col = 0; col < dimension; ++col)
    {
        KSpaceMatrices input(like.size(), zero);
        input[col / block_size].c[col % block_size] = 1.0;
        const KSpaceMatrices output = apply(input);
        for (int row = 0; row < dimension; ++row)
        {
            dense(row, col) = output[row / block_size].c[row % block_size];
        }
    }
    return dense;
}

double relative_norm(const Matrix& difference, const Matrix& reference)
{
    return std::sqrt(ModuleBase::abs2(difference) / std::max(1.0, ModuleBase::abs2(reference)));
}

double force_difference(const Chain& model, const ImagTimeHybridResult& solution, const int dof, const double step)
{
    Position forward = model.r;
    Position backward = model.r;
    forward[dof] += step;
    backward[dof] -= step;
    const Chain plus(model.size, model.field, model.hubbard_u, forward);
    const Chain minus(model.size, model.field, model.hubbard_u, backward);
    const double energy_plus = plus.solve(solution.occupied).energy;
    const double energy_minus = minus.solve(solution.occupied).energy;
    return -(energy_plus - energy_minus) / (2.0 * step);
}

ImagTimeHybridResult noisy_stationary_solve(const double amplitude, const double tolerance,
                                           const double noise, int& calls)
{
    const std::array<int, 3> mesh = {{3, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> zero_field = {{0, 0, 0}};
    HybridFieldGeometry geometry;
    geometry.metric.assign(3, identity(3));
    const Matrix zero(3, 3);
    geometry.source_dipole.assign(3, zero);
    const HybridFiniteFieldOperator op(mesh, lattice, zero_field, geometry);
    Matrix column(3, 1);
    column(0, 0) = 1.0;
    column(1, 0) = amplitude;
    column(2, 0) = 0.1 * amplitude;
    const KSpaceMatrices initial(3, column);
    Matrix hamiltonian(3, 3);
    hamiltonian(1, 1) = 0.5;
    hamiltonian(2, 2) = 1.5;
    const auto objective = [&](const KSpaceMatrices& occupied) {
        module_rt::MaterialEvaluation value;
        // A bounded low bias in the accepted extensive energy models the
        // irreproducible last bits of density/potential integration.
        value.energy = -100.0 + noise;
        if (calls++ == 0) { value.energy -= 2.0 * noise; }
        for (const Matrix& c : occupied)
        {
            const Matrix gradient = hamiltonian * c;
            value.energy += real_trace(adjoint(c) * gradient) / occupied.size();
            value.gradient.push_back(gradient);
        }
        return value;
    };
    return module_rt::solve_imag_time_hybrid(op, objective, initial, tolerance, 80);
}

TEST(ImagTimeHybrid, TightResidualTailConvergesBelowExtensiveEnergyNoise)
{
    int calls = 0;
    const auto solution = noisy_stationary_solve(1e-7, 1e-10, 3e-12, calls);
    EXPECT_LT(solution.residual, 1e-10);
    EXPECT_GT(solution.tail_iterations, 0);
    EXPECT_GE(solution.tail_evaluations, solution.tail_iterations);
    EXPECT_LT(calls, 30);
}

TEST(ImagTimeHybrid, ProductionToleranceRescuesOnlyRepeatedNoiseRejections)
{
    int calls = 0;
    const auto solution = noisy_stationary_solve(7e-7, 1e-7, 3e-12, calls);
    EXPECT_LT(solution.residual, 1e-7);
    EXPECT_GT(solution.tail_iterations, 0);
    EXPECT_GE(calls - solution.tail_evaluations, 4);
    EXPECT_LT(calls, 30);
    calls = 0;
    const auto ordinary = noisy_stationary_solve(0.01, 1e-7, 0.0, calls);
    EXPECT_LT(ordinary.residual, 1e-7);
    EXPECT_EQ(ordinary.tail_iterations, 0);
    EXPECT_EQ(ordinary.tail_evaluations, 0);
}

TEST(ImagTimeHybrid, ResidualTailCannotHideAResolvedEnergyIncrease)
{
    int calls = 0;
    EXPECT_THROW(noisy_stationary_solve(1e-7, 1e-10, 1e-3, calls), std::runtime_error);
}

TEST(ImagTimeHybrid, MetallicInitialSpectrumHasPositivePreconditioner)
{
    const KSpaceMatrices metric(2, identity(2));
    KSpaceMatrices hamiltonian(2, Matrix(2, 2));
    hamiltonian[0](0, 0) = 1.0;
    hamiltonian[0](1, 1) = 2.0;
    hamiltonian[1](0, 0) = -2.0;
    hamiltonian[1](1, 1) = -1.0;
    const module_rt::ImagTimeExecution execution;
    const auto bands = module_rt::imag_time_bands(metric, hamiltonian, 1, 2, true, execution);
    EXPECT_DOUBLE_EQ(bands.valence_max_ha, 1.0);
    EXPECT_DOUBLE_EQ(bands.conduction_min_ha, -1.0);
    EXPECT_DOUBLE_EQ(bands.preconditioner_floor_ha, 0.02);
    for (const auto& inverse : bands.inverse_preconditioner)
    {
        EXPECT_GT(inverse(0, 0).real(), 0.0);
        EXPECT_GT(inverse(1, 1).real(), 0.0);
    }
}

TEST(ImagTimeHybrid, IonicRestartNormalizesInTheNewOverlap)
{
    Matrix overlap = identity(2);
    overlap(0, 0) = 1.1;
    overlap(1, 1) = 0.9;
    set_pair(overlap, 0, 1, Complex(0.02, 0.04));
    Matrix occupied(2, 1);
    occupied(0, 0) = 1.0;
    occupied(1, 0) = Complex(0.0, 0.2);
    const module_rt::ImagTimeExecution execution;
    const auto normalized = module_rt::normalize_imag_time_occupied({occupied}, {overlap}, execution);
    const Matrix gram = adjoint(normalized[0]) * overlap * normalized[0];
    EXPECT_NEAR(gram(0, 0).real(), 1.0, 1e-13);
    EXPECT_NEAR(std::abs(normalized[0](1, 0) / normalized[0](0, 0) - Complex(0.0, 0.2)), 0.0, 1e-13);
}

TEST(ImagTimeHybrid, ConfirmationDoesNotExtrapolateBeyondAnAcceptedSmallStep)
{
    const std::array<int, 3> mesh = {{1, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    HybridFieldGeometry geometry;
    geometry.metric.assign(1, identity(2));
    geometry.source_dipole.assign(1, Matrix(2, 2));
    const HybridFiniteFieldOperator op(mesh, lattice, {{0, 0, 0}}, geometry);
    Matrix column(2, 1);
    column(0, 0) = 1.0;
    column(1, 0) = 1e-4;
    const auto material = [](const KSpaceMatrices& state) {
        Matrix gradient(2, 1);
        gradient(1, 0) = 0.1 * state.front()(1, 0);
        return module_rt::MaterialEvaluation{0.1 * std::norm(state.front()(1, 0)), {gradient}};
    };
    std::vector<double> observations;
    const auto check = [&](const ImagTimeHybridResult& state) {
        observations.push_back(state.occupied.front()(1, 0).real());
        return observations.size() == 3;
    };
    const auto result = module_rt::solve_imag_time_hybrid(op, material, {column}, {}, 1e-3, 3, check);
    ASSERT_EQ(result.iterations, 2);
    ASSERT_EQ(observations.size(), 3u);
    EXPECT_GT(observations[1], observations[2]);
    EXPECT_LE(observations[1] - observations[2], observations[0] - observations[1]);
}

TEST(ImagTimeHybrid, StalledIonicStateIsRestoredBeforeApproximateReturn)
{
    const std::array<int, 3> mesh = {{1, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> field = {{0, 0, 0}};
    HybridFieldGeometry geometry;
    geometry.metric.assign(1, identity(2));
    geometry.source_dipole.assign(1, Matrix(2, 2));
    const HybridFiniteFieldOperator op(mesh, lattice, field, geometry);
    Matrix column(2, 1);
    column(0, 0) = 1.0;
    column(1, 0) = 1e-6;
    const KSpaceMatrices initial(1, column);
    KSpaceMatrices last_evaluated;
    int calls = 0;
    const auto material = [&](const KSpaceMatrices& state) {
        last_evaluated = state;
        Matrix gradient(2, 1);
        gradient(1, 0) = state[0](1, 0);
        const double energy = calls++ == 0 ? -100.0 : -99.999;
        return module_rt::MaterialEvaluation{energy, {gradient}};
    };
    module_rt::ImagTimeContinuation continuation;
    continuation.accept_stalled = [](const ImagTimeHybridResult& state, const int domain_rejections) {
        return domain_rejections == 0 && state.residual < 1e-5;
    };
    const KSpaceMatrices no_preconditioner;
    const module_rt::ImagTimeConvergenceCheck check;
    const auto result = module_rt::solve_imag_time_hybrid(op, material, initial, no_preconditioner, 1e-8,
                                                         10, check, nullptr, material, continuation);
    EXPECT_TRUE(result.approximate);
    EXPECT_EQ(result.iterations, 0);
    EXPECT_GT(calls, 2);
    EXPECT_NEAR(std::abs(last_evaluated[0](1, 0) - result.occupied[0](1, 0)), 0.0, 1e-15);
}

TEST(ImagTimeHybrid, GradientAuditSeparatesFieldAndMaterialAndRepeatsIdenticalState)
{
    const Chain model(7, 0.04, 0.22, reference);
    const auto field = model.field_operator();
    const auto material = [&](const KSpaceMatrices& c) { return model.material(c); };
    const auto audit = module_rt::audit_imag_time_direction(field, material, model.initial, 1e-5);
    EXPECT_NEAR(audit.analytical, audit.material_analytical + audit.field_analytical, 1e-12);
    EXPECT_NEAR(audit.numerical, audit.material_numerical + audit.field_numerical, 1e-8);
    EXPECT_NEAR(audit.material_analytical, audit.material_numerical, 1e-6);
    EXPECT_NEAR(audit.field_analytical, audit.field_numerical, 1e-6);
    EXPECT_NEAR(audit.repeat_energy_change, 0.0, 1e-12);
    EXPECT_NEAR(audit.repeat_material_change, 0.0, 1e-12);
    EXPECT_NEAR(audit.repeat_field_change, 0.0, 1e-12);
    EXPECT_NEAR(audit.repeat_residual, audit.analytical / 4.0, 1e-12);
}

TEST(ImagTimeHybrid, FourierDerivativeAndNativeMeshOrdering)
{
    const std::array<int, 3> mesh = {{5, 6, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{3.0, 0.1, 0.0}}, {{0.4, 5.0, 0.0}}, {{0.0, 0.0, 1.0}}}};
    const std::array<double, 3> field = {{0.1, 0.3, 0.0}};
    const auto strings = module_rt::spectral_k_strings(mesh, lattice, field);
    ASSERT_EQ(strings.size(), 11);
    EXPECT_EQ(strings[0].indices, (std::vector<int>{0, 1, 2, 3, 4}));
    EXPECT_EQ(strings[6].indices, (std::vector<int>{0, 5, 10, 15, 20, 25}));
    const std::array<double, 2> expected_frequency = {{0.33, 1.54}};
    for (const auto& string : strings)
    {
        const Matrix& d = string.derivative;
        EXPECT_LT(relative_norm(d + adjoint(d), d), 1e-13);
        Matrix fourier(d.nr, 1);
        Matrix exact(d.nr, 1);
        Matrix nyquist(d.nr, 1);
        for (int i = 0; i < d.nr; ++i)
        {
            const double theta = 2.0 * pi * (i + 0.27) / d.nr;
            fourier(i, 0) = std::sin(theta);
            exact(i, 0) = expected_frequency[string.axis] * std::cos(theta);
            nyquist(i, 0) = i % 2 == 0 ? 1.0 : -1.0;
        }
        EXPECT_LT(relative_norm(d * fourier - exact, exact), 1e-13);
        if (d.nr % 2 == 0)
        {
            EXPECT_LT(relative_norm(d * nyquist, nyquist), 1e-13);
        }
    }
}

TEST(ImagTimeHybrid, DiscreteCommutatorAndHermitianGradientOperator)
{
    const Chain model(7, 0.04, 0.22, reference);
    const auto op = model.field_operator();
    const auto state = op.evaluate(model.initial);
    const Matrix d = assemble_operator(model.initial, [&](const KSpaceMatrices& x) { return op.apply_derivative(state, x); });
    const Matrix s = assemble_operator(model.initial, [&](KSpaceMatrices x) {
        for (int i = 0; i < model.size; ++i)
        {
            x[i] = model.geometry.metric[i] * x[i];
        }
        return x;
    });
    const Matrix v = assemble_operator(model.initial, [&](const KSpaceMatrices& x) { return op.apply_dipole_closure(state, x); });
    const Matrix frozen = assemble_operator(model.initial, [&](const KSpaceMatrices& x) { return op.apply_frozen_field(state, x); });
    const Matrix u_potential = model.u_potential(model.occupation(model.initial));
    const Matrix full = assemble_operator(model.initial, [&](const KSpaceMatrices& x) {
        KSpaceMatrices result = op.apply_variational_field(model.initial, state, x);
        for (int i = 0; i < model.size; ++i)
        {
            const Matrix dftu = adjoint(model.projectors[i]) * u_potential * model.projectors[i];
            result[i] += (model.hamiltonian[i] + dftu) * x[i];
        }
        return result;
    });
    const double d_error = relative_norm(d + adjoint(d), d);
    const double v_error = relative_norm(v - adjoint(v) - imaginary * (d * s - s * d), v);
    const double frozen_error = relative_norm(frozen - adjoint(frozen), frozen);
    const double full_error = relative_norm(full - adjoint(full), full);
    RecordProperty("skew_error", scientific(d_error));
    RecordProperty("commutator_error", scientific(v_error));
    RecordProperty("frozen_hermiticity_error", scientific(frozen_error));
    RecordProperty("variational_hermiticity_error", scientific(full_error));
    EXPECT_LT(d_error, 1e-13);
    EXPECT_LT(v_error, 1e-12);
    EXPECT_LT(frozen_error, 1e-12);
    EXPECT_LT(full_error, 1e-12);
    const auto applied = op.apply_variational_field(model.initial, state, model.initial);
    for (int ik = 0; ik < model.size; ++ik)
    {
        EXPECT_LT(relative_norm(applied[ik] - state.gradient[ik], state.gradient[ik]), 1e-12);
    }
}

TEST(ImagTimeHybrid, IndependentOccupiedRotationsPreserveDensityEnergyForcesAndAction)
{
    const Chain model(9, 0.04, 0.22, reference);
    const auto op = model.field_operator();
    const auto initial = model.solve(model.initial);
    std::mt19937 generator(909);
    KSpaceMatrices rotations;
    KSpaceMatrices rotated(initial.occupied);
    for (int ik = 0; ik < model.size; ++ik)
    {
        rotations.push_back(random_unitary(generator));
        rotated[ik] = rotated[ik] * rotations[ik];
    }
    ImagTimeHybridResult transformed;
    transformed.occupied = rotated;
    transformed.field = op.evaluate(rotated);
    transformed.multipliers.resize(model.size);
    EXPECT_NEAR(transformed.field.energy, initial.field.energy, 1e-12);
    double max_gradient_error = 0.0;
    double max_density_error = 0.0;
    for (int ik = 0; ik < model.size; ++ik)
    {
        const Matrix density = initial.occupied[ik] * adjoint(initial.occupied[ik]);
        const Matrix new_density = rotated[ik] * adjoint(rotated[ik]);
        const Matrix gradient = initial.field.gradient[ik] * rotations[ik];
        max_gradient_error = std::max(max_gradient_error, relative_norm(transformed.field.gradient[ik] - gradient, gradient));
        max_density_error = std::max(max_density_error, relative_norm(new_density - density, density));
        transformed.multipliers[ik] = adjoint(rotations[ik]) * initial.multipliers[ik] * rotations[ik];
    }
    EXPECT_LT(max_gradient_error, 1e-10);
    EXPECT_LT(max_density_error, 1e-10);
    RecordProperty("max_gradient_covariance_error", scientific(max_gradient_error));
    RecordProperty("max_density_covariance_error", scientific(max_density_error));
    RecordProperty("energy_invariance_error_Ha", scientific(std::abs(transformed.field.energy - initial.field.energy)));
    double max_force_error = 0.0;
    for (int dof = 0; dof < 6; ++dof)
    {
        const double force_delta = model.force(transformed, dof, true).total() - model.force(initial, dof, true).total();
        max_force_error = std::max(max_force_error, std::abs(force_delta));
    }
    EXPECT_LT(max_force_error, 1e-10);
    RecordProperty("max_force_invariance_error_eV_per_A", scientific(max_force_error * force_au_to_ev_angstrom));
}

TEST(ImagTimeHybrid, PeriodicSewingPreservesDerivativeAcrossBoundary)
{
    Chain model(7, 0.04, 0.0, reference);
    const auto op = model.field_operator();
    const auto original = op.evaluate(model.initial);
    const auto action = op.apply_frozen_field(original, model.initial);
    const Matrix sewn_overlap = model.geometry.cross_overlap[0].back();
    EXPECT_GT(std::abs(sewn_overlap(2, 2).imag()), 0.1);
    std::rotate(model.geometry.cross_overlap[0].begin(), model.geometry.cross_overlap[0].begin() + 3,
                model.geometry.cross_overlap[0].end());
    std::rotate(model.geometry.metric.begin(), model.geometry.metric.begin() + 3, model.geometry.metric.end());
    std::rotate(model.geometry.source_dipole.begin(), model.geometry.source_dipole.begin() + 3,
                model.geometry.source_dipole.end());
    std::rotate(model.initial.begin(), model.initial.begin() + 3, model.initial.end());
    const auto shifted_op = model.field_operator();
    const auto shifted = shifted_op.evaluate(model.initial);
    const auto shifted_action = shifted_op.apply_frozen_field(shifted, model.initial);
    EXPECT_NEAR(original.energy, shifted.energy, 1e-12);
    for (int i = 0; i < model.size; ++i)
    {
        const int original_index = (i + 3) % model.size;
        EXPECT_LT(relative_norm(shifted_action[i] - action[original_index], action[original_index]), 1e-10);
    }
}

TEST(ImagTimeHybrid, ZeroFieldRecoversIndependentGeneralizedEigenstates)
{
    const Chain model(7, 0.0, 0.0, reference);
    KSpaceMatrices start(model.initial);
    for (Matrix& occupied : start)
    {
        occupied(2, 1) += Complex(0.08, -0.03);
    }
    const auto state = model.solve(start);
    const auto op = model.field_operator();
    const auto preconditioner = module_rt::make_imag_time_preconditioner(op.metric(), model.hamiltonian, 0.0, 0.05);
    const auto objective = [&model](const KSpaceMatrices& occupied) { return model.material(occupied); };
    const auto preconditioned = module_rt::solve_imag_time_hybrid(op, objective, start, preconditioner, 2e-12, 240);
    const auto energy_reference = model.material(model.initial);
    EXPECT_NEAR(state.energy, energy_reference.energy, 1e-12);
    EXPECT_NEAR(preconditioned.energy, energy_reference.energy, 1e-12);
    EXPECT_LT(preconditioned.residual, 1e-9);
    EXPECT_LT(state.residual, 1e-9);
    EXPECT_GT(state.iterations, 0);
    for (int ik = 0; ik < model.size; ++ik)
    {
        const Matrix expected = model.initial[ik] * adjoint(model.initial[ik]);
        const Matrix observed = state.occupied[ik] * adjoint(state.occupied[ik]);
        EXPECT_LT(relative_norm(observed - expected, expected), 1e-10);
    }
    for (int dof = 0; dof < 6; ++dof)
    {
        const double analytical = model.force(state, dof, true).total();
        const double reference_force = force_difference(model, state, dof, 1e-4);
        EXPECT_NEAR(analytical, reference_force, 1e-8);
    }
}

TEST(ImagTimeHybrid, AcceptsFreshStationaryStatesUntilPhysicalConvergence)
{
    const Chain model(7, 0.0, 0.0, reference);
    const auto op = model.field_operator();
    int material_calls = 0;
    int accepted_calls = 0;
    int last_material_call = 0;
    const auto objective = [&](const KSpaceMatrices& occupied) {
        ++material_calls;
        return model.material(occupied);
    };
    const auto converged = [&](const module_rt::ImagTimeHybridResult& state) {
        EXPECT_EQ(state.iterations, accepted_calls++);
        EXPECT_GT(material_calls, last_material_call);
        EXPECT_LT(state.residual, 1e-9);
        last_material_call = material_calls;
        return state.iterations == 5;
    };
    const KSpaceMatrices no_preconditioner;
    const auto result = module_rt::solve_imag_time_hybrid(op, objective, model.initial,
                                                         no_preconditioner, 1e-9, 6, converged);
    EXPECT_EQ(result.iterations, 5);
    EXPECT_EQ(accepted_calls, 6);
    accepted_calls = 0;
    EXPECT_THROW(module_rt::solve_imag_time_hybrid(op, objective, model.initial,
                                                   no_preconditioner, 1e-9, 4, converged), std::runtime_error);
    accepted_calls = 0;
    module_rt::ImagTimeContinuation relax;
    relax.accept_stalled = [](const ImagTimeHybridResult& state, int rejected) {
        return rejected == 0 && state.residual < 1e-5;
    };
    const auto approximate = module_rt::solve_imag_time_hybrid(op, objective, model.initial,
        no_preconditioner, 1e-9, 4, converged, nullptr, objective, relax);
    EXPECT_TRUE(approximate.approximate);
    EXPECT_EQ(approximate.iterations, 4);
}

TEST(ImagTimeHybrid, ThreeDimensionalAtomicLimitRetainsFieldAndSewing)
{
    const std::array<int, 3> mesh = {{5, 6, 7}};
    const std::array<double, 3> a = {{5.0, 6.0, 7.0}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{a[0], 0.0, 0.0}}, {{0.0, a[1], 0.0}}, {{0.0, 0.0, a[2]}}}};
    const std::array<double, 3> electric = {{0.01, 0.02, 0.03}};
    const std::array<double, 3> center = {{0.2, 1.3, 2.0}};
    const std::array<int, 3> strides = {{1, mesh[0], mesh[0] * mesh[1]}};
    double atomic_energy = 0.0;
    for (int axis = 0; axis < 3; ++axis)
    {
        atomic_energy += electric[axis] * center[axis];
    }
    const int kpoints = mesh[0] * mesh[1] * mesh[2];
    const Matrix ao = identity(1);
    HybridFieldGeometry geometry;
    geometry.metric.assign(kpoints, ao);
    geometry.source_dipole.assign(kpoints, atomic_energy * ao);
    KSpaceMatrices orbitals(kpoints, ao);
    for (int ik = 0; ik < kpoints; ++ik)
    {
        orbitals[ik](0, 0) = std::polar(1.0, 2.34 * ik * ik);
        for (int axis = 0; axis < 3; ++axis)
        {
            const int position = (ik / strides[axis]) % mesh[axis];
            const int next = position + 1;
            const double here = static_cast<double>(position) / mesh[axis];
            const double image = static_cast<double>(next) / mesh[axis];
            const Complex boundary_overlap = std::polar(1.0, -2.0 * pi * (image - here) * center[axis] / a[axis]);
            geometry.cross_overlap[axis].push_back(boundary_overlap * ao);
        }
    }
    const HybridFiniteFieldOperator field(mesh, lattice, electric, geometry);
    const auto evaluation = field.evaluate(orbitals);
    const auto action = field.apply_frozen_field(evaluation, orbitals);
    const Matrix zero(1, 1);
    KSpaceMatrices gradient(kpoints, zero);
    KSpaceMatrices metric_adjoint(kpoints, zero);
    double partitioned_energy = 0.0;
    for (int rank = 0; rank < 4; ++rank)
    {
        module_rt::ImagTimeExecution execution;
        execution.rank = rank;
        execution.ranks = 4;
        execution.threads = true;
        const HybridFiniteFieldOperator partition(mesh, lattice, electric, geometry, execution);
        const auto local = partition.evaluate(orbitals);
        partitioned_energy += local.energy;
        for (int ik = 0; ik < kpoints; ++ik)
        {
            gradient[ik] += local.gradient[ik];
            metric_adjoint[ik] += local.geometry_adjoint.metric[ik];
        }
    }
    EXPECT_NEAR(partitioned_energy, evaluation.energy, 1e-13);
    for (int ik = 0; ik < kpoints; ++ik)
    {
        EXPECT_LT(std::abs(gradient[ik](0, 0) - evaluation.gradient[ik](0, 0)), 1e-12);
        EXPECT_LT(std::abs(metric_adjoint[ik](0, 0) - evaluation.geometry_adjoint.metric[ik](0, 0)), 1e-12);
    }
    EXPECT_NEAR(evaluation.energy, atomic_energy, 1e-12);
    for (int ik = 0; ik < kpoints; ++ik)
    {
        EXPECT_LT(std::abs(action[ik](0, 0) - atomic_energy * orbitals[ik](0, 0)), 1e-12);
    }
}

TEST(ImagTimeHybrid, StationarySpinorSocUForceConvergesWithFiniteDisplacement)
{
    const Chain model(7, 0.035, 0.27, reference);
    const auto solution = model.solve(model.initial);
    const Matrix ns = model.occupation(solution.occupied);
    ASSERT_GT(std::abs(ns(0, 1).imag()), 1e-4);
    EXPECT_NEAR(real_trace(ns), real_trace(adjoint(ns)), 1e-13);
    EXPECT_LT(solution.residual, 1e-9);
    double coarse_max = 0.0;
    double refined_max = 0.0;
    double omit_metric_max = 0.0;
    double omit_link_max = 0.0;
    double omit_u_max = 0.0;
    for (int dof = 0; dof < 6; ++dof)
    {
        const auto force = model.force(solution, dof, true);
        const double coarse = force_difference(model, solution, dof, 0.01);
        const double refined = force_difference(model, solution, dof, 0.0001);
        coarse_max = std::max(coarse_max, std::abs(force.total() - coarse));
        refined_max = std::max(refined_max, std::abs(force.total() - refined));
        omit_metric_max = std::max(omit_metric_max, std::abs(force.total() - force.field_metric - refined));
        omit_link_max = std::max(omit_link_max, std::abs(force.total() - force.field_link - refined));
        const double no_u = model.force(solution, dof, false).total();
        omit_u_max = std::max(omit_u_max, std::abs(no_u - refined));
    }
    RecordProperty("coarse_force_error_eV_per_A", scientific(coarse_max * force_au_to_ev_angstrom));
    RecordProperty("refined_force_error_eV_per_A", scientific(refined_max * force_au_to_ev_angstrom));
    RecordProperty("omit_metric_error_eV_per_A", scientific(omit_metric_max * force_au_to_ev_angstrom));
    RecordProperty("omit_link_error_eV_per_A", scientific(omit_link_max * force_au_to_ev_angstrom));
    RecordProperty("omit_U_force_error_eV_per_A", scientific(omit_u_max * force_au_to_ev_angstrom));
    RecordProperty("solved_orbital_residual_Ha", scientific(solution.residual));
    EXPECT_LT(coarse_max * force_au_to_ev_angstrom, 1e-4);
    EXPECT_LT(refined_max * force_au_to_ev_angstrom, 1e-5);
    EXPECT_LT(refined_max, 0.05 * coarse_max);
    EXPECT_GT(omit_metric_max, 100.0 * refined_max);
    EXPECT_GT(omit_link_max, 100.0 * refined_max);
    EXPECT_GT(omit_u_max, 100.0 * refined_max);
}

TEST(ImagTimeHybrid, DelocalizedSpinorResponseApproachesIndependentBerryLoopDerivative)
{
    // The independent Berry loop has a finite-grid truncation error. Resolve
    // it more finely instead of relaxing the existing absolute error bound.
    const std::array<int, 3> sizes = {{9, 19, 49}};
    double first_error = 0.0;
    double final_error = 0.0;
    for (const int size : sizes)
    {
        const Chain model(size, 0.04, 0.0, reference);
        const auto op = model.field_operator();
        const auto state = op.evaluate(model.initial);
        const double small = 1e-5;
        KSpaceMatrices plus(model.initial);
        KSpaceMatrices minus(model.initial);
        double analytical = 0.0;
        for (int ik = 0; ik < size; ++ik)
        {
            const double theta = 2.0 * pi * (ik + 0.21) / size;
            Matrix move(4, 2);
            move(2, 0) = std::polar(0.31, theta);
            move(3, 1) = std::polar(0.25, -theta);
            move(3, 0) = 0.13 * imaginary;
            const Matrix& occupied = model.initial[ik];
            const Matrix occupied_component = adjoint(occupied) * model.geometry.metric[ik] * move;
            move -= occupied * occupied_component;
            plus[ik] += small * move;
            minus[ik] -= small * move;
            analytical += 2.0 * real_trace(adjoint(state.gradient[ik]) * move) / size;
        }
        const double trial_value_plus = op.evaluate(plus).energy;
        const double trial_value_minus = op.evaluate(minus).energy;
        const double finite_difference = (trial_value_plus - trial_value_minus) / (2.0 * small);
        const double berry_difference = (berry_reference(model, plus) - berry_reference(model, minus)) / (2.0 * small);
        const double error = std::abs(analytical - berry_difference);
        const std::string property = "Berry_gradient_difference_N" + std::to_string(size);
        RecordProperty(property, scientific(error));
        EXPECT_NEAR(finite_difference, analytical, 1e-9);
        EXPECT_GT(std::abs(analytical), 1e-4);
        if (size == sizes.front())
        {
            first_error = error;
        }
        final_error = error;
    }
    EXPECT_LT(final_error, 0.15 * first_error);
    EXPECT_LT(final_error, 3e-5);
    RecordProperty("coarse_Berry_gradient_difference", scientific(first_error));
    RecordProperty("refined_Berry_gradient_difference", scientific(final_error));
}

TEST(ImagTimeHybrid, RejectsSingularOccupiedLinksAndWilsonBranchCut)
{
    const Matrix occupied = identity(2);
    const KSpaceMatrices spinors(3, occupied);
    KSpaceMatrices overlap(3, occupied);
    overlap[0](0, 0) = 0.0;
    EXPECT_THROW(module_rt::PeriodicOccupiedFrame(spinors, overlap), std::domain_error);
    overlap[0](0, 0) = -1.0;
    EXPECT_THROW(module_rt::PeriodicOccupiedFrame(spinors, overlap), std::domain_error);
}

TEST(ImagTimeHybrid, FrozenWilsonBranchIsContinuousAcrossPrincipalCut)
{
    const Matrix occupied = identity(2);
    const KSpaceMatrices spinors(3, occupied);
    KSpaceMatrices overlap(3, occupied);
    overlap[0](0, 0) = -1.0;
    const module_rt::PeriodicOccupiedFrame reference(spinors, overlap, nullptr);
    const double step = 1e-7;
    overlap[0](0, 0) = -std::polar(1.0, step);
    const module_rt::PeriodicOccupiedFrame plus(spinors, overlap, &reference);
    overlap[0](0, 0) = -std::polar(1.0, -step);
    const module_rt::PeriodicOccupiedFrame minus(spinors, overlap, &reference);
    const Complex derivative = (plus.transport()[1](0, 0) - minus.transport()[1](0, 0)) / (2.0 * step);
    const Complex expected = (2.0 / 3.0) * imaginary * reference.transport()[1](0, 0);
    EXPECT_LT(std::abs(derivative - expected), 1e-8);
    EXPECT_LT(std::abs(plus.transport()[1](0, 0) - minus.transport()[1](0, 0)), 2e-7);
}

TEST(ImagTimeHybrid, RelabellingOneAOAcrossCellEdgePreservesEnergyAndGradient)
{
    // At N=4 a translated m=1 mode falls exactly on the Nyquist mode.
    const std::array<int, 3> mesh = {{4, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> electric = {{0.013, 0, 0}};
    HybridFieldGeometry geometry;
    geometry.metric.assign(4, identity(2));
    geometry.source_dipole.assign(4, Matrix(2, 2));
    geometry.cross_overlap[0].assign(4, identity(2));
    KSpaceMatrices original;
    KSpaceMatrices shifted;
    for (int j = 0; j < 4; ++j)
    {
        const auto phase = std::polar(1.0, j * pi / 2);
        Matrix c(2, 1);
        c(0, 0) = std::sqrt(0.75);
        c(1, 0) = 0.5 * phase;
        original.push_back(c);
        c(1, 0) *= phase;
        shifted.push_back(c);
    }
    const HybridFiniteFieldOperator before(mesh, lattice, electric, geometry);
    const auto expected = before.evaluate(original);
    geometry.ao_images[0] = {0, 1};
    for (int j = 0; j < 4; ++j)
    {
        geometry.source_dipole[j](1, 1) = electric[0];
        geometry.cross_overlap[0][j](1, 1) = -imaginary;
    }
    const HybridFiniteFieldOperator after(mesh, lattice, electric, geometry);
    const auto actual = after.evaluate(shifted);
    EXPECT_NEAR(actual.energy, expected.energy, 1e-13);
    for (int j = 0; j < 4; ++j)
    {
        const auto phase = std::polar(1.0, j * pi / 2);
        EXPECT_LT(std::abs(actual.gradient[j](0, 0) - expected.gradient[j](0, 0)), 1e-12);
        EXPECT_LT(std::abs(actual.gradient[j](1, 0) - phase * expected.gradient[j](1, 0)), 1e-12);
    }
}

TEST(ImagTimeHybrid, IonicContinuationRetainsTheLiftWhenTheOldCutIsCrossed)
{
    const Matrix unit = identity(2);
    const KSpaceMatrices spinors(3, unit);
    KSpaceMatrices overlap(3, unit);
    const double delta = 1e-4;
    overlap[0](0, 0) = std::polar(1.0, pi - delta);
    const module_rt::PeriodicOccupiedFrame initial(spinors, overlap);
    overlap[0](0, 0) = std::polar(1.0, pi + delta);
    const module_rt::PeriodicOccupiedFrame old_cut(spinors, overlap, &initial);
    const module_rt::PeriodicOccupiedFrame continued(spinors, overlap, initial);
    EXPECT_GT(std::abs(old_cut.transport()[1](0, 0) - initial.transport()[1](0, 0)), 1.0);
    EXPECT_LT(std::abs(continued.transport()[1](0, 0) - initial.transport()[1](0, 0)), 2e-4);
    EXPECT_NEAR(std::abs(continued.transport()[1](1, 1) - initial.transport()[1](1, 1)), 0.0, 1e-12);
}

TEST(ImagTimeHybrid, RestartRestoresAnUnwrappedWilsonLiftAtFixedGeometry)
{
    const std::array<int, 3> mesh = {{5, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> electric = {{0.013, 0, 0}};
    HybridFieldGeometry geometry;
    geometry.metric.assign(5, identity(2));
    geometry.source_dipole.assign(5, Matrix(2, 2));
    geometry.cross_overlap[0].assign(5, identity(2));
    Matrix c(2, 1);
    c(0, 0) = 1.0;
    const KSpaceMatrices occupied(5, c);
    const HybridFiniteFieldOperator field(mesh, lattice, electric, geometry);
    const auto principal = field.evaluate(occupied);
    const std::vector<double> lifted = {2.0 * pi};
    const auto continued = field.continue_ionic_branch(occupied, lifted);
    const auto saved = field.ionic_phases(continued, 1);
    ASSERT_EQ(saved.size(), 1u);
    EXPECT_NEAR(saved.front(), lifted.front(), 1e-12);
    EXPECT_NEAR(std::abs(continued.energy - principal.energy), electric[0], 1e-12);
    const auto restored = field.continue_ionic_branch(occupied, saved);
    EXPECT_NEAR(restored.energy, continued.energy, 1e-13);
    EXPECT_LT(relative_norm(restored.gradient[0] - continued.gradient[0], continued.gradient[0]), 1e-12);
    const std::vector<double> incomplete;
    EXPECT_THROW(field.continue_ionic_branch(occupied, incomplete), std::invalid_argument);

    // Reusing a chart across a finite displacement must not lose a winding.
    const double delta = 0.01;
    geometry.cross_overlap[0][0](0, 0) = std::polar(1.0, pi - delta);
    const HybridFiniteFieldOperator before(mesh, lattice, electric, geometry);
    auto reference_chart = before.evaluate(occupied);
    reference_chart.frames[0] = std::make_shared<module_rt::PeriodicOccupiedFrame>(
        occupied, geometry.cross_overlap[0]);
    geometry.cross_overlap[0][0](0, 0) = std::polar(1.0, pi + delta);
    const HybridFiniteFieldOperator after(mesh, lattice, electric, geometry);
    const auto trial = after.evaluate(occupied, &reference_chart);
    const auto old_phases = before.ionic_phases(reference_chart, 1);
    const auto trial_phases = after.ionic_phases(trial, 1);
    EXPECT_NEAR(trial_phases[0] - old_phases[0], 2.0 * delta, 1e-12);
}

TEST(ImagTimeHybrid, InitialWilsonCutDoesNotSplitNearbyEigenphases)
{
    const Matrix unit = identity(2);
    const KSpaceMatrices spinors(3, unit);
    KSpaceMatrices overlap(3, unit);
    const double epsilon = 1e-5;
    overlap[0](0, 0) = -std::polar(1.0, -epsilon);
    overlap[0](1, 1) = -std::polar(1.0, epsilon);
    const module_rt::PeriodicOccupiedFrame reference(spinors, overlap, nullptr);
    const module_rt::PeriodicOccupiedFrame explicit_wide(spinors, overlap, nullptr, true);
    EXPECT_LT(relative_norm(reference.transport()[1] - explicit_wide.transport()[1], reference.transport()[1]), 1e-13);
    EXPECT_LT(std::abs(reference.transport()[1](0, 0) - reference.transport()[1](1, 1)), 2e-5);
    overlap[0](0, 0) = -std::polar(1.0, epsilon);
    const module_rt::PeriodicOccupiedFrame crossed(spinors, overlap, &reference);
    EXPECT_LT(std::abs(crossed.transport()[1](0, 0) - reference.transport()[1](0, 0)), 2e-5);
}

TEST(ImagTimeHybrid, ComparableWilsonGapsPreserveTheInitialBranchUnderNoise)
{
    const Matrix unit = identity(2);
    const KSpaceMatrices spinors(3, unit);
    KSpaceMatrices overlap(3, unit);
    overlap[0](0, 0) = -1.0;
    const module_rt::PeriodicOccupiedFrame reference(spinors, overlap, nullptr, true);
    for (const double perturbation : {-1e-12, 1e-12})
    {
        overlap[0](0, 0) = -std::polar(1.0, perturbation);
        const module_rt::PeriodicOccupiedFrame noisy(spinors, overlap, nullptr, true);
        EXPECT_LT(relative_norm(noisy.transport()[1] - reference.transport()[1], reference.transport()[1]), 1e-10);
    }
}

TEST(ImagTimeHybrid, DefaultWideGapPreservesPrincipalBranchForBothFieldSigns)
{
    const Matrix unit = identity(2);
    const KSpaceMatrices spinors(3, unit);
    for (const double sign : {-1.0, 1.0})
    {
        KSpaceMatrices overlap(3, unit);
        overlap[0](0, 0) = std::polar(1.0, sign * 0.31);
        overlap[0](1, 1) = std::polar(1.0, sign * 1.17);
        const module_rt::PeriodicOccupiedFrame automatic(spinors, overlap, nullptr);
        const module_rt::PeriodicOccupiedFrame principal(spinors, overlap);
        EXPECT_LT(relative_norm(automatic.transport()[1] - principal.transport()[1], principal.transport()[1]), 1e-13);
    }
}

TEST(ImagTimeHybrid, DefaultNarrowCutBreaksGapTiesDeterministically)
{
    const Matrix unit = identity(4);
    const KSpaceMatrices spinors(3, unit);
    KSpaceMatrices overlap(3, unit);
    const double pi = std::acos(-1.0);
    const double phases[4] = {-pi + 1e-5, -1.0, 1.0, pi - 1e-5};
    for (int band = 0; band < 4; ++band) { overlap[0](band, band) = std::polar(1.0, phases[band]); }
    const module_rt::PeriodicOccupiedFrame reference(spinors, overlap, nullptr);
    for (const double noise : {-1e-12, 1e-12})
    {
        overlap[0](1, 1) = std::polar(1.0, phases[1] + noise);
        const module_rt::PeriodicOccupiedFrame noisy(spinors, overlap, nullptr);
        EXPECT_LT(relative_norm(noisy.transport()[1] - reference.transport()[1], reference.transport()[1]), 1e-10);
    }
}

TEST(ImagTimeHybrid, WavefunctionCompletionPreservesOccupiedColumnsAndMetric)
{
    Matrix s = identity(4);
    s(0, 0) = 1.15;
    s(1, 1) = 0.91;
    Matrix mother = identity(4);
    mother(0, 0) = 1.0 / std::sqrt(1.15);
    mother(1, 1) = 1.0 / std::sqrt(0.91);
    Matrix occupied(4, 2);
    occupied(0, 0) = 0.98 * mother(0, 0);
    occupied(2, 0) = std::sqrt(1.0 - 0.98 * 0.98) * imaginary;
    occupied(1, 1) = 0.95 * mother(1, 1);
    occupied(3, 1) = std::sqrt(1.0 - 0.95 * 0.95);
    const auto complete = module_rt::complete_s_metric_columns({occupied}, {mother}, {s});
    const Matrix gram = adjoint(complete.front()) * s * complete.front();
    EXPECT_LT(relative_norm(gram - identity(4), gram), 1e-13);
    for (int row = 0; row < occupied.nr; ++row)
    {
        for (int band = 0; band < occupied.nc; ++band)
        {
            EXPECT_EQ(complete.front()(row, band), occupied(row, band));
        }
    }
}
TEST(ImagTimeHybrid, OwnedKStringsRecoverSerialGradientAndGeometry)
{
    const Position positions = {{0.02, -0.01, 0.03, -0.01, 0.02, -0.02}};
    const Chain model(7, 0.013, 0.2, positions);
    const auto serial = model.field_operator().evaluate(model.initial);
    const std::array<int, 3> mesh = {{7, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{cell, 0, 0}}, {{0, cell, 0}}, {{0, 0, cell}}}};
    const std::array<double, 3> electric = {{model.field, 0, 0}};
    const Matrix zero(4, 2);
    KSpaceMatrices gradient(7, zero);
    double energy = 0.0;
    for (int rank = 0; rank < 4; ++rank)
    {
        module_rt::ImagTimeExecution execution;
        execution.rank = rank;
        execution.ranks = 4;
        execution.threads = true;
        const HybridFiniteFieldOperator distributed(mesh, lattice, electric, model.geometry, execution);
        const auto part = distributed.evaluate(model.initial);
        const auto orbital_only = distributed.evaluate(model.initial, &part, false);
        EXPECT_TRUE(orbital_only.geometry_adjoint.metric.empty());
        EXPECT_TRUE(orbital_only.geometry_adjoint.source_dipole.empty());
        energy += part.energy;
        for (int ik = 0; ik < 7; ++ik)
        {
            gradient[ik] += part.gradient[ik];
            EXPECT_LT(relative_norm(part.gradient[ik] - orbital_only.gradient[ik], serial.gradient[ik]), 1e-13);
        }
    }
    EXPECT_NEAR(energy, serial.energy, 1e-13);
    for (int ik = 0; ik < 7; ++ik)
    {
        EXPECT_LT(relative_norm(gradient[ik] - serial.gradient[ik], serial.gradient[ik]), 1e-13);
    }
}

TEST(ImagTimeHybrid, EmptyOwnersTakeTheCollectiveErrorCategory)
{
    module_rt::ImagTimeExecution execution;
    execution.rank = 3;
    execution.ranks = 4;
    const auto no_work = [](int) { FAIL() << "Empty owner executed a kernel"; };
    execution.maximum = [](int& failure) { failure = 1; };
    EXPECT_THROW(execution.for_each(1, no_work), std::domain_error);
    execution.maximum = [](int& failure) { failure = 2; };
    EXPECT_THROW(execution.for_each(1, no_work), std::runtime_error);
}

} // namespace
