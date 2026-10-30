#include "../shg_compensation_step.h"
#include "../accepted_curvature_time_folding.h"
#include "../evolve_psi.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
const Complex imaginary(0.0, 1.0);

Matrix identity()
{
    return {1.0, 0.0, 0.0, 1.0};
}

Matrix diagonal(const double first, const double second)
{
    return {first, 0.0, 0.0, second};
}

Matrix product(const Matrix& a, const Matrix& b)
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

Matrix scale(Matrix a, const Complex weight)
{
    for (auto& value : a) { value *= weight; }
    return a;
}

Matrix add(Matrix a, const Matrix& b, const Complex weight = 1.0)
{
    for (int i = 0; i < 4; ++i) { a[i] += weight * b[i]; }
    return a;
}

Matrix inverse(const Matrix& a)
{
    const Complex determinant = a[0] * a[3] - a[1] * a[2];
    if (std::abs(determinant) < 1e-14) { throw std::logic_error("Singular analytic fixture"); }
    return scale(Matrix{a[3], -a[1], -a[2], a[0]}, 1.0 / determinant);
}

double distance(const Matrix& a, const Matrix& b)
{
    if (a.size() != b.size()) { throw std::logic_error("Analytic fixture shape mismatch"); }
    double result = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) { result = std::hypot(result, std::abs(a[i] - b[i])); }
    return result;
}

void expect_matrix(const Matrix& actual, const Matrix& expected, const double tolerance = 2e-11)
{
    ASSERT_EQ(actual.size(), expected.size());
    EXPECT_LT(distance(actual, expected), tolerance);
}

struct AnalyticStage
{
    double a0 = 0.31;
    double e0 = 0.4;
    double edot = 0.27;
    double eddot = -0.19;
    double omega = 0.7;
    const std::array<double, 2> beta{{0.25, -0.35}};
    const std::array<double, 2> radius{{1.3, 1.7}};

    Matrix rotate(const Matrix& a) const
    {
        const double c = std::cos(0.31);
        const double s = std::sin(0.31);
        const Matrix u{c, s, -s, c};
        const Matrix transpose{c, -s, s, c};
        return product(product(u, a), transpose);
    }

    double potential(const double time) const
    {
        return a0 - e0 * time - edot * time * time / 2.0 - eddot * time * time * time / 6.0;
    }

    double field(const double time) const
    {
        return e0 + edot * time + eddot * time * time / 2.0;
    }

    Matrix intrinsic_root(const double a) const
    {
        return diagonal(radius[0] * std::exp(beta[0] * a), radius[1] * std::exp(beta[1] * a));
    }

    Matrix root_at(const double a) const { return rotate(intrinsic_root(a)); }
    Matrix metric_at(const double a) const { return product(root_at(a), root_at(a)); }
    Matrix intrinsic_f() const { return {0.0, -imaginary * omega, -imaginary * omega, 0.0}; }

    Matrix hamiltonian_ha(const double a, const double time) const
    {
        const auto r = intrinsic_root(a);
        auto b = scale(product(product(r, intrinsic_f()), r), imaginary);
        b[0] += imaginary * field(time) * beta[0] * r[0] * r[0];
        b[3] += imaginary * field(time) * beta[1] * r[3] * r[3];
        return rotate(b);
    }

    Matrix actual_h_ry(const double h) const
    {
        const double common_a = (potential(-h / 2.0) + potential(h / 2.0)) / 2.0;
        // Ry = 2 Ha, so twice the endpoint average is the endpoint sum.
        return add(hamiltonian_ha(common_a, -h / 2.0), hamiltonian_ha(common_a, h / 2.0));
    }

    Matrix stage_s(const double h) const
    {
        return metric_at((potential(-h / 2.0) + potential(h / 2.0)) / 2.0);
    }

    module_rt::AcceptedCurvatureFoldedJets jets() const
    {
        // Exact derivatives at t=0 of R(t), S(t)=R(t)^2 and
        // B(t)=i R F R-i R Rdot. Thus Qdot=F Q exactly, with constant F.
        std::array<Matrix, 4> r;
        r[0] = intrinsic_root(a0);
        for (int order = 1; order < 4; ++order) { r[order] = Matrix(4); }
        for (int j = 0; j < 2; ++j)
        {
            const int i = 3 * j;
            const double first = -beta[j] * e0;
            r[1][i] = r[0][i] * first;
            r[2][i] = r[0][i] * (first * first - beta[j] * edot);
            r[3][i] = r[0][i] * (first * first * first
                - 3.0 * first * beta[j] * edot - beta[j] * eddot);
        }
        const Matrix f = intrinsic_f();
        const Matrix s0 = product(r[0], r[0]);
        const Matrix s1 = scale(product(r[0], r[1]), 2.0);
        const Matrix s2 = scale(add(product(r[1], r[1]), product(r[0], r[2])), 2.0);
        const Matrix s3 = scale(add(scale(product(r[1], r[2]), 3.0), product(r[0], r[3])), 2.0);
        const Matrix b0 = scale(add(product(product(r[0], f), r[0]), product(r[0], r[1]), -1.0), imaginary);
        Matrix b1 = add(product(product(r[1], f), r[0]), product(product(r[0], f), r[1]));
        b1 = add(b1, add(product(r[1], r[1]), product(r[0], r[2])), -1.0);
        b1 = scale(b1, imaginary);
        Matrix b2 = add(product(product(r[2], f), r[0]), product(product(r[0], f), r[2]));
        b2 = add(b2, product(product(r[1], f), r[1]), 2.0);
        b2 = add(b2, add(scale(product(r[1], r[2]), 3.0), product(r[0], r[3])), -1.0);
        b2 = scale(b2, imaginary);
        Matrix shift_s(4);
        Matrix shift_b(4);
        Matrix fixed_b2(4);
        for (int column = 0; column < 2; ++column)
        {
            for (int row = 0; row < 2; ++row)
            {
                const int i = row + 2 * column;
                shift_s[i] = edot * (beta[row] + beta[column]) * s0[i];
                shift_b[i] = edot * (beta[row] + beta[column]) * b0[i];
            }
            fixed_b2[3 * column] = imaginary * eddot * beta[column] * s0[3 * column];
        }
        module_rt::AcceptedCurvatureFoldedJets result;
        result.hamiltonian.total_derivatives = {{rotate(b0), rotate(b1), rotate(b2)}};
        result.overlap.total_derivatives = {{rotate(s0), rotate(s1), rotate(s2)}};
        result.overlap_third.third_derivative = rotate(s3);
        result.hamiltonian.fixed_phase_second_derivative = rotate(fixed_b2);
        result.hamiltonian.phase_shift = rotate(shift_b);
        result.overlap.phase_shift = rotate(shift_s);
        result.overlap.fixed_phase_second_derivative = Matrix(4);
        return result;
    }

    Matrix analytic_defect() const
    {
        // Closed two-state expression for cubic coefficient of
        // R(+h/2) Cayley(h L0+h^3 L2) R(-h/2)^-1 minus exp(h F).
        // Work in the diagonal-root coordinates, then rotate the answer.
        const Matrix f = intrinsic_f();
        const Matrix j = diagonal(-beta[0] * e0, -beta[1] * e0);
        const Matrix t = diagonal(beta[0] * beta[0] * e0 * e0 - beta[0] * edot,
                                  beta[1] * beta[1] * e0 * e0 - beta[1] * edot);
        Matrix u(4);
        for (int k = 0; k < 2; ++k)
        {
            const double v = -beta[k] * e0;
            u[3 * k] = v * v * v - 3.0 * v * beta[k] * edot - beta[k] * eddot;
        }
        const Matrix g = add(f, j, -1.0);
        Matrix q(4);
        q[0] = beta[0] * eddot / 8.0;
        q[3] = beta[1] * eddot / 8.0;
        q[1] = -edot * (beta[0] - beta[1]) * f[1] / 8.0;
        q[2] = -edot * (beta[1] - beta[0]) * f[2] / 8.0;
        const Matrix a1 = scale(j, 0.5);
        const Matrix a2 = scale(t, 0.125);
        const Matrix a3 = scale(u, 1.0 / 48.0);
        const Matrix b1 = a1;
        const Matrix b2 = add(scale(product(j, j), 0.25), t, -0.125);
        Matrix b3 = scale(product(product(j, j), j), 0.125);
        b3 = add(b3, product(j, t), -0.125);
        b3 = add(b3, u, 1.0 / 48.0);
        const Matrix g2 = product(g, g);
        Matrix cubic = add(scale(product(g2, g), 0.25), q);
        const std::array<const Matrix*, 2> endpoint_terms{{&a3, &b3}};
        for (const Matrix* term : endpoint_terms) { cubic = add(cubic, *term); }
        cubic = add(cubic, product(a2, g));
        cubic = add(cubic, product(a2, b1));
        cubic = add(cubic, product(a1, g2), 0.5);
        cubic = add(cubic, product(g2, b1), 0.5);
        cubic = add(cubic, product(a1, b2));
        cubic = add(cubic, product(g, b2));
        cubic = add(cubic, product(product(a1, g), b1));
        cubic = add(cubic, product(product(f, f), f), -1.0 / 6.0);
        return rotate(cubic);
    }

    Matrix raw_map(const double h) const
    {
        const auto lc = scale(product(inverse(stage_s(h)), actual_h_ry(h)), -imaginary / 2.0);
        const auto cayley = product(inverse(add(identity(), lc, -h / 2.0)), add(identity(), lc, h / 2.0));
        return product(product(root_at(potential(h / 2.0)), cayley), inverse(root_at(potential(-h / 2.0))));
    }

    Matrix exact_map(const double h) const
    {
        return rotate(Matrix{std::cos(omega * h), -imaginary * std::sin(omega * h),
                             -imaginary * std::sin(omega * h), std::cos(omega * h)});
    }

    Matrix numerical_defect(const double h) const
    {
        auto odd = add(raw_map(h), raw_map(-h), -1.0);
        odd = add(odd, exact_map(h), -1.0);
        odd = add(odd, exact_map(-h));
        return scale(odd, 1.0 / (2.0 * h * h * h));
    }
};

module_rt::ActualMapDefectParallelInput prepare_dense(const AnalyticStage& model, const double h,
                                                     const module_rt::AcceptedCurvatureFoldedJets& jets)
{
    const module_rt::ShgCompensationPreparationSettings settings;
    return module_rt::prepare_shg_compensation_dense(2, jets, model.metric_at(model.potential(-h / 2.0)),
        model.actual_h_ry(h), model.stage_s(h), model.metric_at(model.potential(h / 2.0)), h, settings);
}
}

TEST(ShgCompensationStep, UsesActualArithmeticStageAndIndependentPhysicalCubicDefect)
{
    const AnalyticStage model;
    const auto jets = model.jets();
    const auto original_h = jets.hamiltonian.total_derivatives;
    const auto original_s = jets.overlap.total_derivatives;
    const auto expected_k = model.analytic_defect();
    const auto richardson = scale(add(scale(model.numerical_defect(0.01), 4.0),
                                      model.numerical_defect(0.02), -1.0), 1.0 / 3.0);
    expect_matrix(richardson, expected_k, 2e-7);
    Matrix previous_lc;
    for (const double h : {0.32, 0.16})
    {
        const auto actual = prepare_dense(model, h, jets);
        const auto expected_lc = scale(product(inverse(model.stage_s(h)), model.actual_h_ry(h)), -imaginary / 2.0);
        expect_matrix(actual.coefficient_generator, expected_lc);
        expect_matrix(actual.physical_defect, expected_k);
        expect_matrix(actual.frames.left_root, model.root_at(model.potential(-h / 2.0)));
        expect_matrix(actual.frames.right_root, model.root_at(model.potential(h / 2.0)));
        const double common_a = (model.potential(-h / 2.0) + model.potential(h / 2.0)) / 2.0;
        expect_matrix(actual.frames.stage_root, model.root_at(common_a));
        expect_matrix(product(actual.frames.stage_inverse_root, actual.frames.stage_root), identity());
        EXPECT_DOUBLE_EQ(actual.timestep_ha, h);
        const auto midpoint_l0 = scale(product(inverse(jets.overlap.total_derivatives[0]),
                                               jets.hamiltonian.total_derivatives[0]), -imaginary);
        EXPECT_GT(distance(actual.coefficient_generator, midpoint_l0), 1e-5);
        if (!previous_lc.empty()) { EXPECT_GT(distance(actual.coefficient_generator, previous_lc), 1e-5); }
        previous_lc = actual.coefficient_generator;
    }
    EXPECT_EQ(jets.hamiltonian.total_derivatives, original_h);
    EXPECT_EQ(jets.overlap.total_derivatives, original_s);
}

TEST(ShgCompensationStep, RejectsStaleOrWrongUnitJetsAndInvalidDenseInputs)
{
    const AnalyticStage model;
    auto jets = model.jets();
    const double h = 0.16;
    const auto good = prepare_dense(model, h, jets);
    jets.hamiltonian_third.third_derivative = Matrix(4, std::numeric_limits<double>::quiet_NaN());
    // No E''' was provided: the H-third placeholder is not consumed.
    expect_matrix(prepare_dense(model, h, jets).physical_defect, good.physical_defect);
    jets = model.jets();
    jets.overlap_third.third_derivative.clear();
    EXPECT_THROW(prepare_dense(model, h, jets), std::exception);
    jets = model.jets();
    jets.overlap_third.third_derivative = Matrix(4);
    EXPECT_THROW(prepare_dense(model, h, jets), std::exception);
    jets = model.jets();
    jets.hamiltonian.total_derivatives[1] = jets.hamiltonian.total_derivatives[0];
    EXPECT_THROW(prepare_dense(model, h, jets), std::exception);
    jets = model.jets();
    for (auto& derivative : jets.hamiltonian.total_derivatives) { derivative = scale(derivative, 2.0); }
    EXPECT_THROW(prepare_dense(model, h, jets), std::exception);
    jets = model.jets();
    jets.hamiltonian.phase_shift[0] = Complex(0.0, std::numeric_limits<double>::infinity());
    EXPECT_THROW(prepare_dense(model, h, jets), std::exception);
    jets = model.jets();
    auto stage_h = model.actual_h_ry(h);
    auto stage_s = model.stage_s(h);
    auto left_s = model.metric_at(model.potential(-h / 2.0));
    auto right_s = model.metric_at(model.potential(h / 2.0));
    module_rt::ShgCompensationPreparationSettings settings;
    const auto run = [&](const int n, const double dt) {
        return module_rt::prepare_shg_compensation_dense(n, jets, left_s, stage_h, stage_s, right_s, dt, settings);
    };
    stage_h.pop_back();
    EXPECT_THROW(run(2, h), std::exception);
    stage_h = model.actual_h_ry(h);
    stage_h[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(run(2, h), std::exception);
    stage_h = model.actual_h_ry(h);
    stage_s[0] = -10.0;
    EXPECT_THROW(run(2, h), std::exception);
    stage_s = model.stage_s(h);
    EXPECT_THROW(run(0, h), std::exception);
    EXPECT_THROW(run(std::numeric_limits<int>::max(), h), std::exception);
    EXPECT_THROW(run(2, 0.0), std::exception);
    EXPECT_THROW(run(2, std::numeric_limits<double>::infinity()), std::exception);
    settings.solve.relaxation = 0.0;
    EXPECT_THROW(run(2, h), std::exception);
    settings = module_rt::ShgCompensationPreparationSettings();
    settings.roots.eigenvalue_floor = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(run(2, h), std::exception);
}

#ifdef __MPI
namespace
{
struct Grid
{
    Grid(const int process_count, const int basis_size = 2)
    {
        Cblacs_get(-1, 0, &context);
        std::vector<int> ranks(process_count);
        // On MPI2, grid (0,0) is world rank one, not world rank zero.
        for (int i = 0; i < process_count; ++i) { ranks[i] = process_count - i - 1; }
        Cblacs_gridmap(&context, ranks.data(), 1, 1, process_count);
        layout.set(basis_size, basis_size, 1, context);
    }
    ~Grid() { Cblacs_gridexit(context); }
    int context = 0;
    Parallel_Orbitals layout;

    bool root() const { return layout.get_coord_row() == 0 && layout.get_coord_col() == 0; }

    Matrix pack(const Matrix& global) const
    {
        Matrix local(static_cast<std::size_t>(layout.nloc));
        for (int column = 0; column < layout.ncol; ++column)
        {
            for (int row = 0; row < layout.nrow; ++row)
            {
                local[row + layout.nrow * column]
                    = global[layout.local2global_row(row) + 2 * layout.local2global_col(column)];
            }
        }
        return local;
    }
};

ModuleBase::MatrixBlock<Complex> block(Matrix& values, const Parallel_Orbitals& layout)
{
    return {values.data(), static_cast<std::size_t>(layout.nrow),
            static_cast<std::size_t>(layout.ncol), layout.desc};
}

module_rt::AcceptedCurvatureFoldedJets pack_jets(const Grid& grid,
                                               const module_rt::AcceptedCurvatureFoldedJets& global)
{
    module_rt::AcceptedCurvatureFoldedJets local;
    for (int order = 0; order < 3; ++order)
    {
        local.hamiltonian.total_derivatives[order] = grid.pack(global.hamiltonian.total_derivatives[order]);
        local.overlap.total_derivatives[order] = grid.pack(global.overlap.total_derivatives[order]);
    }
    local.overlap_third.third_derivative = grid.pack(global.overlap_third.third_derivative);
    local.hamiltonian.fixed_phase_second_derivative = grid.pack(global.hamiltonian.fixed_phase_second_derivative);
    local.hamiltonian.phase_shift = grid.pack(global.hamiltonian.phase_shift);
    local.overlap.phase_shift = grid.pack(global.overlap.phase_shift);
    return local;
}

struct LocalInputs
{
    LocalInputs(const Grid& grid, const AnalyticStage& model, const double h)
    {
        const double common_a = (model.potential(-h / 2.0) + model.potential(h / 2.0)) / 2.0;
        current_h = grid.pack(scale(model.hamiltonian_ha(common_a, h / 2.0), 2.0));
        previous_h = grid.pack(scale(model.hamiltonian_ha(common_a, -h / 2.0), 2.0));
        current_s = grid.pack(model.stage_s(h));
        previous_s = current_s;
        left_s = grid.pack(model.metric_at(model.potential(-h / 2.0)));
        right_s = grid.pack(model.metric_at(model.potential(h / 2.0)));
        jets = pack_jets(grid, model.jets());
    }

    module_rt::PreparedShgCompensationStep prepare(const Grid& grid, const double timestep_fs,
        const module_rt::ShgCompensationPreparationSettings& settings, const int bands = 2,
        const int basis_size = 2)
    {
        const module_rt::EndpointMatrices current{block(current_h, grid.layout), block(current_s, grid.layout)};
        std::ofstream unused_log;
        return module_rt::prepare_shg_compensation_step(grid.layout, bands, basis_size, jets, current,
            previous_h.data(), previous_s.data(), block(left_s, grid.layout), block(right_s, grid.layout),
            timestep_fs, settings, unused_log);
    }

    Matrix current_h;
    Matrix previous_h;
    Matrix current_s;
    Matrix previous_s;
    Matrix left_s;
    Matrix right_s;
    module_rt::AcceptedCurvatureFoldedJets jets;
};
}
#endif

TEST(ShgCompensationStep, PreparesActualBlacsRootAndRebindsViewsAfterMoves)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 2) { GTEST_SKIP() << "Two-state fixture supports MPI1 and MPI2"; }
    const Grid grid(size);
    const AnalyticStage model;
    const double h = 0.16;
    const double timestep_fs = h * ModuleBase::AU_to_FS;
    LocalInputs inputs(grid, model, h);
    const auto original_h = inputs.current_h;
    const auto original_previous_h = inputs.previous_h;
    const auto original_s = inputs.current_s;
    const auto original_previous_s = inputs.previous_s;
    const auto original_left_s = inputs.left_s;
    const auto original_right_s = inputs.right_s;
    const auto original_jets = inputs.jets.hamiltonian.total_derivatives;
    const auto original_s_jets = inputs.jets.overlap.total_derivatives;
    const auto original_s_third = inputs.jets.overlap_third.third_derivative;
    module_rt::ShgCompensationPreparationSettings settings;
    settings.solve.solver = module_rt::ActualMapDefectSolver::LowRank;
    settings.solve.max_iterations = 37;
    settings.solve.relative_tolerance = 3e-13;
    auto initial = inputs.prepare(grid, timestep_fs, settings);
    auto moved = std::move(initial);
    module_rt::PreparedShgCompensationStep prepared;
    prepared = std::move(moved);
    expect_matrix(prepared.stage_h_ry, grid.pack(model.actual_h_ry(h)));
    expect_matrix(prepared.stage_s, grid.pack(model.stage_s(h)));
    expect_matrix(prepared.left_s, original_left_s);
    const auto midpoint = prepared.midpoint(grid.layout);
    const auto context = prepared.context(grid.layout);
    EXPECT_EQ(midpoint.h.p, prepared.stage_h_ry.data());
    EXPECT_EQ(midpoint.s.p, prepared.stage_s.data());
    EXPECT_EQ(context.left_overlap.p, prepared.left_s.data());
    EXPECT_EQ(context.root_input, prepared.root_input.get());
    EXPECT_EQ(context.report, &prepared.report);
    EXPECT_EQ(midpoint.h.desc, grid.layout.desc);
    EXPECT_EQ(context.left_overlap.desc, grid.layout.desc);
    EXPECT_EQ(midpoint.h.row, static_cast<std::size_t>(grid.layout.nrow));
    EXPECT_EQ(midpoint.h.col, static_cast<std::size_t>(grid.layout.ncol));
    context.report->iterations = 13;
    EXPECT_EQ(prepared.report.iterations, 13);
    EXPECT_EQ(static_cast<bool>(prepared.root_input), grid.root());
    if (size == 2) { EXPECT_EQ(grid.root(), rank == 1); }
    if (grid.root())
    {
        const auto expected_lc = scale(product(inverse(model.stage_s(h)), model.actual_h_ry(h)), -imaginary / 2.0);
        expect_matrix(prepared.root_input->coefficient_generator, expected_lc);
        expect_matrix(prepared.root_input->physical_defect, model.analytic_defect());
        expect_matrix(prepared.root_input->frames.left_root, model.root_at(model.potential(-h / 2.0)));
        expect_matrix(prepared.root_input->frames.right_root, model.root_at(model.potential(h / 2.0)));
        EXPECT_DOUBLE_EQ(prepared.root_input->timestep_ha, timestep_fs / ModuleBase::AU_to_FS);
        EXPECT_EQ(prepared.root_input->settings.solver, settings.solve.solver);
        EXPECT_EQ(prepared.root_input->settings.max_iterations, settings.solve.max_iterations);
        EXPECT_DOUBLE_EQ(prepared.root_input->settings.relative_tolerance, settings.solve.relative_tolerance);
        EXPECT_GT(distance(prepared.root_input->frames.left_root, prepared.root_input->frames.stage_root), 1e-3);
    }
    module_rt::ActualMapDefectStageMatrices matrices;
    matrices.left_overlap = context.left_overlap;
    matrices.stage_hamiltonian = midpoint.h;
    matrices.stage_overlap = midpoint.s;
    matrices.endpoint_overlap = block(inputs.right_s, grid.layout);
    EXPECT_NO_THROW(module_rt::validate_actual_map_defect_stage(grid.layout, 2, matrices,
        timestep_fs, prepared.root_input.get()));
    // Explicit fs/Ha mismatch and stale cache/view data are rejectable against
    // the prepared input; prep cannot identify arbitrary untagged provenance.
    EXPECT_THROW(module_rt::validate_actual_map_defect_stage(grid.layout, 2, matrices,
        2.0 * timestep_fs, prepared.root_input.get()), std::exception);
    matrices.left_overlap = block(inputs.current_s, grid.layout);
    EXPECT_THROW(module_rt::validate_actual_map_defect_stage(grid.layout, 2, matrices,
        timestep_fs, prepared.root_input.get()), std::exception);
    EXPECT_EQ(inputs.current_h, original_h);
    EXPECT_EQ(inputs.previous_h, original_previous_h);
    EXPECT_EQ(inputs.current_s, original_s);
    EXPECT_EQ(inputs.previous_s, original_previous_s);
    EXPECT_EQ(inputs.left_s, original_left_s);
    EXPECT_EQ(inputs.right_s, original_right_s);
    EXPECT_EQ(inputs.jets.hamiltonian.total_derivatives, original_jets);
    EXPECT_EQ(inputs.jets.overlap.total_derivatives, original_s_jets);
    EXPECT_EQ(inputs.jets.overlap_third.third_derivative, original_s_third);
#else
    GTEST_SKIP() << "BLACS preparation requires the MPI build";
#endif
}

TEST(ShgCompensationStep, CollectivelyRejectsLocalFaultsAndRootAlgebraFailure)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 2) { GTEST_SKIP() << "Two-state fixture supports MPI1 and MPI2"; }
    Grid grid(size);
    const AnalyticStage model;
    const double h = 0.16;
    const double timestep_fs = h * ModuleBase::AU_to_FS;
    const module_rt::ShgCompensationPreparationSettings defaults;
    for (int fault = 0; fault < 10; ++fault)
    {
        LocalInputs inputs(grid, model, h);
        auto settings = defaults;
        double dt = timestep_fs;
        int basis_size = 2;
        int bands = 2;
        const int original_context = grid.layout.desc[1];
        const int original_leading_dimension = grid.layout.desc[8];
        if (fault == 0 && rank == 0) { inputs.jets.hamiltonian.total_derivatives[0].pop_back(); }
        if (fault == 1 && rank == 0) { inputs.previous_h[0] = std::numeric_limits<double>::quiet_NaN(); }
        if (fault == 2 && rank == 0)
        {
            if (size == 2) { settings.solve.gram_tolerance *= 2.0; }
            else { settings.solve.relaxation = 0.0; }
        }
        if (fault == 3)
        {
            auto indefinite = model.metric_at(model.potential(-h / 2.0));
            indefinite[0] = -10.0;
            inputs.left_s = grid.pack(indefinite);
        }
        if (fault == 4 && rank == 0) { inputs.jets.overlap_third.third_derivative.clear(); }
        if (fault == 5) { basis_size = std::numeric_limits<int>::max(); }
        if (fault == 6 && rank == 0) { dt = std::numeric_limits<double>::infinity(); }
        if (fault == 7 && rank == 0) { grid.layout.desc[1] = -1; }
        if (fault == 8 && rank == 0) { ++grid.layout.desc[8]; }
        if (fault == 9) { bands = 0; }
        EXPECT_THROW(inputs.prepare(grid, dt, settings, bands, basis_size), std::exception) << "fault=" << fault;
        grid.layout.desc[1] = original_context;
        grid.layout.desc[8] = original_leading_dimension;
    }
#else
    GTEST_SKIP() << "Collective preparation requires the MPI build";
#endif
}

TEST(ShgCompensationStep, RejectsEmptyFullBasisShardBeforePreparation)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size != 2) { GTEST_SKIP() << "Empty full-basis shard fixture requires MPI2"; }
    const Grid grid(size, 1);
    const AnalyticStage model;
    const double h = 0.16;
    LocalInputs inputs(grid, model, h);
    const module_rt::ShgCompensationPreparationSettings settings;
    EXPECT_THROW(inputs.prepare(grid, h * ModuleBase::AU_to_FS, settings, 1, 1), std::exception);
#else
    GTEST_SKIP() << "Collective preparation requires the MPI build";
#endif
}

#ifdef __MPI
namespace
{
void change_preparation_aa_control(module_rt::ActualMapDefectSettings& settings, const int field, const bool invalid)
{
    if (field == 0)
    {
        settings.inner_solver = invalid ? static_cast<module_rt::ActualMapDefectInnerSolver>(99)
                                        : module_rt::ActualMapDefectInnerSolver::RelaxedPicard;
    }
    if (field == 1) { settings.anderson.history_depth = invalid ? 0 : 3; }
    if (field == 2)
    {
        settings.anderson.svd_relative_cutoff = invalid ? std::numeric_limits<double>::quiet_NaN() : 2e-12;
    }
    if (field == 3) { settings.anderson.coefficient_l1_limit = invalid ? 0.0 : 11.0; }
    if (field == 4) { settings.anderson.step_limit = invalid ? 0.5 : 5.0; }
    if (field == 5) { settings.anderson.sufficient_decrease = invalid ? 1.0 : 2e-4; }
    if (field == 6) { settings.anderson.max_backtracks = invalid ? -1 : 13; }
}
}
#endif

TEST(ShgCompensationStep, CollectivelyRejectsEnabledAndersonConfigurationErrors)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 2) { GTEST_SKIP() << "Two-state fixture supports MPI1 and MPI2"; }
    const Grid grid(size);
    const AnalyticStage model;
    const double h = 0.16;
    const double timestep_fs = h * ModuleBase::AU_to_FS;
    for (int field = 0; field < 7; ++field)
    {
        SCOPED_TRACE(field);
        LocalInputs inputs(grid, model, h);
        module_rt::ShgCompensationPreparationSettings settings;
        settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        change_preparation_aa_control(settings.solve, field, true);
        EXPECT_THROW(inputs.prepare(grid, timestep_fs, settings), std::exception);
    }
#else
    GTEST_SKIP() << "Collective preparation requires the MPI build";
#endif
}

TEST(ShgCompensationStep, RejectsAndersonRankMismatchBeforeRootAlgebra)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size != 2) { GTEST_SKIP() << "Cross-rank controls require MPI2"; }
    const Grid grid(size);
    const AnalyticStage model;
    const double h = 0.16;
    const double timestep_fs = h * ModuleBase::AU_to_FS;
    for (int field = 0; field < 7; ++field)
    {
        SCOPED_TRACE(field);
        LocalInputs inputs(grid, model, h);
        module_rt::ShgCompensationPreparationSettings settings;
        settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
        if (rank == 0) { change_preparation_aa_control(settings.solve, field, false); }
        EXPECT_THROW(inputs.prepare(grid, timestep_fs, settings), std::exception);
    }
#else
    GTEST_SKIP() << "Collective preparation requires the MPI build";
#endif
}

TEST(ShgCompensationStep, PreservesAllAndersonControlsAndIgnoresUnusedLegacyFields)
{
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    if (size > 2) { GTEST_SKIP() << "Two-state fixture supports MPI1 and MPI2"; }
    const Grid grid(size);
    const AnalyticStage model;
    const double h = 0.16;
    const double timestep_fs = h * ModuleBase::AU_to_FS;
    LocalInputs inputs(grid, model, h);
    module_rt::ShgCompensationPreparationSettings settings;
    settings.solve.solver = module_rt::ActualMapDefectSolver::LowRank;
    settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
    settings.solve.max_iterations = 79;
    settings.solve.relative_tolerance = 3e-13;
    settings.solve.relaxation = 0.35;
    settings.solve.gram_floor = 2e-12;
    settings.solve.gram_tolerance = 3e-10;
    settings.solve.frame_tolerance = 4e-10;
    settings.solve.linear_tolerance = 5e-12;
    settings.solve.anderson.history_depth = 8;
    settings.solve.anderson.svd_relative_cutoff = 2e-10;
    settings.solve.anderson.coefficient_l1_limit = 7.5;
    settings.solve.anderson.step_limit = 2.5;
    settings.solve.anderson.sufficient_decrease = 0.002;
    settings.solve.anderson.max_backtracks = 5;
    // The kernel caps retained secants to its real occupied-RHS dimension.
    // A preparation bridge must not reject a valid depth using band_count.
    const int band_count = 1;
    const auto prepared = inputs.prepare(grid, timestep_fs, settings, band_count);
    EXPECT_EQ(static_cast<bool>(prepared.root_input), grid.root());
    if (grid.root())
    {
        ASSERT_TRUE(prepared.root_input);
        const auto& actual = prepared.root_input->settings;
        EXPECT_EQ(actual.solver, settings.solve.solver);
        EXPECT_EQ(actual.inner_solver, settings.solve.inner_solver);
        EXPECT_EQ(actual.max_iterations, settings.solve.max_iterations);
        EXPECT_DOUBLE_EQ(actual.relative_tolerance, settings.solve.relative_tolerance);
        EXPECT_DOUBLE_EQ(actual.relaxation, settings.solve.relaxation);
        EXPECT_DOUBLE_EQ(actual.gram_floor, settings.solve.gram_floor);
        EXPECT_DOUBLE_EQ(actual.gram_tolerance, settings.solve.gram_tolerance);
        EXPECT_DOUBLE_EQ(actual.frame_tolerance, settings.solve.frame_tolerance);
        EXPECT_DOUBLE_EQ(actual.linear_tolerance, settings.solve.linear_tolerance);
        EXPECT_EQ(actual.anderson.history_depth, settings.solve.anderson.history_depth);
        EXPECT_DOUBLE_EQ(actual.anderson.svd_relative_cutoff, settings.solve.anderson.svd_relative_cutoff);
        EXPECT_DOUBLE_EQ(actual.anderson.coefficient_l1_limit, settings.solve.anderson.coefficient_l1_limit);
        EXPECT_DOUBLE_EQ(actual.anderson.step_limit, settings.solve.anderson.step_limit);
        EXPECT_DOUBLE_EQ(actual.anderson.sufficient_decrease, settings.solve.anderson.sufficient_decrease);
        EXPECT_EQ(actual.anderson.max_backtracks, settings.solve.anderson.max_backtracks);
    }
    module_rt::ShgCompensationPreparationSettings legacy;
    legacy.solve.anderson.history_depth = rank == 0 ? 0 : 9;
    legacy.solve.anderson.svd_relative_cutoff = std::numeric_limits<double>::quiet_NaN();
    legacy.solve.anderson.coefficient_l1_limit = 0.0;
    legacy.solve.anderson.step_limit = 0.0;
    legacy.solve.anderson.sufficient_decrease = 1.0;
    legacy.solve.anderson.max_backtracks = -1;
    const auto unused = inputs.prepare(grid, timestep_fs, legacy);
    EXPECT_EQ(static_cast<bool>(unused.root_input), grid.root());
    if (grid.root())
    {
        ASSERT_TRUE(unused.root_input);
        EXPECT_EQ(unused.root_input->settings.inner_solver, module_rt::ActualMapDefectInnerSolver::RelaxedPicard);
        EXPECT_TRUE(std::isnan(unused.root_input->settings.anderson.svd_relative_cutoff));
        EXPECT_EQ(unused.root_input->settings.anderson.history_depth, legacy.solve.anderson.history_depth);
    }
#else
    GTEST_SKIP() << "Collective preparation requires the MPI build";
#endif
}

namespace
{
using FeedbackContainer = hamilt::HContainer<Complex>;

Matrix feedback_density(const Matrix& q)
{
    return {q[0] * std::conj(q[0]), q[1] * std::conj(q[0]),
            q[0] * std::conj(q[1]), q[1] * std::conj(q[1])};
}

double feedback_norm(const Matrix& values)
{
    double result = 0.0;
    for (const auto& value : values) { result = std::hypot(result, std::abs(value)); }
    return result;
}

FeedbackContainer feedback_container(const Matrix& values)
{
    const int begins[] = {0, 2};
    FeedbackContainer result(1);
    const hamilt::AtomPair<Complex> pair(0, 0, 0, 0, 0, begins, begins, 1);
    result.insert_pair(pair);
    result.allocate(nullptr, true);
    const ModuleBase::Vector3<int> key(0, 0, 0);
    auto* block = result.find_matrix(0, 0, key)->get_pointer();
    for (int row = 0; row < 2; ++row)
    {
        for (int column = 0; column < 2; ++column) { block[2 * row + column] = values[row + 2 * column]; }
    }
    return result;
}

Matrix feedback_dense(const FeedbackContainer& values)
{
    const ModuleBase::Vector3<int> key(0, 0, 0);
    const auto* block = values.find_matrix(0, 0, key)->get_pointer();
    return {block[0], block[2], block[1], block[3]};
}

module_rt::CurvatureHistoryStamp feedback_stamp(const int step, const double h)
{
    module_rt::CurvatureHistoryStamp result;
    result.electronic_step = step;
    result.source_version = static_cast<unsigned long long>(step) + 1;
    result.frame_epoch = 41;
    result.time = step * h;
    result.timestep = h;
    result.identity = {2, 1, 0};
    return result;
}

struct FeedbackModel
{
    // Hermitian rank-one P, P0=diag(1,0), x=Tr(sigma_x P).
    // H[P]=diag(eo,eo+gap)+response*x*sigma_x has stationary P0.
    // E-E0=gap*P11+response*x^2/2 >= gap*||P-P0||F^2/2.
    // Its linearized zero-field frequency satisfies omega^2=gap*(gap+2*response)>0.
    double occupied_energy;
    double gap;
    double response;

    Matrix hamiltonian(const Matrix& p) const
    {
        const double x = 2.0 * p[1].real();
        const double off_diagonal = response * x;
        return {occupied_energy, off_diagonal, off_diagonal, occupied_energy + gap};
    }

    double excitation_energy(const Matrix& p) const
    {
        const double x = 2.0 * p[1].real();
        return gap * p[3].real() + 0.5 * response * x * x;
    }
};

struct FeedbackSample
{
    int step = 0;
    int outer_iterations = 0;
    int inner_iterations = 0;
    double density_closure = 0.0;
    double h_closure = 0.0;
    double inner_closure = 0.0;
    double gram_error = 0.0;
    double density_amplitude = 0.0;
    double excitation_energy = 0.0;
    Complex coherence;
};

struct FeedbackTrace
{
    std::vector<FeedbackSample> samples;
    bool complete = false;
    std::string failure;
    int failed_step = -1;
    int failed_outer_iteration = 0;
    double physical_density_bound = 0.0;
    double raw_closure_energy_budget = 0.0;
};

module_rt::AcceptedCurvatureFoldedJets feedback_causal_jets(
    const module_rt::AcceptedCurvatureHistory& history, const FeedbackContainer& current,
    const module_rt::CurvatureHistoryStamp& node, const bool use_history,
    const bool flip_second_derivative)
{
    module_rt::AcceptedCurvatureFoldedJets jets;
    Matrix midpoint;
    Matrix first(4, Complex(0.0, 0.0));
    Matrix second(4, Complex(0.0, 0.0));
    if (use_history)
    {
        const std::size_t spin = 0;
        const auto combined = module_rt::combine_measured_curvature_hamiltonian(history, current, node, spin);
        midpoint = feedback_dense(*combined.midpoint);
        first = feedback_dense(*combined.first_derivative);
        second = feedback_dense(*combined.second_derivative);
        if (flip_second_derivative)
        {
            for (auto& value : second) { value = -value; }
        }
    }
    else
    {
        midpoint = feedback_dense(current);
    }
    jets.hamiltonian.total_derivatives = {{midpoint, first, second}};
    // One R=0 block, E=A=0: native Ha blocks are their zero-phase folded
    // values. H derivatives above come only from the causal accepted history.
    jets.hamiltonian.fixed_phase_second_derivative = jets.hamiltonian.total_derivatives[2];
    jets.hamiltonian.phase_shift.assign(4, Complex(0.0, 0.0));
    jets.overlap.total_derivatives = {{identity(), Matrix(4), Matrix(4)}};
    jets.overlap.phase_shift.assign(4, Complex(0.0, 0.0));
    jets.overlap_third.third_derivative.assign(4, Complex(0.0, 0.0));
    return jets;
}

FeedbackTrace feedback_run(const FeedbackModel& model, const double h, const double seed,
                          const bool imaginary_seed, const bool compensate, const int steps,
                          const bool adaptive = false, const bool use_history = true,
                          const bool inject_defect = true, const double defect_sign = 1.0,
                          const bool flip_second_derivative = false)
{
    // Model outer tolerances are explicit Frobenius norms, not ABACUS scf_thr.
    // Every accepted node must meet BOTH; no acceptance is inferred from a
    // failed inner solve or merely from a small change of mixed trial H.
    const double density_limit = 1e-12;
    const double h_limit = 1e-10;
    const int outer_limit = 256;
    const double mixing = 0.5;
    FeedbackTrace trace;
    const double occupied_amplitude = std::sqrt(1.0 - seed * seed);
    const Complex virtual_amplitude = imaginary_seed ? Complex(0.0, seed) : Complex(seed, 0.0);
    Matrix q{occupied_amplitude, virtual_amplitude};
    Matrix p = feedback_density(q);
    Matrix previous_trial = model.hamiltonian(p);
    Matrix previous_output = previous_trial;
    const Matrix ground{1.0, 0.0, 0.0, 0.0};
    const Matrix metric = identity();
    auto overlap = feedback_container(metric);
    module_rt::AcceptedCurvatureHistory history;
    module_rt::ShgCompensationPreparationSettings settings;
    settings.solve.solver = module_rt::ActualMapDefectSolver::DenseReference;
    settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
    if (adaptive && compensate)
    {
        settings.solve.adaptive_correction = true;
        settings.solve.minimum_correction_scale = 0.125;
        settings.solve.maximum_correction_retries = 3;
    }
    const double initial_energy = model.excitation_energy(p);
    trace.physical_density_bound = std::sqrt(2.0 * initial_energy / model.gap);
    for (int step = 0; step <= steps; ++step)
    {
        const auto node = feedback_stamp(step, h);
        FeedbackSample sample;
        sample.step = step;
        Matrix accepted_h = previous_output;
        if (step > 0)
        {
            Matrix guess = p;
            bool closed = false;
            try
            {
                for (int outer = 1; outer <= outer_limit; ++outer)
                {
                    sample.outer_iterations = outer;
                    const Matrix trial_h = model.hamiltonian(guess);
                    // Actual arithmetic stage: Ry endpoint average = the sum
                    // of the two Ha endpoints. Keep the previous accepted
                    // H[rho_in] distinct from the history's fresh H[rho_out].
                    const Matrix stage_ry = add(previous_trial, trial_h);
                    module_rt::ActualMapDefectParallelInput input;
                    if (compensate && step >= 3)
                    {
                        const auto trial_block = feedback_container(trial_h);
                        const auto jets = feedback_causal_jets(history, trial_block, node, use_history,
                                                              flip_second_derivative);
                        input = module_rt::prepare_shg_compensation_dense(2, jets, metric,
                            stage_ry, metric, metric, h, settings);
                        if (!inject_defect)
                        {
                            input.physical_defect.assign(4, Complex(0.0, 0.0));
                        }
                        else if (defect_sign != 1.0)
                        {
                            for (auto& value : input.physical_defect) { value *= defect_sign; }
                        }
                    }
                    else
                    {
                        const Complex generator_scale = -imaginary / 2.0;
                        input.coefficient_generator = scale(stage_ry, generator_scale);
                        input.physical_defect.assign(4, Complex(0.0, 0.0));
                        input.frames.left_root = metric;
                        input.frames.left_inverse_root = metric;
                        input.frames.stage_root = metric;
                        input.frames.stage_inverse_root = metric;
                        input.frames.right_root = metric;
                        input.frames.right_inverse_root = metric;
                        input.timestep_ha = h;
                        input.settings = settings.solve;
                    }
                    const auto result = module_rt::actual_map_defect_step(2, 1, q,
                        input.coefficient_generator, input.physical_defect, input.frames, h, input.settings);
                    const Matrix output_p = feedback_density(result.endpoint);
                    const Matrix output_h = model.hamiltonian(output_p);
                    const Matrix delta_h = add(output_h, trial_h, -1.0);
                    const double trial_norm_ry = 2.0 * feedback_norm(trial_h);
                    const double denominator = std::max(1.0, trial_norm_ry);
                    sample.density_closure = distance(output_p, guess);
                    sample.h_closure = 2.0 * feedback_norm(delta_h) / denominator;
                    sample.inner_iterations += result.iterations;
                    sample.inner_closure = std::max(sample.inner_closure, result.closure_residual);
                    sample.gram_error = std::max(sample.gram_error, result.endpoint_gram_error);
                    const std::size_t previous_count = static_cast<std::size_t>(std::min(step, 3));
                    EXPECT_EQ(history.size(), previous_count);
                    EXPECT_EQ(history.stamp(0).electronic_step, step - 1);
                    EXPECT_LE(result.closure_residual, settings.solve.relative_tolerance);
                    EXPECT_TRUE(std::isfinite(result.endpoint_gram_error));
                    EXPECT_LE(result.endpoint_gram_error, settings.solve.gram_tolerance);
                    if (sample.density_closure <= density_limit && sample.h_closure <= h_limit)
                    {
                        const Matrix delta_p = add(output_p, p, -1.0);
                        const Matrix previous_error = add(previous_output, previous_trial, -1.0);
                        const double energy_bound = 0.5 * (feedback_norm(delta_h) + feedback_norm(previous_error))
                            * feedback_norm(delta_p);
                        trace.raw_closure_energy_budget += energy_bound;
                        q = result.endpoint;
                        p = output_p;
                        previous_trial = trial_h;
                        previous_output = output_h;
                        accepted_h = output_h;
                        closed = true;
                        break;
                    }
                    for (int i = 0; i < 4; ++i) { guess[i] += mixing * (output_p[i] - guess[i]); }
                }
            }
            catch (const std::exception& error)
            {
                trace.failure = error.what();
                trace.failed_step = step;
                trace.failed_outer_iteration = sample.outer_iterations;
                return trace;
            }
            if (!closed)
            {
                trace.failure = "Model outer density/output-H closure did not converge";
                trace.failed_step = step;
                trace.failed_outer_iteration = sample.outer_iterations;
                return trace;
            }
        }
        // q0 is a density/H-consistent prepared initial state; only seed=0
        // is the stationary ground state. q1/q2 are actual raw selfconsistent
        // steps, never three copied analytic startup snapshots.
        auto h_block = feedback_container(accepted_h);
        const std::vector<const FeedbackContainer*> spins{&h_block};
        module_rt::MeasuredCurvatureAcceptance evidence;
        evidence.physical_scf_converged = true;
        evidence.independent_output_h_measured = true;
        evidence.electronic_step = step;
        evidence.scf_iteration = std::max(1, sample.outer_iterations);
        evidence.source_version = node.source_version;
        evidence.h_closure_residual = sample.h_closure;
        evidence.h_closure_limit = h_limit;
        history.append_measured(spins, overlap, node, evidence);
        const std::size_t expected_count = static_cast<std::size_t>(std::min(step + 1, 3));
        EXPECT_EQ(history.size(), expected_count);
        EXPECT_EQ(history.stamp(0).electronic_step, step);
        sample.density_amplitude = distance(p, ground);
        sample.excitation_energy = model.excitation_energy(p);
        sample.coherence = p[1];
        EXPECT_TRUE(std::isfinite(sample.density_amplitude));
        EXPECT_TRUE(std::isfinite(sample.excitation_energy));
        EXPECT_LE(sample.density_closure, density_limit);
        EXPECT_LE(sample.h_closure, h_limit);
        trace.samples.push_back(sample);
    }
    trace.complete = true;
    return trace;
}

void report_feedback_trace(const FeedbackTrace& trace, const FeedbackModel& model,
                           const double h, const double seed, const bool imaginary_seed,
                           const bool compensate)
{
    bool reporter = true;
#ifdef __MPI
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    reporter = rank == 0;
#endif
    if (!reporter) { return; }
    const std::streamsize previous_precision = std::cout.precision();
    std::cout.precision(17);
    const double frequency_square = model.gap * (model.gap + 2.0 * model.response);
    double maximum_amplitude = 0.0;
    double maximum_energy_drift = 0.0;
    for (const auto& sample : trace.samples)
    {
        maximum_amplitude = std::max(maximum_amplitude, sample.density_amplitude);
        const double energy_drift = std::abs(sample.excitation_energy - trace.samples.front().excitation_energy);
        maximum_energy_drift = std::max(maximum_energy_drift, energy_drift);
    }
    std::cout << "zero-field accepted-history feedback h_gap=" << h * model.gap
              << " response_over_gap=" << model.response / model.gap << " seed=" << seed
              << " imaginary_seed=" << imaginary_seed << " compensate=" << compensate
              << " complete=" << trace.complete << " accepted_nodes=" << trace.samples.size()
              << " continuous_frequency_square=" << frequency_square
              << " continuous_density_bound=" << trace.physical_density_bound
              << " max_density_amplitude=" << maximum_amplitude
              << " max_energy_drift=" << maximum_energy_drift
              << " raw_closure_energy_budget=" << trace.raw_closure_energy_budget
              << " failed_step=" << trace.failed_step << " failed_outer=" << trace.failed_outer_iteration
              << " failure=" << trace.failure << '\n';
    for (std::size_t i = 0; i < trace.samples.size(); ++i)
    {
        const auto& sample = trace.samples[i];
        std::cout << "zero-field feedback q=" << sample.step << " rho_distance=" << sample.density_amplitude
                  << " coherence=" << sample.coherence << " energy=" << sample.excitation_energy
                  << " outer_rho=" << sample.density_closure << " outer_h=" << sample.h_closure
                  << " inner=" << sample.inner_closure << " gram=" << sample.gram_error
                  << " outer_iterations=" << sample.outer_iterations
                  << " inner_iterations=" << sample.inner_iterations;
        if (i > 0 && std::abs(trace.samples[i - 1].coherence) > 0.0)
        {
            const Complex gain = sample.coherence / trace.samples[i - 1].coherence;
            std::cout << " adjacent_coherence_gain=" << gain;
        }
        if (i > 1 && std::abs(trace.samples[i - 2].coherence) > 0.0)
        {
            const double gain = std::abs(sample.coherence) / std::abs(trace.samples[i - 2].coherence);
            std::cout << " two_step_amplitude_gain=" << gain;
        }
        std::cout << '\n';
    }
    std::cout.precision(previous_precision);
}
}

TEST(ShgCompensationStep, ZeroFieldStationaryGroundSurvivesActualCausalHistoryStartup)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double gap = 4.0 / h;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const int steps = 34;
    for (const double relative_response : {0.0, 0.1})
    {
        const FeedbackModel model{occupied_energy, gap, relative_response * gap};
        for (const bool compensate : {false, true})
        {
            const auto trace = feedback_run(model, h, 0.0, false, compensate, steps);
            report_feedback_trace(trace, model, h, 0.0, false, compensate);
            ASSERT_TRUE(trace.complete) << trace.failure;
            ASSERT_EQ(trace.samples.size(), static_cast<std::size_t>(steps + 1));
            for (const auto& sample : trace.samples) { EXPECT_LT(sample.density_amplitude, 1e-12); }
        }
    }
}

TEST(ShgCompensationStep, ZeroFieldSeededCausalDensityResponseProvidesClosedLoopDiagnostic)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const double seed = 1e-4;
    const int steps = 34;
    // h*gap=4 corresponds to about 65.8 eV at 0.04 fs, close to the existing
    // 64.54 eV high-gap engineering pair. Smaller values cover less stiff gaps;
    // absolute occupied energy is held fixed, not shifted to improve a result.
    for (const double h_gap : {0.5, 2.0, 4.0})
    {
        const double gap = h_gap / h;
        for (const double relative_response : {0.0, 0.1})
        {
            if (relative_response == 0.0 && h_gap != 4.0) { continue; }
            const FeedbackModel model{occupied_energy, gap, relative_response * gap};
            for (const bool imaginary_seed : {false, true})
            {
                for (const bool compensate : {false, true})
                {
                    const auto trace = feedback_run(model, h, seed, imaginary_seed, compensate, steps);
                    report_feedback_trace(trace, model, h, seed, imaginary_seed, compensate);
                    EXPECT_TRUE(trace.complete) << trace.failure;
                    if (!trace.complete) { continue; }
                    ASSERT_EQ(trace.samples.size(), static_cast<std::size_t>(steps + 1));
                    if (!compensate)
                    {
                        const double initial_energy = trace.samples.front().excitation_energy;
                        const double scale = 1.0 + std::abs(model.occupied_energy)
                            + std::abs(model.occupied_energy + model.gap) + model.response;
                        // A fixed allowance for roundoff in repeated 2x2 algebra,
                        // separate from the measured outer-closure energy budget.
                        const double roundoff = 256.0 * std::numeric_limits<double>::epsilon() * scale * steps;
                        const double budget = trace.raw_closure_energy_budget + roundoff;
                        for (const auto& sample : trace.samples)
                        {
                            const double drift = std::abs(sample.excitation_energy - initial_energy);
                            EXPECT_LE(drift, budget);
                        }
                    }
                    // Seeded compensated growth is reported, not declared stable
                    // by a continuous energy bound or an empirical amplitude cap.
                    // These diagnostics do not certify a material trajectory.
                }
            }
        }
    }
}

TEST(ShgCompensationStep, AdaptiveCorrectionContinuationCompletesSeededHistoryDiagnostic)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const double gap = 2.0 / h;
    const FeedbackModel model{occupied_energy, gap, 0.1 * gap};
    for (const bool imaginary_seed : {false, true})
    {
        const auto trace = feedback_run(model, h, 1e-4, imaginary_seed, true, 34, true);
        report_feedback_trace(trace, model, h, 1e-4, imaginary_seed, true);
        ASSERT_TRUE(trace.complete) << trace.failure;
        ASSERT_EQ(trace.samples.size(), 35u);
        // This gate records stability/closure only. The finite-seed amplitude
        // is deliberately not treated as a precision or continuum criterion.
        for (const auto& sample : trace.samples)
        {
            EXPECT_TRUE(std::isfinite(sample.density_amplitude));
            EXPECT_TRUE(std::isfinite(sample.h_closure));
        }
    }
}

TEST(ShgCompensationStep, SeededHistoryAndDefectInjectionSplitDiagnostic)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const double gap = 2.0 / h;
    const FeedbackModel model{occupied_energy, gap, 0.1 * gap};
    const double seed = 1e-4;
    const int steps = 12;
    struct SplitCase
    {
        const char* name;
        bool use_history;
        bool inject_defect;
    };
    const SplitCase cases[] = {
        {"causal_jets_with_K", true, true},
        {"causal_jets_K_zero", true, false},
        {"frozen_current_jets_with_K", false, true},
        {"raw_stage", false, false},
    };
    for (const auto& split : cases)
    {
        // K=0 is algebraically raw CN; the no-history option substitutes
        // current H and zero time derivatives. These are ablations, not
        // independent proofs that either "history" or "X" is accurate.
        const auto trace = feedback_run(model, h, seed, false, true, steps, true,
                                        split.use_history, split.inject_defect);
        report_feedback_trace(trace, model, h, seed, false, true);
        ASSERT_TRUE(trace.complete) << split.name << ": " << trace.failure;
        ASSERT_EQ(trace.samples.size(), static_cast<std::size_t>(steps + 1));
        double maximum_amplitude = 0.0;
        for (const auto& sample : trace.samples)
        {
            EXPECT_TRUE(std::isfinite(sample.density_amplitude));
            maximum_amplitude = std::max(maximum_amplitude, sample.density_amplitude);
        }
        std::cout << "split-case=" << split.name
                  << " max_density_amplitude=" << maximum_amplitude << '\n';
    }
}
TEST(ShgCompensationStep, SeededHistoryDefectSignDiagnostic)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const double gap = 2.0 / h;
    const FeedbackModel model{occupied_energy, gap, 0.1 * gap};
    const double seed = 1e-4;
    const int steps = 12;
    for (const double defect_sign : {1.0, -1.0})
    {
        const auto trace = feedback_run(model, h, seed, false, true, steps, true,
                                        true, true, defect_sign);
        ASSERT_TRUE(trace.complete) << "defect_sign=" << defect_sign << ": " << trace.failure;
        ASSERT_EQ(trace.samples.size(), static_cast<std::size_t>(steps + 1));
        double maximum_amplitude = 0.0;
        for (const auto& sample : trace.samples)
        {
            EXPECT_TRUE(std::isfinite(sample.density_amplitude));
            maximum_amplitude = std::max(maximum_amplitude, sample.density_amplitude);
        }
        std::cout << "sign-case=" << (defect_sign > 0.0 ? "+1" : "-1")
                  << " max_density_amplitude=" << maximum_amplitude << '\n';
    }
}
TEST(ShgCompensationStep, SeededHistorySecondDerivativeSignDiagnostic)
{
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double occupied_energy = -64.02772058 / (2.0 * ModuleBase::Ry_to_eV);
    const double gap = 2.0 / h;
    const FeedbackModel model{occupied_energy, gap, 0.1 * gap};
    const double seed = 1e-4;
    const int steps = 12;
    for (const bool flip_second_derivative : {false, true})
    {
        const auto trace = feedback_run(model, h, seed, false, true, steps, true,
                                        true, true, 1.0, flip_second_derivative);
        ASSERT_TRUE(trace.complete) << "flip_second_derivative=" << flip_second_derivative
                                    << ": " << trace.failure;
        ASSERT_EQ(trace.samples.size(), static_cast<std::size_t>(steps + 1));
        double maximum_amplitude = 0.0;
        for (const auto& sample : trace.samples)
        {
            EXPECT_TRUE(std::isfinite(sample.density_amplitude));
            maximum_amplitude = std::max(maximum_amplitude, sample.density_amplitude);
        }
        std::cout << "second-sign-case=" << (flip_second_derivative ? "-1" : "+1")
                  << " max_density_amplitude=" << maximum_amplitude << '\n';
    }
}
TEST(ShgCompensationStep, ZeroOccupiedEnergyAnalyticGrowthControlKeepsJointClosureGates)
{
    // This separate control matches the independently derived r=4, beta=1/2
    // recurrence in causal-history-zero-field-stability.md. It does not shift
    // or replace the negative occupied energy in the preceding main traces.
    // The proven linear growth root is a cross-step statement conditional on
    // complete solves, never a reason to accept an inner or outer failure.
    const double h = 0.04 / ModuleBase::AU_to_FS;
    const double gap = 4.0 / h;
    const FeedbackModel model{0.0, gap, 0.5 * gap};
    const double seed = 1e-6;
    const int steps = 12;
    for (const bool imaginary_seed : {false, true})
    {
        for (const bool compensate : {false, true})
        {
            const auto trace = feedback_run(model, h, seed, imaginary_seed, compensate, steps);
            report_feedback_trace(trace, model, h, seed, imaginary_seed, compensate);
            EXPECT_TRUE(trace.complete) << trace.failure;
            // Preserve all four diagnostic attempts even if one solve fails;
            // incomplete prefixes cannot be evidence for cross-step growth.
            if (!trace.complete) { continue; }
            const std::size_t expected_samples = static_cast<std::size_t>(steps + 1);
            EXPECT_EQ(trace.samples.size(), expected_samples);
            if (!compensate)
            {
                const double initial_energy = trace.samples.front().excitation_energy;
                const double scale = 1.0 + std::abs(model.occupied_energy)
                    + std::abs(model.occupied_energy + model.gap) + model.response;
                const double roundoff = 256.0 * std::numeric_limits<double>::epsilon() * scale * steps;
                const double budget = trace.raw_closure_energy_budget + roundoff;
                for (const auto& sample : trace.samples)
                {
                    const double drift = std::abs(sample.excitation_energy - initial_energy);
                    EXPECT_LE(drift, budget);
                }
            }
            // Actual compensated amplitudes remain finite-seed diagnostics.
            // No tolerance or empirical amplitude cap is adjusted to match
            // the independent infinitesimal recurrence's unstable root.
        }
    }
}

namespace
{
using BlochVector = std::array<double, 3>;

// Independent continuous density oracle: rdot=2 (response*x,0,-gap/2) cross r.
// This uses scalar RK4, never the production CN/Lowdin/history implementation.
BlochVector sequential_bloch_rhs(const FeedbackModel& model, const BlochVector& r)
{
    return {{model.gap * r[1], -model.gap * r[0] - 2.0 * model.response * r[0] * r[2],
             2.0 * model.response * r[0] * r[1]}};
}

BlochVector sequential_bloch_increment(const BlochVector& r, const BlochVector& k, const double scale)
{
    BlochVector result;
    for (int i = 0; i < 3; ++i) { result[i] = r[i] + scale * k[i]; }
    return result;
}

BlochVector sequential_bloch_advance(const FeedbackModel& model, BlochVector r,
                                   const double duration, const int subdivisions)
{
    const double dt = duration / subdivisions;
    for (int step = 0; step < subdivisions; ++step)
    {
        const auto k1 = sequential_bloch_rhs(model, r);
        const auto half1 = sequential_bloch_increment(r, k1, 0.5 * dt);
        const auto k2 = sequential_bloch_rhs(model, half1);
        const auto half2 = sequential_bloch_increment(r, k2, 0.5 * dt);
        const auto k3 = sequential_bloch_rhs(model, half2);
        const auto end3 = sequential_bloch_increment(r, k3, dt);
        const auto k4 = sequential_bloch_rhs(model, end3);
        for (int i = 0; i < 3; ++i)
        {
            r[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
        }
    }
    return r;
}

Matrix sequential_bloch_density(const BlochVector& r)
{
    return {0.5 * (1.0 + r[2]), Complex(r[0], r[1]) * 0.5,
            Complex(r[0], -r[1]) * 0.5, 0.5 * (1.0 - r[2])};
}

struct SequentialReference
{
    std::vector<BlochVector> midpoint;
    std::vector<BlochVector> endpoint;
    BlochVector final;
};

SequentialReference sequential_reference(const FeedbackModel& model, const double seed,
                                         const double duration, const int steps, const int subdivisions)
{
    SequentialReference result;
    BlochVector r{{2.0 * seed * std::sqrt(1.0 - seed * seed), 0.0, 1.0 - 2.0 * seed * seed}};
    const double half_interval = 0.5 * duration / steps;
    for (int step = 0; step < steps; ++step)
    {
        r = sequential_bloch_advance(model, r, half_interval, subdivisions);
        result.midpoint.push_back(r);
        r = sequential_bloch_advance(model, r, half_interval, subdivisions);
        result.endpoint.push_back(r);
    }
    result.final = r;
    return result;
}

double sequential_reference_max_difference(const SequentialReference& first, const SequentialReference& second)
{
    if (first.endpoint.size() != second.endpoint.size())
    {
        throw std::logic_error("Independent sequential reference extent mismatch");
    }
    double maximum = 0.0;
    for (std::size_t step = 0; step < first.endpoint.size(); ++step)
    {
        const Matrix first_p = sequential_bloch_density(first.endpoint[step]);
        const Matrix second_p = sequential_bloch_density(second.endpoint[step]);
        maximum = std::max(maximum, distance(first_p, second_p));
    }
    return maximum;
}

module_rt::AcceptedCurvatureFoldedJets sequential_exact_jets(const FeedbackModel& model,
                                                          const BlochVector& r)
{
    const auto derivative = sequential_bloch_rhs(model, r);
    const Matrix density = sequential_bloch_density(r);
    const double first = model.response * derivative[0];
    const double second = model.response * model.gap * derivative[1];
    module_rt::AcceptedCurvatureFoldedJets jets;
    jets.hamiltonian.total_derivatives = {{model.hamiltonian(density),
        Matrix{0.0, first, first, 0.0}, Matrix{0.0, second, second, 0.0}}};
    jets.hamiltonian.fixed_phase_second_derivative = jets.hamiltonian.total_derivatives[2];
    jets.hamiltonian.phase_shift.assign(4, Complex(0.0, 0.0));
    jets.overlap.total_derivatives = {{identity(), Matrix(4), Matrix(4)}};
    jets.overlap.phase_shift.assign(4, Complex(0.0, 0.0));
    jets.overlap_third.third_derivative.assign(4, Complex(0.0, 0.0));
    return jets;
}

enum class SequentialJetPolicy
{
    Raw,
    // "Exact" here means jets on the independent reference path, not jets
    // evaluated on the current numerical candidate's instantaneous density.
    ExactFromFirstStep,
    ExactAfterTwoRawSteps,
    AcceptedCausalAfterTwoRawSteps,
    AcceptedCausalAfterTwoOracleSteps,
    AcceptedCausalAfterTwoRefinedSteps,
    CandidateInstantaneousFromFirstStep,
    CandidateInstantaneousAfterTwoRefinedSteps
};

struct SequentialResult
{
    bool complete = false;
    int failed_step = -1;
    std::string failure;
    double projector_error = 0.0;
    // Maximum on accepted electronic nodes, not a continuous-time supremum.
    double maximum_reference_projector_error = 0.0;
    double maximum_energy_drift = 0.0;
    double maximum_amplitude = 0.0;
    double maximum_density_closure = 0.0;
    double maximum_h_closure = 0.0;
    double maximum_inner_closure = 0.0;
    // Counts only inner invocations which returned successfully, including
    // outer trials subsequently rejected by the physical closure gate.
    int candidate_defect_evaluations = 0;
    Matrix final_projector;
    Matrix final_orbitals;
};

SequentialResult sequential_feedback_run(const FeedbackModel& model, const double seed,
                                        const double duration, const int steps,
                                        const SequentialReference& reference,
                                        const SequentialJetPolicy policy,
                                        const module_rt::ActualMapMidpointPolicy midpoint_policy)
{
    const double density_limit = 1e-12;
    const double h_limit = 1e-10;
    const double h = duration / steps;
    const Matrix metric = identity();
    const Matrix ground{1.0, 0.0, 0.0, 0.0};
    Matrix q{std::sqrt(1.0 - seed * seed), seed};
    Matrix p = feedback_density(q);
    const Matrix initial_density = p;
    Matrix previous_trial = model.hamiltonian(p);
    Matrix previous_output = previous_trial;
    const double initial_energy = model.excitation_energy(p);
    auto overlap = feedback_container(metric);
    module_rt::AcceptedCurvatureHistory history;
    module_rt::ShgCompensationPreparationSettings settings;
    settings.solve.solver = module_rt::ActualMapDefectSolver::DenseReference;
    settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
    // Only the correction's projection midpoint changes. The endpoint-average
    // CN stage and the model's recorded energy origin below remain untouched.
    settings.solve.midpoint_policy = midpoint_policy;
    SequentialResult trace;
    for (int step = 0; step <= steps; ++step)
    {
        const auto node = feedback_stamp(step, h);
        int accepted_iteration = 1;
        double accepted_density_closure = 0.0;
        double accepted_h_closure = 0.0;
        const bool oracle_startup = policy == SequentialJetPolicy::AcceptedCausalAfterTwoOracleSteps;
        const bool refined_startup = policy == SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps
            || policy == SequentialJetPolicy::CandidateInstantaneousAfterTwoRefinedSteps;
        if (step > 0 && step < 3 && (oracle_startup || refined_startup))
        {
            // Oracle startup uses the independently integrated exact path.
            // The refined candidate instead performs only the first two
            // intervals with 16 RK4 substeps, without reading that path.
            // Neither model startup is an ABACUS SCF acceptance claim.
            BlochVector exact_r;
            if (oracle_startup) { exact_r = reference.endpoint[step - 1]; }
            else
            {
                const BlochVector initial_r{{2.0 * p[1].real(), 2.0 * p[1].imag(),
                                             p[0].real() - p[3].real()}};
                exact_r = sequential_bloch_advance(model, initial_r, h, 16);
            }
            const double first = std::sqrt(0.5 * (1.0 + exact_r[2]));
            q = {first, Complex(exact_r[0], exact_r[1]) / (2.0 * first)};
            const double magnitude = std::hypot(std::abs(q[0]), std::abs(q[1]));
            for (auto& value : q) { value /= magnitude; }
            p = feedback_density(q);
            previous_trial = model.hamiltonian(p);
            previous_output = previous_trial;
        }
        else if (step > 0)
        {
            Matrix guess = p;
            bool accepted = false;
            try
            {
                for (int iteration = 1; iteration <= 256; ++iteration)
                {
                    const Matrix trial = model.hamiltonian(guess);
                    const Matrix stage_ry = add(previous_trial, trial);
                    const bool candidate_defect = policy == SequentialJetPolicy::CandidateInstantaneousFromFirstStep
                        || policy == SequentialJetPolicy::CandidateInstantaneousAfterTwoRefinedSteps;
                    const bool use_correction = policy == SequentialJetPolicy::ExactFromFirstStep
                        || policy == SequentialJetPolicy::CandidateInstantaneousFromFirstStep
                        || (step >= 3 && policy != SequentialJetPolicy::Raw);
                    module_rt::ActualMapDefectParallelInput input;
                    if (use_correction && !candidate_defect)
                    {
                        module_rt::AcceptedCurvatureFoldedJets jets;
                        if (policy == SequentialJetPolicy::AcceptedCausalAfterTwoRawSteps
                            || policy == SequentialJetPolicy::AcceptedCausalAfterTwoOracleSteps
                            || policy == SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps)
                        {
                            const auto current = feedback_container(trial);
                            jets = feedback_causal_jets(history, current, node, true, false);
                        }
                        else
                        {
                            // Oracle-only reference-path jets: midpoint H and
                            // its derivatives use the independent continuous
                            // path, while stage_ry retains the current numeric
                            // endpoint average. These are not local jets on
                            // the candidate state's projection midpoint.
                            jets = sequential_exact_jets(model, reference.midpoint[step - 1]);
                        }
                        input = module_rt::prepare_shg_compensation_dense(2, jets, metric,
                            stage_ry, metric, metric, h, settings);
                    }
                    else
                    {
                        input.coefficient_generator = scale(stage_ry, -imaginary / 2.0);
                        input.physical_defect.assign(4, Complex(0.0, 0.0));
                        input.frames.left_root = metric;
                        input.frames.left_inverse_root = metric;
                        input.frames.stage_root = metric;
                        input.frames.stage_inverse_root = metric;
                        input.frames.right_root = metric;
                        input.frames.right_inverse_root = metric;
                        input.timestep_ha = h;
                        input.settings = settings.solve;
                    }
                    module_rt::ActualMapDefectStep result;
                    if (use_correction && candidate_defect)
                    {
                        const auto evaluate = [&](const Matrix& cs) {
                            const Matrix candidate_p = feedback_density(cs);
                            const BlochVector r{{2.0 * candidate_p[1].real(), 2.0 * candidate_p[1].imag(),
                                                 candidate_p[0].real() - candidate_p[3].real()}};
                            const auto jets = sequential_exact_jets(model, r);
                            // The defect uses the same Cs as the inner Y/X.
                            // The actual generator still uses this outer
                            // trial's unchanged endpoint-averaged stage_ry.
                            const auto prepared = module_rt::prepare_shg_compensation_dense(
                                2, jets, metric, stage_ry, metric, metric, h, settings);
                            return prepared.physical_defect;
                        };
                        result = module_rt::actual_map_defect_step_with_candidate_defect(
                            2, 1, q, input.coefficient_generator, evaluate, input.frames, h, input.settings);
                        trace.candidate_defect_evaluations += result.candidate_defect_evaluations;
                    }
                    else
                    {
                        result = module_rt::actual_map_defect_step(2, 1, q,
                            input.coefficient_generator, input.physical_defect, input.frames, h, input.settings);
                    }
                    const Matrix output = feedback_density(result.endpoint);
                    const Matrix output_h = model.hamiltonian(output);
                    const double density_closure = distance(output, guess);
                    const double h_closure = 2.0 * distance(output_h, trial)
                        / std::max(1.0, 2.0 * feedback_norm(trial));
                    if (density_closure <= density_limit && h_closure <= h_limit)
                    {
                        q = result.endpoint;
                        p = output;
                        previous_trial = trial;
                        previous_output = output_h;
                        accepted_iteration = iteration;
                        accepted_density_closure = density_closure;
                        accepted_h_closure = h_closure;
                        trace.maximum_inner_closure = std::max(trace.maximum_inner_closure, result.closure_residual);
                        accepted = true;
                        break;
                    }
                    for (int i = 0; i < 4; ++i) { guess[i] += 0.5 * (output[i] - guess[i]); }
                }
            }
            catch (const std::exception& error)
            {
                trace.failure = error.what();
                trace.failed_step = step;
                return trace;
            }
            if (!accepted)
            {
                trace.failure = "Sequential outer density/output-H closure failed";
                trace.failed_step = step;
                return trace;
            }
        }
        auto h_block = feedback_container(previous_output);
        const std::vector<const FeedbackContainer*> spins{&h_block};
        module_rt::MeasuredCurvatureAcceptance evidence;
        evidence.physical_scf_converged = true;
        evidence.independent_output_h_measured = true;
        evidence.electronic_step = step;
        evidence.scf_iteration = accepted_iteration;
        evidence.source_version = node.source_version;
        evidence.h_closure_residual = accepted_h_closure;
        evidence.h_closure_limit = h_limit;
        history.append_measured(spins, overlap, node, evidence);
        trace.maximum_density_closure = std::max(trace.maximum_density_closure, accepted_density_closure);
        trace.maximum_h_closure = std::max(trace.maximum_h_closure, accepted_h_closure);
        trace.maximum_energy_drift = std::max(trace.maximum_energy_drift,
            std::abs(model.excitation_energy(p) - initial_energy));
        trace.maximum_amplitude = std::max(trace.maximum_amplitude, distance(p, ground));
        Matrix reference_p = initial_density;
        if (step > 0) { reference_p = sequential_bloch_density(reference.endpoint[step - 1]); }
        trace.maximum_reference_projector_error = std::max(
            trace.maximum_reference_projector_error, distance(p, reference_p));
    }
    const Matrix exact = sequential_bloch_density(reference.final);
    trace.projector_error = distance(p, exact);
    trace.final_projector = p;
    trace.final_orbitals = q;
    trace.complete = true;
    return trace;
}
}

TEST(ShgCompensationStep, SequentialAnalyticAndCausalHistoryHaveIndependentFixedProblemReference)
{
    const FeedbackModel model{-0.7, 1.0, 0.1};
    const double seed = 0.1;
    const double duration = 2.0;
    const std::array<SequentialJetPolicy, 6> policies{{SequentialJetPolicy::Raw,
        SequentialJetPolicy::ExactFromFirstStep, SequentialJetPolicy::ExactAfterTwoRawSteps,
        SequentialJetPolicy::AcceptedCausalAfterTwoRawSteps,
        SequentialJetPolicy::AcceptedCausalAfterTwoOracleSteps,
        SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps}};
    const std::array<const char*, 6> names{{"raw", "oracle_exact_from_step1",
        "oracle_exact_after_raw2", "accepted_causal_after_raw2", "accepted_causal_after_oracle2",
        "accepted_causal_after_refined2"}};
    std::array<double, 6> previous_errors{{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};
    for (const int steps : {16, 32, 64, 128})
    {
        const auto reference = sequential_reference(model, seed, duration, steps, 512);
        const auto refined = sequential_reference(model, seed, duration, steps, 1024);
        const Matrix reference_density = sequential_bloch_density(reference.final);
        const Matrix refined_density = sequential_bloch_density(refined.final);
        const double oracle_difference = distance(reference_density, refined_density);
        ASSERT_LT(oracle_difference, 2e-13);
        const double radius_square = reference.final[0] * reference.final[0]
            + reference.final[1] * reference.final[1] + reference.final[2] * reference.final[2];
        EXPECT_NEAR(radius_square, 1.0, 2e-13);
        const Matrix initial_q{std::sqrt(1.0 - seed * seed), seed};
        const Matrix initial_density = feedback_density(initial_q);
        const double reference_energy_drift = std::abs(model.excitation_energy(reference_density)
            - model.excitation_energy(initial_density));
        EXPECT_LT(reference_energy_drift, 2e-13);
        std::array<SequentialResult, 6> results;
        for (std::size_t mode = 0; mode < policies.size(); ++mode)
        {
            const auto result = sequential_feedback_run(model, seed, duration, steps, reference, policies[mode],
                module_rt::ActualMapMidpointPolicy::OrbitalChord);
            results[mode] = result;
            std::cout.precision(17);
            std::cout << "sequential-reference mode=" << names[mode] << " steps=" << steps
                      << " T_au=" << duration << " h_au=" << duration / steps
                      << " gap=" << model.gap << " response=" << model.response
                      << " complete=" << result.complete << " error=" << result.projector_error
                      << " oracle_refinement=" << oracle_difference
                      << " max_energy_drift=" << result.maximum_energy_drift
                      << " max_density_amplitude=" << result.maximum_amplitude
                      << " max_rho_closure=" << result.maximum_density_closure
                      << " max_h_closure=" << result.maximum_h_closure;
            if (previous_errors[mode] > 0.0 && result.complete)
            {
                const double order = std::log(previous_errors[mode] / result.projector_error) / std::log(2.0);
                std::cout << " observed_order=" << order;
                if (mode == 0) { EXPECT_NEAR(order, 2.0, 0.15); }
                if (mode == 1 || mode >= 4) { EXPECT_GT(order, 3.6); }
                if (mode == 2 || mode == 3) { EXPECT_NEAR(order, 3.0, 0.2); }
            }
            std::cout << " failed_step=" << result.failed_step << " failure=" << result.failure << '\n';
            EXPECT_TRUE(result.complete) << names[mode] << ": " << result.failure;
            if (result.complete) { previous_errors[mode] = result.projector_error; }
        }
        // Exact midpoint jets are an oracle diagnostic, not an implementable
        // material provider. The causal path keeps the real raw1/raw2 startup;
        // its order and energy growth are printed without imposing fourth order.
        if (results[0].complete && results[1].complete)
        {
            EXPECT_LT(results[1].projector_error, results[0].projector_error);
        }
    }
}

TEST(ShgCompensationStep, CoarseSequentialOracleSeparatesStartupFromHistoryStability)
{
    const double seed = 0.01;
    const double duration = 16.0;
    const std::array<SequentialJetPolicy, 3> policies{{SequentialJetPolicy::Raw,
        SequentialJetPolicy::ExactFromFirstStep, SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps}};
    const std::array<const char*, 3> names{{"raw", "oracle_exact_from_step1",
                                         "accepted_causal_after_refined2"}};
    // These are two explicitly recorded energy-origin models. The independent
    // continuous density ODE is invariant under the scalar shift, whereas the
    // finite-step CN map is not silently shifted to improve its stability.
    for (const double occupied_energy : {-0.7, -2.35})
    {
        const FeedbackModel model{occupied_energy, 1.0, 0.1};
        for (const int steps : {8, 16, 32, 64})
        {
            const auto reference = sequential_reference(model, seed, duration, steps, 512);
            const auto refined = sequential_reference(model, seed, duration, steps, 1024);
            const Matrix reference_density = sequential_bloch_density(reference.final);
            const Matrix refined_density = sequential_bloch_density(refined.final);
            const double oracle_difference = distance(reference_density, refined_density);
            ASSERT_LT(oracle_difference, 2e-12);
            for (std::size_t mode = 0; mode < policies.size(); ++mode)
            {
                const auto result = sequential_feedback_run(model, seed, duration, steps, reference, policies[mode],
                    module_rt::ActualMapMidpointPolicy::OrbitalChord);
                std::cout.precision(17);
                std::cout << "coarse-sequential-reference mode=" << names[mode]
                          << " occupied_energy=" << occupied_energy
                          << " gap=" << model.gap << " response=" << model.response
                          << " steps=" << steps << " T_au=" << duration << " h_au=" << duration / steps
                          << " seed=" << seed << " complete=" << result.complete;
                if (result.complete) { std::cout << " error=" << result.projector_error; }
                else { std::cout << " error=unavailable"; }
                std::cout << " oracle_refinement=" << oracle_difference
                          << " max_energy_drift=" << result.maximum_energy_drift
                          << " max_density_amplitude=" << result.maximum_amplitude
                          << " max_rho_closure=" << result.maximum_density_closure
                          << " max_h_closure=" << result.maximum_h_closure
                          << " failed_step=" << result.failed_step << " failure=" << result.failure << '\n';
                if (mode == 0) { EXPECT_TRUE(result.complete) << result.failure; }
                // Deliberate coarse-step negative diagnostics retain every
                // failed prefix. Finiteness and local closure do not establish
                // continuum accuracy or physical stability of a returned path.
            }
        }
    }
}

TEST(ShgCompensationStep, CoarseSequentialMidpointPoliciesKeepTheSameRawStageAndIndependentOracle)
{
    const double seed = 0.01;
    const double duration = 16.0;
    const std::array<SequentialJetPolicy, 3> jet_policies{{SequentialJetPolicy::Raw,
        SequentialJetPolicy::ExactFromFirstStep, SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps}};
    const std::array<const char*, 3> jet_names{{"raw", "oracle_exact_from_step1",
                                              "accepted_causal_after_refined2"}};
    const std::array<const char*, 3> jet_states{{"none", "independent_reference_midpoint",
                                               "accepted_history_plus_current_candidate"}};
    const std::array<module_rt::ActualMapMidpointPolicy, 2> midpoint_policies{{
        module_rt::ActualMapMidpointPolicy::OrbitalChord,
        module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned}};
    const std::array<const char*, 2> midpoint_names{{"orbital_chord", "occupied_phase_aligned"}};
    for (const double occupied_energy : {-0.7, -2.35})
    {
        const FeedbackModel model{occupied_energy, 1.0, 0.1};
        std::array<std::array<double, 3>, 2> previous_errors{};
        const Matrix initial_q{std::sqrt(1.0 - seed * seed), seed};
        const Matrix initial_density = feedback_density(initial_q);
        const double initial_energy = model.excitation_energy(initial_density);
        for (const int steps : {8, 16, 32, 64})
        {
            const auto reference = sequential_reference(model, seed, duration, steps, 512);
            const auto refined = sequential_reference(model, seed, duration, steps, 1024);
            const Matrix reference_density = sequential_bloch_density(reference.final);
            const Matrix refined_density = sequential_bloch_density(refined.final);
            const double oracle_difference = distance(reference_density, refined_density);
            ASSERT_LT(oracle_difference, 2e-12);
            const double radius_square = reference.final[0] * reference.final[0]
                + reference.final[1] * reference.final[1] + reference.final[2] * reference.final[2];
            EXPECT_NEAR(radius_square, 1.0, 2e-12);
            EXPECT_NEAR(model.excitation_energy(reference_density), initial_energy, 2e-12);
            Matrix raw_projector;
            for (std::size_t midpoint = 0; midpoint < midpoint_policies.size(); ++midpoint)
            {
                for (std::size_t mode = 0; mode < jet_policies.size(); ++mode)
                {
                    const auto result = sequential_feedback_run(model, seed, duration, steps, reference,
                        jet_policies[mode], midpoint_policies[midpoint]);
                    std::cout.precision(17);
                    std::cout << "coarse-midpoint-reference midpoint=" << midpoint_names[midpoint]
                              << " mode=" << jet_names[mode] << " jet_state=" << jet_states[mode]
                              << " occupied_energy=" << occupied_energy
                              << " gap=" << model.gap << " response=" << model.response
                              << " steps=" << steps << " T_au=" << duration << " h_au=" << duration / steps
                              << " seed=" << seed << " complete=" << result.complete;
                    if (result.complete) { std::cout << " error=" << result.projector_error; }
                    else { std::cout << " error=unavailable"; }
                    if (previous_errors[midpoint][mode] > 0.0 && result.complete)
                    {
                        const double order = std::log(previous_errors[midpoint][mode] / result.projector_error)
                            / std::log(2.0);
                        std::cout << " observed_order=" << order;
                        // The last two levels in this lower-energy model also
                        // check the local-cubic cancellation's convergence.
                        // Coarser cases and the large energy-origin model are
                        // diagnostics, without forced success or accuracy.
                        if (occupied_energy == -0.7 && steps == 64 && mode != 0)
                        {
                            EXPECT_GT(order, 3.4);
                        }
                    }
                    std::cout << " oracle_refinement=" << oracle_difference
                              << " max_energy_drift=" << result.maximum_energy_drift
                              << " max_density_amplitude=" << result.maximum_amplitude
                              << " max_rho_closure=" << result.maximum_density_closure
                              << " max_h_closure=" << result.maximum_h_closure
                              << " failed_step=" << result.failed_step << " failure=" << result.failure << '\n';
                    if (mode == 0)
                    {
                        EXPECT_TRUE(result.complete) << result.failure;
                        if (midpoint == 0) { raw_projector = result.final_projector; }
                        else if (result.complete && !raw_projector.empty())
                        {
                            // A policy must not alter the uncorrected CN map.
                            EXPECT_LT(distance(raw_projector, result.final_projector), 1e-14);
                        }
                    }
                    if (result.complete) { previous_errors[midpoint][mode] = result.projector_error; }
                    else { previous_errors[midpoint][mode] = 0.0; }
                }
            }
        }
    }
}

TEST(ShgCompensationStep, CandidateBlochJetsAgreeWithIndependentMatrixChainRule)
{
    const FeedbackModel model{-2.35, 1.0, 0.1};
    const Matrix q{std::sqrt(0.91), Complex(0.18, -0.24)};
    const Matrix p = feedback_density(q);
    const BlochVector r{{2.0 * p[1].real(), 2.0 * p[1].imag(), p[0].real() - p[3].real()}};
    const auto jets = sequential_exact_jets(model, r);
    const Matrix h = model.hamiltonian(p);
    const Matrix hp = product(h, p);
    const Matrix ph = product(p, h);
    const Matrix pdot = scale(add(hp, ph, -1.0), -imaginary);
    const Complex hd_offdiagonal = model.response * (pdot[1] + pdot[2]);
    const Matrix hdot{0.0, hd_offdiagonal, hd_offdiagonal, 0.0};
    const Matrix hdp = product(hdot, p);
    const Matrix phd = product(p, hdot);
    const Matrix hpd = product(h, pdot);
    const Matrix pdh = product(pdot, h);
    const Matrix first_commutator = add(hdp, phd, -1.0);
    const Matrix second_commutator = add(hpd, pdh, -1.0);
    const Matrix pddot = scale(add(first_commutator, second_commutator), -imaginary);
    const Complex hdd_offdiagonal = model.response * (pddot[1] + pddot[2]);
    const Matrix hddot{0.0, hdd_offdiagonal, hdd_offdiagonal, 0.0};
    EXPECT_LT(distance(jets.hamiltonian.total_derivatives[0], h), 2e-15);
    EXPECT_LT(distance(jets.hamiltonian.total_derivatives[1], hdot), 2e-15);
    EXPECT_LT(distance(jets.hamiltonian.total_derivatives[2], hddot), 2e-15);
}

TEST(ShgCompensationStep, SameCandidateDefectMatchesIndependentJointEndpointRootsWithoutRephasing)
{
    // Frozen by the independent SciPy joint full-endpoint equations in
    // analysis/quasistatic-defect-theory/verify_aligned_response_compensation.py.
    // Receipt candidate-local-independent-python.json SHA256:
    // 57ebcb807da7ac8dea867f366b50e45a4be7df9b9e676abf1f41eeb692283321.
    // These complex values retain the returned phase; no rephasing is allowed.
    struct FrozenCase
    {
        double occupied_energy;
        double h;
        double seed;
        Matrix chord;
        Matrix aligned;
    };
    const std::array<FrozenCase, 2> cases{{
        {-0.7, 0.125, 0.1,
         {Complex(0.9911887942768177, 0.08664873172671235),
          Complex(0.09999044671789065, -0.00621948192192365)},
         {Complex(0.9911887952925893, 0.08664872147497563),
          Complex(0.09999044757059371, -0.006219449156457691)}},
        {-2.35, 1.0, 0.01,
         {Complex(-0.15997827781235055, 0.9870546573134518),
          Complex(0.010898128553332305, 0.003359300232702151)},
         {Complex(-0.15987672071068795, 0.9870787259069603),
          Complex(0.008574738735344253, 0.006441808155278116)}}}};
    for (const auto& sample : cases)
    {
        const FeedbackModel model{sample.occupied_energy, 1.0, 0.1};
        const auto reference = sequential_reference(model, sample.seed, sample.h, 1, 512);
        for (const auto midpoint : {module_rt::ActualMapMidpointPolicy::OrbitalChord,
                                    module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned})
        {
            const auto result = sequential_feedback_run(model, sample.seed, sample.h, 1, reference,
                SequentialJetPolicy::CandidateInstantaneousFromFirstStep, midpoint);
            ASSERT_TRUE(result.complete) << result.failure;
            const Matrix* expected = &sample.chord;
            const char* name = "orbital_chord";
            if (midpoint == module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned)
            {
                expected = &sample.aligned;
                name = "occupied_phase_aligned";
            }
            const double endpoint_error = distance(result.final_orbitals, *expected);
            std::cout.precision(17);
            std::cout << "same-cs-joint-root midpoint=" << name
                      << " occupied_energy=" << sample.occupied_energy << " h_au=" << sample.h
                      << " seed=" << sample.seed << " endpoint_error=" << endpoint_error
                      << " endpoint_re=[" << result.final_orbitals[0].real() << ','
                      << result.final_orbitals[1].real() << "] endpoint_im=["
                      << result.final_orbitals[0].imag() << ',' << result.final_orbitals[1].imag() << ']'
                      << " max_rho_closure=" << result.maximum_density_closure
                      << " max_h_closure=" << result.maximum_h_closure
                      << " max_inner_fresh_map_closure=" << result.maximum_inner_closure
                      << " successful_inner_K_calls=" << result.candidate_defect_evaluations << '\n';
            EXPECT_LT(endpoint_error, 2e-12);
            EXPECT_LE(result.maximum_density_closure, 1e-12);
            EXPECT_LE(result.maximum_h_closure, 1e-10);
            EXPECT_LE(result.maximum_inner_closure, 2e-14);
            EXPECT_GT(result.candidate_defect_evaluations, 1);
        }
    }
}

namespace
{
std::array<double, 2> report_candidate_sequence(const char* prefix, const FeedbackModel& model, const double seed,
    const double duration, const int steps, const char* midpoint, const char* mode,
    const double oracle_difference, const SequentialResult& result, const double previous_error,
    const double previous_path_error)
{
    std::cout.precision(17);
    std::cout << prefix << " midpoint=" << midpoint << " mode=" << mode
              << " occupied_energy=" << model.occupied_energy << " gap=" << model.gap
              << " response=" << model.response << " seed=" << seed << " T_au=" << duration
              << " steps=" << steps << " h_au=" << duration / steps << " complete=" << result.complete;
    double order = 0.0;
    double path_order = 0.0;
    if (result.complete)
    {
        std::cout << " error=" << result.projector_error;
        if (previous_error > 0.0)
        {
            order = std::log(previous_error / result.projector_error) / std::log(2.0);
            std::cout << " observed_order=" << order;
        }
        if (previous_path_error > 0.0)
        {
            path_order = std::log(previous_path_error / result.maximum_reference_projector_error) / std::log(2.0);
            std::cout << " observed_path_order=" << path_order;
        }
    }
    else { std::cout << " error=unavailable"; }
    std::cout << " oracle_refinement=" << oracle_difference
              << " max_reference_projector_error=" << result.maximum_reference_projector_error
              << " max_energy_drift=" << result.maximum_energy_drift
              << " max_density_amplitude=" << result.maximum_amplitude
              << " max_rho_closure=" << result.maximum_density_closure
              << " max_h_closure=" << result.maximum_h_closure
              << " max_inner_fresh_map_closure=" << result.maximum_inner_closure
              << " successful_inner_K_calls=" << result.candidate_defect_evaluations
              << " correction_scale=1";
    if (result.complete) { std::cout << " reference_error_scope=complete_node_grid"; }
    else { std::cout << " reference_error_scope=accepted_node_prefix"; }
    std::cout << " failed_step=" << result.failed_step << " failure=" << result.failure << '\n';
    return {{order, path_order}};
}
}

TEST(ShgCompensationStep, SameCandidateDefectHasFixedProblemFourthOrderAgainstIndependentBlochReference)
{
    const FeedbackModel model{-0.7, 1.0, 0.1};
    const double seed = 0.1;
    const double duration = 2.0;
    const std::array<SequentialJetPolicy, 2> jet_policies{{
        SequentialJetPolicy::CandidateInstantaneousFromFirstStep,
        SequentialJetPolicy::CandidateInstantaneousAfterTwoRefinedSteps}};
    const std::array<const char*, 2> names{{"candidate_local_from_step1", "candidate_local_after_refined2"}};
    const std::array<module_rt::ActualMapMidpointPolicy, 2> midpoint_policies{{
        module_rt::ActualMapMidpointPolicy::OrbitalChord,
        module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned}};
    const std::array<const char*, 2> midpoint_names{{"orbital_chord", "occupied_phase_aligned"}};
    std::array<std::array<double, 2>, 2> previous_errors{};
    std::array<std::array<double, 2>, 2> previous_path_errors{};
    for (const int steps : {16, 32, 64, 128})
    {
        const auto reference = sequential_reference(model, seed, duration, steps, 512);
        const auto refined = sequential_reference(model, seed, duration, steps, 1024);
        const double oracle_difference = sequential_reference_max_difference(reference, refined);
        ASSERT_LT(oracle_difference, 2e-13);
        for (std::size_t midpoint = 0; midpoint < midpoint_policies.size(); ++midpoint)
        {
            for (std::size_t mode = 0; mode < jet_policies.size(); ++mode)
            {
                const auto result = sequential_feedback_run(model, seed, duration, steps, reference,
                    jet_policies[mode], midpoint_policies[midpoint]);
                const auto orders = report_candidate_sequence("same-cs-reference", model, seed, duration,
                    steps, midpoint_names[midpoint], names[mode], oracle_difference, result,
                    previous_errors[midpoint][mode], previous_path_errors[midpoint][mode]);
                EXPECT_TRUE(result.complete) << result.failure;
                if (!result.complete)
                {
                    previous_errors[midpoint][mode] = 0.0;
                    previous_path_errors[midpoint][mode] = 0.0;
                    continue;
                }
                EXPECT_GT(result.candidate_defect_evaluations, 0);
                EXPECT_GE(result.maximum_reference_projector_error, result.projector_error);
                if (previous_errors[midpoint][mode] > 0.0)
                {
                    EXPECT_GT(orders[0], 3.6);
                    EXPECT_GT(orders[1], 3.6);
                }
                previous_errors[midpoint][mode] = result.projector_error;
                previous_path_errors[midpoint][mode] = result.maximum_reference_projector_error;
            }
        }
    }
}

TEST(ShgCompensationStep, CoarseSameCandidateDefectRetainsFailuresAndStartupMatchedHistoryControl)
{
    const double seed = 0.01;
    const double duration = 16.0;
    const std::array<SequentialJetPolicy, 4> jet_policies{{SequentialJetPolicy::Raw,
        SequentialJetPolicy::CandidateInstantaneousFromFirstStep,
        SequentialJetPolicy::CandidateInstantaneousAfterTwoRefinedSteps,
        SequentialJetPolicy::AcceptedCausalAfterTwoRefinedSteps}};
    const std::array<const char*, 4> names{{"raw", "candidate_local_from_step1",
        "candidate_local_after_refined2", "accepted_causal_after_refined2"}};
    const std::array<module_rt::ActualMapMidpointPolicy, 2> midpoint_policies{{
        module_rt::ActualMapMidpointPolicy::OrbitalChord,
        module_rt::ActualMapMidpointPolicy::OccupiedPhaseAligned}};
    const std::array<const char*, 2> midpoint_names{{"orbital_chord", "occupied_phase_aligned"}};
    for (const double occupied_energy : {-0.7, -2.35})
    {
        const FeedbackModel model{occupied_energy, 1.0, 0.1};
        std::array<std::array<double, 4>, 2> previous_errors{};
        std::array<std::array<double, 4>, 2> previous_path_errors{};
        for (const int steps : {8, 16, 32, 64})
        {
            const auto reference = sequential_reference(model, seed, duration, steps, 512);
            const auto refined = sequential_reference(model, seed, duration, steps, 1024);
            const double oracle_difference = sequential_reference_max_difference(reference, refined);
            ASSERT_LT(oracle_difference, 2e-12);
            for (std::size_t midpoint = 0; midpoint < midpoint_policies.size(); ++midpoint)
            {
                for (std::size_t mode = 0; mode < jet_policies.size(); ++mode)
                {
                    const auto result = sequential_feedback_run(model, seed, duration, steps, reference,
                        jet_policies[mode], midpoint_policies[midpoint]);
                    report_candidate_sequence("coarse-same-cs-reference", model, seed, duration, steps,
                        midpoint_names[midpoint], names[mode], oracle_difference, result,
                        previous_errors[midpoint][mode], previous_path_errors[midpoint][mode]);
                    // Deliberately retain failed inner/outer solves and all
                    // finite-but-inaccurate paths; closure is not accuracy.
                    if (mode == 0) { EXPECT_TRUE(result.complete) << result.failure; }
                    if (result.complete)
                    {
                        EXPECT_GE(result.maximum_reference_projector_error, result.projector_error);
                        previous_errors[midpoint][mode] = result.projector_error;
                        previous_path_errors[midpoint][mode] = result.maximum_reference_projector_error;
                    }
                    else
                    {
                        previous_errors[midpoint][mode] = 0.0;
                        previous_path_errors[midpoint][mode] = 0.0;
                    }
                }
            }
        }
    }
}

TEST(ShgCompensationStep, FrozenJointRootStageSeparatesSolutionExistenceFromNestedSolverReachability)
{
    const FeedbackModel model{-2.35, 1.0, 0.1};
    const double h = 2.0;
    const double seed = 0.01;
    const Matrix left{std::sqrt(1.0 - seed * seed), seed};
    // Independent Python joint-root receipt and phase convention are the
    // same as SameCandidateDefectMatchesIndependentJointEndpointRootsWithoutRephasing.
    const Matrix known_root{Complex(-0.6934141018046385, 0.7204797192736276),
                            Complex(-0.006653127039102412, -0.006449297206843501)};
    const Matrix initial_p = feedback_density(left);
    const Matrix root_p = feedback_density(known_root);
    const Matrix initial_h = model.hamiltonian(initial_p);
    const Matrix root_h = model.hamiltonian(root_p);
    const Matrix metric = identity();
    module_rt::ActualMapFrames frames;
    frames.left_root = metric;
    frames.left_inverse_root = metric;
    frames.stage_root = metric;
    frames.stage_inverse_root = metric;
    frames.right_root = metric;
    frames.right_inverse_root = metric;
    module_rt::ShgCompensationPreparationSettings settings;
    settings.solve.solver = module_rt::ActualMapDefectSolver::DenseReference;
    settings.solve.inner_solver = module_rt::ActualMapDefectInnerSolver::SafeguardedAnderson;
    settings.solve.midpoint_policy = module_rt::ActualMapMidpointPolicy::OrbitalChord;
    for (const bool freeze_known_root : {false, true})
    {
        Matrix frozen_p = initial_p;
        Matrix frozen_h = initial_h;
        const char* stage_name = "cold_guess";
        if (freeze_known_root)
        {
            frozen_p = root_p;
            frozen_h = root_h;
            stage_name = "known_joint_root";
        }
        const Matrix stage_ry = add(initial_h, frozen_h);
        const Matrix generator = scale(stage_ry, -imaginary / 2.0);
        const Matrix generator_before = generator;
        const Matrix left_before = left;
        int calls = 0;
        const auto evaluate = [&](const Matrix& cs) {
            ++calls;
            const Matrix p = feedback_density(cs);
            const BlochVector r{{2.0 * p[1].real(), 2.0 * p[1].imag(), p[0].real() - p[3].real()}};
            const auto jets = sequential_exact_jets(model, r);
            const auto prepared = module_rt::prepare_shg_compensation_dense(
                2, jets, metric, stage_ry, metric, metric, h, settings);
            return prepared.physical_defect;
        };
        bool closed = false;
        std::string failure;
        module_rt::ActualMapDefectStep result;
        try
        {
            result = module_rt::actual_map_defect_step_with_candidate_defect(
                2, 1, left, generator, evaluate, frames, h, settings.solve);
            closed = true;
        }
        catch (const std::exception& error) { failure = error.what(); }
        const int api_callback_evaluations = calls;
        EXPECT_EQ(left, left_before);
        EXPECT_EQ(generator, generator_before);

        // Independently apply the explicit 2x2 CN equation at the known
        // candidate, even if the nested solver threw. This does not turn a
        // failed API call into an accepted endpoint or change its cold path.
        const Matrix cs = module_rt::actual_map_projection_midpoint(
            2, 1, left, known_root, settings.solve.midpoint_policy, settings.solve.gram_floor);
        const Matrix k = evaluate(cs);
        const Matrix p = feedback_density(cs);
        const Matrix complement = add(metric, p, -1.0);
        const Matrix kh{std::conj(k[0]), std::conj(k[2]), std::conj(k[1]), std::conj(k[3])};
        const Matrix first_left = product(complement, k);
        const Matrix first = product(first_left, p);
        const Matrix second_left = product(p, kh);
        const Matrix second = product(second_left, complement);
        const Matrix x = add(second, first, -1.0);
        Matrix exponent = scale(generator, h);
        const double h3 = h * h * h;
        exponent = add(exponent, x, h3);
        const Matrix denominator = add(metric, exponent, -0.5);
        const Matrix numerator = add(metric, exponent, 0.5);
        const Matrix inverse_denominator = inverse(denominator);
        const Matrix cayley = product(inverse_denominator, numerator);
        Matrix fresh{cayley[0] * left[0] + cayley[2] * left[1],
                     cayley[1] * left[0] + cayley[3] * left[1]};
        const double magnitude = feedback_norm(fresh);
        for (auto& value : fresh) { value /= magnitude; }
        const Matrix fresh_p = feedback_density(fresh);
        const Matrix fresh_h = model.hamiltonian(fresh_p);
        const double root_fresh_q = distance(fresh, known_root);
        const double root_fresh_rho = distance(fresh_p, root_p);
        const double root_fresh_h = distance(fresh_h, root_h);
        const Matrix endpoint_sum{known_root[0] + left[0], known_root[1] + left[1]};
        const Matrix equation_residual{
            known_root[0] - left[0] - 0.5 * (exponent[0] * endpoint_sum[0] + exponent[2] * endpoint_sum[1]),
            known_root[1] - left[1] - 0.5 * (exponent[1] * endpoint_sum[0] + exponent[3] * endpoint_sum[1])};
        const double equation_scale = std::max(1.0, feedback_norm(left) + feedback_norm(known_root));
        const double root_equation_residual = feedback_norm(equation_residual) / equation_scale;
        std::cout.precision(17);
        std::cout << "frozen-root-stage stage=" << stage_name
                  << " occupied_energy=" << model.occupied_energy << " gap=" << model.gap
                  << " response=" << model.response << " h_au=" << h << " seed=" << seed
                  << " midpoint=orbital_chord correction_scale=1 inner_complete=" << closed
                  << " api_callback_evaluations=" << api_callback_evaluations;
        if (closed)
        {
            const Matrix output_p = feedback_density(result.endpoint);
            const Matrix output_h = model.hamiltonian(output_p);
            std::cout << " q_to_joint_root=" << distance(result.endpoint, known_root)
                      << " rho_to_joint_root=" << distance(output_p, root_p)
                      << " h_ha_to_joint_root=" << distance(output_h, root_h)
                      << " rho_to_frozen_state=" << distance(output_p, frozen_p)
                      << " h_ha_to_frozen_state=" << distance(output_h, frozen_h)
                      << " inner_fresh_map_closure=" << result.closure_residual;
            EXPECT_LE(result.closure_residual, settings.solve.relative_tolerance);
        }
        else
        {
            std::cout << " q_to_joint_root=unavailable rho_to_joint_root=unavailable h_ha_to_joint_root=unavailable"
                      << " rho_to_frozen_state=unavailable h_ha_to_frozen_state=unavailable inner_fresh_map_closure=unavailable";
        }
        // H-distance fields are absolute Frobenius norms in Hartree, not
        // the outer solver's normalized native-Ry closure metric.
        std::cout << " known_root_fresh_q_residual=" << root_fresh_q
                  << " known_root_fresh_rho_residual=" << root_fresh_rho
                  << " known_root_fresh_h_ha_residual=" << root_fresh_h
                  << " known_root_cn_equation_residual=" << root_equation_residual
                  << " failure=" << failure << '\n';
        if (freeze_known_root)
        {
            EXPECT_LT(root_fresh_q, 2e-12);
            EXPECT_LT(root_fresh_rho, 2e-12);
            EXPECT_LT(root_fresh_h, 2e-12);
            EXPECT_LT(root_equation_residual, 2e-12);
        }
        // A known-root stage is an oracle diagnostic, never a physical
        // predictor or evidence that the original outer path can reach it.
    }
}
