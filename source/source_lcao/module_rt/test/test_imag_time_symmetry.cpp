#include "source_lcao/module_rt/imag_time_hybrid.h"
#include "source_lcao/module_rt/imag_time_symmetry.h"
#include <gtest/gtest.h>
#include <cmath>

namespace
{
using M = ModuleBase::ComplexMatrix;
using C = std::complex<double>;
using namespace module_rt;
M adjoint(const M& a) { return ModuleBase::transpose(a,true); }
M conjugate(M a)
{
    for (int i = 0; i < a.size; ++i) { a.c[i] = std::conj(a.c[i]); }
    return a;
}
M unit(const int size)
{
    M a(size,size);
    a.set_as_identity_matrix();
    return a;
}
double inner(const M& a, const M& b)
{
    double value = 0.0;
    for (int i = 0; i < a.size; ++i) { value += std::real(std::conj(a.c[i])*b.c[i]); }
    return value;
}
double difference(const M& a, const M& b) { const M delta=a-b; return std::sqrt(inner(delta,delta)); }
M sample(const int rows, const int columns, const double shift)
{
    M a(rows,columns);
    for (int i = 0; i < a.size; ++i) { a.c[i] = C(std::sin(i+shift),std::cos(0.31*i-shift)); }
    return a;
}
struct Model
{
    M source;
    M metric;
    M ao;
    M inverse_ao;
    M gauge;
    M target;
    M target_metric;
    Model(const bool anti)
    {
        M basis = unit(4);
        M inverse_basis = unit(4);
        basis(0,2)=C(0,0.2);
        basis(1,3)=0.15;
        inverse_basis(0,2)=-basis(0,2);
        inverse_basis(1,3)=-basis(1,3);
        metric=adjoint(basis)*basis;
        M q(4,2);
        q(0,0)=std::cos(0.3);
        q(2,0)=C(0,std::sin(0.3));
        q(1,1)=std::cos(0.5);
        q(3,1)=C(0,-std::sin(0.5));
        source=inverse_basis*q;
        ao=unit(4);
        ao(0,0)=C(0,2);
        ao(1,1)=0.5;
        ao(2,2)=1.3;
        ao(3,3)=C(0,-0.8);
        inverse_ao=unit(4);
        for (int i=0;i<4;++i) { inverse_ao(i,i)=1.0/ao(i,i); }
        gauge=unit(2);
        gauge(0,0)=gauge(1,1)=std::cos(0.37);
        gauge(0,1)=gauge(1,0)=C(0,std::sin(0.37));
        target=ao*(anti?conjugate(source):source)*gauge;
        target_metric=adjoint(inverse_ao)*(anti?conjugate(metric):metric)*inverse_ao;
    }
};

TEST(ImagTimeMagneticSewing, NonorthogonalComplexMetricAndRealAdjoint)
{
    for (const bool anti : {false,true})
    {
        const Model model(anti);
        const auto map=align_magnetic_occupied_map(model.ao,anti,model.source,model.target,model.target_metric,1e-11);
        EXPECT_LT(difference(magnetic_coefficient_image(map,model.source),model.target),1e-12);
        const M delta=sample(4,2,0.17);
        const M covector=sample(4,2,0.83);
        EXPECT_NEAR(inner(covector,magnetic_coefficient_image(map,delta)),
                    inner(magnetic_real_adjoint(map,covector),delta),1e-12);
        const M transformed=magnetic_covector_image(map,covector);
        EXPECT_LT(difference(magnetic_real_adjoint(map,transformed),covector),1e-12);
        EXPECT_GT(difference(transformed,magnetic_coefficient_image(map,covector)),0.1);
    }
}

TEST(ImagTimeMagneticSewing, KramersStabilizerProjectsSubspaceNotColumns)
{
    M j(2,2);
    j(0,1)=1.0;
    j(1,0)=-1.0;
    EXPECT_LT(difference(j*conjugate(j),-1.0*unit(2)),1e-14);
    const auto identity=align_magnetic_occupied_map(unit(2),false,unit(2),unit(2),unit(2),1e-12);
    const auto theta=align_magnetic_occupied_map(j,true,unit(2),unit(2),unit(2),1e-12);
    EXPECT_GT(difference(j,unit(2)),1.0);
    EXPECT_LT(difference(magnetic_coefficient_image(theta,unit(2)),unit(2)),1e-13);
    const ImagTimePointReduction reduction({0},{identity},{{theta}},1e-12);
    const M projected=reduction.project_coefficients(0,sample(2,2,0.4));
    EXPECT_LT(difference(magnetic_coefficient_image(theta,projected),projected),1e-13);
    EXPECT_LT(difference(reduction.project_coefficients(0,projected),projected),1e-13);
    M odd(2,1);
    odd(0,0)=1.0;
    EXPECT_THROW(align_magnetic_occupied_map(j,true,odd,odd,unit(2),1e-12),std::domain_error);
}

TEST(ImagTimeMagneticSewing, StarWeightsCountEachFullPointOnce)
{
    const Model model(true);
    const auto identity=align_magnetic_occupied_map(unit(4),false,model.source,model.source,model.metric,1e-11);
    const auto member=align_magnetic_occupied_map(model.ao,true,model.source,model.target,model.target_metric,1e-11);
    const ImagTimePointReduction reduction({0,0,2},{identity,member,identity},{{},{},{}},1e-11);
    EXPECT_EQ(reduction.representatives(),std::vector<int>({0,2}));
    EXPECT_EQ(reduction.multiplicities(),std::vector<int>({2,0,1}));
    const KSpaceMatrices representatives={sample(4,2,0.2),M(4,2),sample(4,2,0.7)};
    const auto restored=reduction.restore_coefficients(representatives);
    const KSpaceMatrices full_gradient={sample(4,2,0.9),sample(4,2,1.1),sample(4,2,1.4)};
    const auto reduced_gradient=reduction.mean_representative_covectors(full_gradient);
    double full=0.0;
    for(int k=0;k<3;++k) { full+=inner(full_gradient[k],restored[k])/3.0; }
    const double reduced=(2.0*inner(reduced_gradient[0],representatives[0])
                          +inner(reduced_gradient[2],representatives[2]))/3.0;
    EXPECT_NEAR(full,reduced,2e-12);
    KSpaceMatrices owned_sum(3, M(4, 2));
    KSpaceMatrices pulled_sum(3, M(4, 2));
    for (int rank = 0; rank < 2; ++rank)
    {
        ImagTimeExecution execution;
        execution.rank = rank;
        execution.ranks = 2;
        execution.threads = true;
        // Empty collective callbacks expose owned contributions for this test.
        const auto owned = reduction.restore_coefficients(representatives, execution);
        const auto pulled = reduction.mean_representative_covectors(full_gradient, execution);
        for (int k = 0; k < 3; ++k)
        {
            owned_sum[k] += owned[k];
            pulled_sum[k] += pulled[k];
        }
    }
    for (int k = 0; k < 3; ++k)
    {
        EXPECT_LT(difference(owned_sum[k], restored[k]), 1e-12);
        EXPECT_LT(difference(pulled_sum[k], reduced_gradient[k]), 1e-12);
    }
    const auto covectors=reduction.restore_covectors(representatives);
    const auto roundtrip=reduction.mean_representative_covectors(covectors);
    EXPECT_LT(difference(roundtrip[0],representatives[0]),1e-12);
    EXPECT_LT(difference(roundtrip[2],representatives[2]),1e-12);
}

TEST(ImagTimeMagneticSewing, RejectsNoninvariantSubspaceAndInvalidStars)
{
    const Model model(false);
    M broken=model.target;
    broken(3,0)+=0.1;
    EXPECT_THROW(align_magnetic_occupied_map(model.ao,false,model.source,broken,model.target_metric,1e-11),std::domain_error);
    const auto identity=align_magnetic_occupied_map(unit(4),false,model.source,model.source,model.metric,1e-11);
    EXPECT_THROW(ImagTimePointReduction({1,0},{identity,identity},{{},{}},1e-11),std::invalid_argument);
}
TEST(ImagTimeMagneticSewing, RepresentativeOptimizerMatchesFullSpinorSolution)
{
    const M metric = unit(4);
    M initial(4, 2);
    initial(0, 0) = initial(1, 1) = std::cos(0.3);
    initial(2, 0) = initial(3, 1) = std::sin(0.3);
    M j(4, 4);
    j(0, 1) = j(2, 3) = 1.0;
    j(1, 0) = j(3, 2) = -1.0;
    const auto identity = align_magnetic_occupied_map(metric, false, initial, initial, metric, 1e-12);
    const auto theta = align_magnetic_occupied_map(j, true, initial, initial, metric, 1e-12);
    const ImagTimePointReduction reduction({0, 1, 1}, {identity, identity, theta}, {{theta}, {}, {}}, 1e-12);
    HybridFieldGeometry geometry;
    geometry.metric.assign(3, metric);
    geometry.source_dipole.assign(3, M(4, 4));
    const std::array<int, 3> mesh = {{3, 1, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> electric = {{0, 0, 0}};
    const HybridFiniteFieldOperator field(mesh, lattice, electric, geometry);
    M h = unit(4);
    h(0, 0) = h(1, 1) = -1.0;
    const auto material = [&](const KSpaceMatrices& columns) {
        MaterialEvaluation value;
        value.energy = 0.0;
        for (const auto& c : columns)
        {
            const M gradient = h * c;
            value.gradient.push_back(gradient);
            value.energy += inner(c, gradient) / columns.size();
        }
        return value;
    };
    const KSpaceMatrices starting(3, initial);
    const KSpaceMatrices preconditioner;
    const ImagTimeConvergenceCheck check;
    const auto full = solve_imag_time_hybrid(field, material, starting, preconditioner, 1e-8, 200, check);
    const auto reduced = solve_imag_time_hybrid(field, material, starting, preconditioner, 1e-8, 200, check, &reduction);
    EXPECT_LT(full.residual, 1e-8);
    EXPECT_LT(reduced.residual, 1e-8);
    EXPECT_NEAR(full.energy, reduced.energy, 1e-12);
    EXPECT_NEAR(reduced.energy, -2.0, 1e-12);
    for (int k = 0; k < 3; ++k)
    {
        const M full_projector = full.occupied[k] * adjoint(full.occupied[k]);
        const M reduced_projector = reduced.occupied[k] * adjoint(reduced.occupied[k]);
        EXPECT_LT(difference(full_projector, reduced_projector), 1e-8);
    }
    int confirmations = 0;
    int first_converged_iteration = -1;
    int full_verifications = 0;
    const ImagTimeConvergenceCheck physical = [&](const ImagTimeHybridResult& state) {
        if (state.residual >= 1e-8) { confirmations = 0; return false; }
        if (first_converged_iteration < 0) { first_converged_iteration = state.iterations; }
        return ++confirmations >= 2;
    };
    const MaterialObjective verified_material = [&](const KSpaceMatrices& columns) {
        ++full_verifications;
        return material(columns);
    };
    const auto confirmed = solve_imag_time_hybrid(field, material, starting, preconditioner,
                                                  1e-8, 200, physical, &reduction, verified_material);
    EXPECT_EQ(full_verifications, 1);
    EXPECT_EQ(confirmed.iterations, first_converged_iteration);
    EXPECT_EQ(confirmations, 2);
    EXPECT_NEAR(confirmed.energy, full.energy, 1e-12);
    EXPECT_LT(confirmed.residual, 1e-8);
    // A noncovariant normal extension proportional to C changes Lagrange
    // multipliers but not the functional or gradient on the Stiefel manifold.
    const MaterialObjective normal_extension = [&](const KSpaceMatrices& columns) {
        auto value = material(columns);
        M multiplier(2, 2);
        multiplier(0, 0) = 0.13;
        multiplier(1, 1) = -0.07;
        const M extension = columns[2] * multiplier;
        value.gradient[2] += extension;
        value.energy += (inner(columns[2], extension) - 0.06) / columns.size();
        return value;
    };
    const auto extended = solve_imag_time_hybrid(field, normal_extension, starting, preconditioner,
                                                 1e-8, 200, check, &reduction, material);
    EXPECT_NEAR(extended.energy, full.energy, 1e-12);
    EXPECT_LT(extended.residual, 1e-8);
    const MaterialObjective wrong_energy = [&](const KSpaceMatrices& columns) {
        auto value = material(columns);
        value.energy += 0.01;
        return value;
    };
    EXPECT_THROW(solve_imag_time_hybrid(field, wrong_energy, starting, preconditioner, 1e-8, 200,
                                       check, &reduction, material), std::domain_error);
    // A spin-asymmetric Hamiltonian can converge inside the restricted space,
    // but must not pass the independently recomputed full-space residual.
    h(0, 2) = h(2, 0) = 0.1;
    EXPECT_THROW(solve_imag_time_hybrid(field, material, starting, preconditioner, 1e-8, 200, check, &reduction),
                 std::domain_error);
}

TEST(ImagTimeMagneticSewing, FullPauliBlocksRotatePhysicalYAndOrbitalOffdiagonals)
{
    M orbital(2, 2);
    orbital(0, 1) = 1.0;
    orbital(1, 0) = -1.0;
    std::array<M, 4> source;
    for (auto& component : source) { component.create(2, 2); }
    source[0] = unit(2);
    source[2](0, 0) = 0.3;
    source[2](0, 1) = source[2](1, 0) = 0.2;
    const std::array<std::array<double, 3>, 3> c3 = {{{{0, 0, 1}}, {{1, 0, 0}}, {{0, 1, 0}}}};
    const auto unitary = magnetic_pauli_image(orbital, c3, false, source);
    const auto anti = magnetic_pauli_image(orbital, c3, true, source);
    const M expected = orbital * source[2] * adjoint(orbital);
    EXPECT_LT(difference(unitary[3], expected), 1e-13);
    EXPECT_LT(difference(anti[3], -1.0*expected), 1e-13);
    EXPECT_LT(difference(unitary[0], anti[0]), 1e-13);
    EXPECT_NEAR(unitary[3](0, 1).real(), -0.2, 1e-13);
}

TEST(ImagTimeMagneticSewing, ReversedShiftedAntiunitaryStringsMatchFullEnergyAndGradient)
{
    M j(4, 4);
    j(0, 1) = j(2, 3) = 1.0;
    j(1, 0) = j(3, 2) = -1.0;
    const M metric = unit(4);
    KSpaceMatrices initial(6, M(4, 2));
    for (int k = 0; k < 3; ++k)
    {
        initial[k](0, 0) = std::cos(0.2+0.04*k);
        initial[k](2, 0) = std::sin(0.2+0.04*k) * std::polar(1.0, 0.35*k);
        initial[k](1, 1) = std::cos(0.4-0.02*k);
        initial[k](3, 1) = std::sin(0.4-0.02*k) * std::polar(1.0, -0.27*k);
    }
    ImagTimeStringReduction proposed;
    proposed.images.resize(2);
    proposed.images[0].source = 0;
    auto& image = proposed.images[1];
    image.source = 0;
    image.permutation = {1, 0, 2};
    for (int i = 0; i < 3; ++i)
    {
        const int target = 3+image.permutation[i];
        initial[target] = j * conjugate(initial[i]);
        image.endpoints.push_back(align_magnetic_occupied_map(j, true, initial[i], initial[target], metric, 1e-12));
    }
    HybridFieldGeometry geometry;
    geometry.metric.assign(6, metric);
    geometry.source_dipole.assign(6, M(4, 4));
    geometry.cross_overlap[0].assign(6, metric);
    const std::array<int, 3> mesh = {{3, 2, 1}};
    const std::array<std::array<double, 3>, 3> lattice = {{{{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}};
    const std::array<double, 3> electric = {{0.03, 0, 0}};
    ImagTimeExecution execution;
    execution.threads = true;
    const HybridFiniteFieldOperator full(mesh, lattice, electric, geometry, execution);
    const HybridFiniteFieldOperator reduced(mesh, lattice, electric, geometry, execution, initial, proposed);
    EXPECT_EQ(full.independent_strings(), 2);
    ASSERT_EQ(reduced.independent_strings(), 1);
    const auto reference = full.evaluate(initial, nullptr, false);
    for (int trial = 0; trial < 2; ++trial)
    {
        if (trial == 1)
        {
            initial[0](0, 0) = std::cos(0.24);
            initial[0](2, 0) = std::sin(0.24);
            for (int i = 0; i < 3; ++i)
            {
                initial[3+image.permutation[i]] = magnetic_coefficient_image(image.endpoints[i], initial[i]);
            }
        }
        const auto expected = full.evaluate(initial, &reference, false);
        const auto actual = reduced.evaluate_reduced(initial, &reference);
        EXPECT_NEAR(expected.energy, actual.energy, 1e-12);
        for (int k = 0; k < 6; ++k) { EXPECT_LT(difference(expected.gradient[k], actual.gradient[k]), 1e-10); }
        const auto force_state = reduced.evaluate(initial, &actual, true);
        EXPECT_NEAR(force_state.energy, expected.energy, 1e-12);
        EXPECT_EQ(force_state.geometry_adjoint.cross_overlap[0].size(), 6u);
        for (int k = 0; k < 6; ++k) { EXPECT_LT(difference(force_state.gradient[k], expected.gradient[k]), 1e-10); }
    }
}

}
