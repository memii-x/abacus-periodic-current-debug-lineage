#include "../physical_generator_jet.h"
#include "../metric_connection.h"
#include "../actual_map_defect_jet.h"
#include "../common_phase_stage_jet.h"
#include "../actual_map_defect_step.h"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using RootJets = std::array<Matrix, 4>;
using HamiltonianJets = std::array<Matrix, 3>;

Matrix multiply(const Matrix& a, const Matrix& b)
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

double distance(const Matrix& a, const Matrix& b)
{
    double error = 0.0;
    for (std::size_t j = 0; j < a.size(); ++j)
    {
        error = std::hypot(error, std::abs(a[j] - b[j]));
    }
    return error;
}

RootJets roots()
{
    return {{
        {1.6, Complex(.1,-.04), Complex(.1,.04),1.1},
        {.1,Complex(.2,-.06),Complex(.2,.06),-.12},
        {.04,Complex(.02,-.08),Complex(.02,.08),.06},
        {-.03,Complex(.01,.02),Complex(.01,-.02),.05}}};
}

HamiltonianJets physical()
{
    return {{
        {Complex(0.0,-.4),Complex(.13,-.07),Complex(-.13,-.07),Complex(0.0,-1.3)},
        {Complex(0.0,.08),Complex(-.03,.06),Complex(.03,.06),Complex(0.0,-.12)},
        {Complex(0.0,-.11),Complex(.04,.02),Complex(-.04,.02),Complex(0.0,.03)}}};
}

Matrix inverse(const Matrix& matrix)
{
    const Complex determinant = matrix[0] * matrix[3] - matrix[1] * matrix[2];
    Matrix result = {matrix[3], -matrix[1], -matrix[2], matrix[0]};
    for (auto& value : result)
    {
        value /= determinant;
    }
    return result;
}

HamiltonianJets inverse_from_adjugate(const RootJets& r)
{
    // Independent 2x2 quotient rule: adj(R(s))/det(R(s)).
    // In particular this does not differentiate R*U=I or reuse the recurrence.
    const Complex d0 = r[0][0]*r[0][3]-r[0][1]*r[0][2];
    const Complex d1 = r[1][0]*r[0][3]+r[0][0]*r[1][3]
                     -r[1][1]*r[0][2]-r[0][1]*r[1][2];
    const Complex d2 = r[2][0]*r[0][3]+2.0*r[1][0]*r[1][3]+r[0][0]*r[2][3]
                     -r[2][1]*r[0][2]-2.0*r[1][1]*r[1][2]-r[0][1]*r[2][2];
    HamiltonianJets adjugate;
    HamiltonianJets result;
    for (int order = 0; order < 3; ++order)
    {
        adjugate[order] = {r[order][3],-r[order][1],-r[order][2],r[order][0]};
        result[order] = Matrix(4);
    }
    for (int j = 0; j < 4; ++j)
    {
        result[0][j] = adjugate[0][j]/d0;
        result[1][j] = adjugate[1][j]/d0-adjugate[0][j]*d1/(d0*d0);
        result[2][j] = adjugate[2][j]/d0-2.0*adjugate[1][j]*d1/(d0*d0)
                     +adjugate[0][j]*(2.0*d1*d1/(d0*d0*d0)-d2/(d0*d0));
    }
    return result;
}

HamiltonianJets coefficient_hamiltonians(const RootJets& r, const HamiltonianJets& f)
{
    // Independent forward coordinate identity B=i R F R-i R Rdot.
    // True-time derivative product rule; no inverse-jet computation here.
    const int factorial[] = {1, 1, 2};
    const int binomial[3][3] = {{1,0,0},{1,1,0},{1,2,1}};
    HamiltonianJets b;
    const Complex plus_i(0.0, 1.0);
    for (int order = 0; order < 3; ++order)
    {
        b[order] = Matrix(4);
        for (int first = 0; first <= order; ++first)
        {
            for (int second = 0; second <= order - first; ++second)
            {
                const int third = order - first - second;
                const int weight = factorial[order] / (factorial[first] * factorial[second] * factorial[third]);
                const Matrix left = multiply(r[first], f[second]);
                const Matrix term = multiply(left, r[third]);
                for (int j = 0; j < 4; ++j)
                {
                    b[order][j] += plus_i * static_cast<double>(weight) * term[j];
                }
            }
            const int second = order - first;
            const Matrix connection = multiply(r[first], r[second + 1]);
            for (int j = 0; j < 4; ++j)
            {
                b[order][j] -= plus_i * static_cast<double>(binomial[order][first]) * connection[j];
            }
        }
    }
    return b;
}
}

TEST(InverseMetricRootJet, NoncommutingTrueDerivativesAndPhysicalBridge)
{
    const auto r = roots();
    const auto r_before = r;
    const Matrix ir = inverse(r[0]);
    const Matrix ir_before = ir;
    const auto expected = inverse_from_adjugate(r);
    const auto result = module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],ir,1e-11);
    const auto f = physical();
    const auto b = coefficient_hamiltonians(r,f);
    const auto bridge = module_rt::physical_generator_jet(2,r,ir,b,1e-11);
    const Matrix left = multiply(r[0],r[1]);
    const Matrix right = multiply(r[1],r[0]);
    EXPECT_GT(distance(left,right),.05);
    for (int order = 0; order < 3; ++order)
    {
        EXPECT_LT(distance(result.derivatives[order],expected[order]),2e-14);
        EXPECT_EQ(result.derivatives[order],bridge.inverse_root_derivatives[order]);
        EXPECT_EQ(result.residuals[order],bridge.inverse_derivative_residuals[order]);
        EXPECT_LT(result.residuals[order],2e-14);
    }
    Matrix half_second = expected[2];
    for (auto& value : half_second)
    {
        value *= .5;
    }
    EXPECT_GT(distance(result.derivatives[2],half_second),.01);
    EXPECT_EQ(r,r_before);
    EXPECT_EQ(ir,ir_before);
}

TEST(InverseMetricRootJet, DiagonalExponentialAndOwnedOutput)
{
    // U_j(s)=exp(-beta_j*s)/radius_j supplies independent closed forms.
    const double radius[] = {1.3,2.1};
    const double beta[] = {.1,-.2};
    Matrix r0(4);
    Matrix r1(4);
    Matrix r2(4);
    Matrix u0(4);
    for (int j = 0; j < 2; ++j)
    {
        const int index = j+2*j;
        r0[index] = radius[j];
        r1[index] = radius[j]*beta[j];
        r2[index] = radius[j]*beta[j]*beta[j];
        u0[index] = 1.0/radius[j];
    }
    const auto result = module_rt::inverse_metric_root_jet(2,r0,r1,r2,u0,1e-11);
    for (int j = 0; j < 2; ++j)
    {
        const int index = j+2*j;
        EXPECT_NEAR(std::abs(result.derivatives[1][index]+beta[j]/radius[j]),0.0,2e-16);
        EXPECT_NEAR(std::abs(result.derivatives[2][index]-beta[j]*beta[j]/radius[j]),0.0,2e-16);
    }
    const auto saved = result.derivatives;
    r0[0] = 9.0;
    r1[0] = 8.0;
    r2[0] = 7.0;
    u0[0] = 6.0;
    EXPECT_EQ(result.derivatives,saved);
    const auto r = roots();
    const Matrix ir = inverse(r[0]);
    const Matrix zero(4);
    const auto fixed = module_rt::inverse_metric_root_jet(2,r[0],zero,zero,ir,1e-11);
    EXPECT_EQ(fixed.derivatives[1],zero);
    EXPECT_EQ(fixed.derivatives[2],zero);
}

TEST(InverseMetricRootJet, UnitaryCovariance)
{
    const double value = 1.0/std::sqrt(2.0);
    const Matrix u = {value,Complex(0.0,value),Complex(0.0,value),value};
    const Matrix ud = {value,Complex(0.0,-value),Complex(0.0,-value),value};
    const auto rotate = [&](const Matrix& matrix) {
        const Matrix left = multiply(u,matrix);
        return multiply(left,ud);
    };
    const auto r = roots();
    const Matrix ir = inverse(r[0]);
    const Matrix rotated_r0 = rotate(r[0]);
    const Matrix rotated_r1 = rotate(r[1]);
    const Matrix rotated_r2 = rotate(r[2]);
    const Matrix rotated_ir = rotate(ir);
    const auto plain = module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],ir,1e-11);
    const auto rotated = module_rt::inverse_metric_root_jet(2,rotated_r0,rotated_r1,rotated_r2,rotated_ir,1e-11);
    for (int order = 0; order < 3; ++order)
    {
        const Matrix expected = rotate(plain.derivatives[order]);
        EXPECT_LT(distance(rotated.derivatives[order],expected),3e-14);
    }
}

TEST(InverseMetricRootJet, RejectsInvalidGeometryWithoutRepair)
{
    const auto r = roots();
    const Matrix ir = inverse(r[0]);
    auto bad_r = r;
    Matrix bad_ir = ir;
    bad_ir[0] += .01;
    const Matrix saved_ir = bad_ir;
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],bad_ir,1e-11),std::runtime_error);
    EXPECT_EQ(bad_ir,saved_ir);
    for (int order = 0; order < 3; ++order)
    {
        bad_r = r;
        bad_r[order].resize(3);
        EXPECT_THROW(module_rt::inverse_metric_root_jet(2,bad_r[0],bad_r[1],bad_r[2],ir,1e-11),std::runtime_error);
        bad_r = r;
        bad_r[order][0] += Complex(0.0,.1);
        const auto saved = bad_r;
        EXPECT_THROW(module_rt::inverse_metric_root_jet(2,bad_r[0],bad_r[1],bad_r[2],ir,1e-11),std::runtime_error);
        EXPECT_EQ(bad_r,saved);
        bad_r = r;
        bad_r[order][0] = std::numeric_limits<double>::infinity();
        EXPECT_THROW(module_rt::inverse_metric_root_jet(2,bad_r[0],bad_r[1],bad_r[2],ir,1e-11),std::runtime_error);
    }
    bad_ir = ir;
    bad_ir.resize(3);
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],bad_ir,1e-11),std::runtime_error);
    bad_ir = ir;
    bad_ir[0] += Complex(0.0,.1);
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],bad_ir,1e-11),std::runtime_error);
    bad_ir = ir;
    bad_ir[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],bad_ir,1e-11),std::runtime_error);
    const Matrix indefinite = {-1.0,0.0,0.0,2.0};
    const Matrix indefinite_inverse = {-1.0,0.0,0.0,.5};
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,indefinite,r[1],r[2],indefinite_inverse,1e-11),std::runtime_error);
    const Matrix singular = {0.0,0.0,0.0,2.0};
    EXPECT_THROW(module_rt::inverse_metric_root_jet(2,singular,r[1],r[2],ir,1e-11),std::runtime_error);
    EXPECT_THROW(module_rt::inverse_metric_root_jet(0,r[0],r[1],r[2],ir,1e-11),std::runtime_error);
    EXPECT_THROW(module_rt::inverse_metric_root_jet(-1,r[0],r[1],r[2],ir,1e-11),std::runtime_error);
    for (double tolerance : {0.0,-1.0,1.0,std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()})
    {
        EXPECT_THROW(module_rt::inverse_metric_root_jet(2,r[0],r[1],r[2],ir,tolerance),std::runtime_error);
    }
}

TEST(PhysicalGeneratorJet, NoncommutingTimeJetsAndExistingBridge)
{
    const auto r = roots();
    const auto f = physical();
    const auto b = coefficient_hamiltonians(r, f);
    const auto r_before = r;
    const auto b_before = b;
    const Matrix ir = inverse(r[0]);
    const auto result = module_rt::physical_generator_jet(2, r, ir, b, 1e-11);
    for (int order = 0; order < 3; ++order)
    {
        EXPECT_LT(distance(result.physical_derivatives[order], f[order]), 3e-14);
        EXPECT_LT(result.compatibility_residuals[order], 3e-14);
        EXPECT_LT(result.antihermitian_residuals[order], 3e-14);
        EXPECT_LT(result.inverse_derivative_residuals[order], 3e-14);
    }
    const Matrix s = multiply(r[0], r[0]);
    Matrix sd = multiply(r[0], r[1]);
    const Matrix other = multiply(r[1], r[0]);
    for (int j = 0; j < 4; ++j)
    {
        sd[j] += other[j];
    }
    const module_rt::MetricConnectionSettings settings;
    const auto older = module_rt::metric_connection(2, s, sd, result.coefficient_generator, settings);
    EXPECT_LT(distance(older.physical_generator, f[0]), 4e-14);
    module_rt::ActualMapJet map;
    map.root_derivatives = r;
    map.inverse_root = ir;
    map.physical_derivatives = result.physical_derivatives;
    map.coefficient_generator = result.coefficient_generator;
    map.stage_quadratic_coefficient = Matrix(4); // explicit frozen-L0 reference
    const auto defect = module_rt::actual_map_defect_jet(2, map, 1e-11);
    EXPECT_LT(defect.first_residual, 3e-14);
    EXPECT_LT(defect.second_residual, 3e-14);
    EXPECT_EQ(r, r_before);
    EXPECT_EQ(b, b_before);
}

TEST(PhysicalGeneratorJet, DiagonalExponentialRootClosedForm)
{
    const double radius[] = {1.3,2.1};
    const double beta[] = {.1,-.2};
    const double omega[] = {.4,1.3};
    const double omega_first[] = {.2,-.1};
    const double omega_second[] = {.3,.15};
    RootJets r;
    HamiltonianJets b;
    Matrix ir(4);
    for (auto& matrix : r)
    {
        matrix = Matrix(4);
    }
    for (auto& matrix : b)
    {
        matrix = Matrix(4);
    }
    for (int j = 0; j < 2; ++j)
    {
        const int index = j+2*j;
        const double square = radius[j]*radius[j];
        const double beta2 = beta[j]*beta[j];
        ir[index] = 1.0/radius[j];
        double derivative = radius[j];
        for (int order = 0; order < 4; ++order)
        {
            r[order][index] = derivative;
            derivative *= beta[j];
        }
        // r(t)=r0 exp(beta t), omega(t)=omega0+omega1 t+omega2 t^2/2.
        // B(t)=r(t)^2 [omega(t)-i beta] independently in scalar form.
        b[0][index] = square*Complex(omega[j],-beta[j]);
        b[1][index] = square*Complex(omega_first[j]+2.0*beta[j]*omega[j],-2.0*beta2);
        b[2][index] = square*Complex(omega_second[j]+4.0*beta[j]*omega_first[j]+4.0*beta2*omega[j],-4.0*beta2*beta[j]);
    }
    const auto result = module_rt::physical_generator_jet(2,r,ir,b,1e-11);
    const double* frequencies[] = {omega,omega_first,omega_second};
    for (int order = 0; order < 3; ++order)
    {
        for (int j = 0; j < 2; ++j)
        {
            const int index = j+2*j;
            const Complex expected(0.0,-frequencies[order][j]);
            EXPECT_NEAR(std::abs(result.physical_derivatives[order][index]-expected),0.0,2e-15);
        }
    }
}

TEST(PhysicalGeneratorJet, UnitaryCoordinateCovariance)
{
    const double value = 1.0/std::sqrt(2.0);
    const Matrix u = {value,Complex(0.0,value),Complex(0.0,value),value};
    const Matrix ud = {value,Complex(0.0,-value),Complex(0.0,-value),value};
    const auto rotate = [&](const Matrix& matrix) {
        const Matrix left = multiply(u,matrix);
        return multiply(left,ud);
    };
    const auto r = roots();
    const auto f = physical();
    const auto b = coefficient_hamiltonians(r,f);
    RootJets rotated_r;
    HamiltonianJets rotated_b;
    for (int order = 0; order < 4; ++order)
    {
        rotated_r[order] = rotate(r[order]);
    }
    for (int order = 0; order < 3; ++order)
    {
        rotated_b[order] = rotate(b[order]);
    }
    const Matrix ir = inverse(r[0]);
    const Matrix rotated_ir = rotate(ir);
    const auto result = module_rt::physical_generator_jet(2,rotated_r,rotated_ir,rotated_b,1e-11);
    for (int order = 0; order < 3; ++order)
    {
        const Matrix expected = rotate(f[order]);
        EXPECT_LT(distance(result.physical_derivatives[order],expected),4e-14);
    }
}

TEST(PhysicalGeneratorJet, RejectsMissingConnectionAndMistimedJets)
{
    const auto r = roots();
    const auto f = physical();
    const auto b = coefficient_hamiltonians(r,f);
    const Matrix ir = inverse(r[0]);
    auto bad = b;
    const Matrix left = multiply(r[0],f[0]);
    const Matrix hermitian = multiply(left,r[0]);
    for (int j = 0; j < 4; ++j)
    {
        bad[0][j] = Complex(0.0,1.0)*hermitian[j];
    }
    const auto before = bad;
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    EXPECT_EQ(bad,before);
    bad = b;
    bad[1] = b[0];
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    bad = b;
    bad[2] = b[1];
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    bad = b;
    for (auto& value : bad[0])
    {
        value *= 2.0; // wrong Ry/Ha interpretation also duplicates connection
    }
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    auto bad_r = r;
    bad_r[1] = Matrix(4);
    EXPECT_THROW(module_rt::physical_generator_jet(2,bad_r,ir,b,1e-11),std::runtime_error);
    Matrix bad_ir = ir;
    bad_ir[0] += .01;
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,bad_ir,b,1e-11),std::runtime_error);
    bad_r = r;
    bad_r[3][0] += Complex(0.0,.1);
    EXPECT_THROW(module_rt::physical_generator_jet(2,bad_r,ir,b,1e-11),std::runtime_error);
    bad = b;
    bad[2].resize(3);
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    bad = b;
    bad[1][0] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,bad,1e-11),std::runtime_error);
    EXPECT_THROW(module_rt::physical_generator_jet(0,r,ir,b,1e-11),std::runtime_error);
    EXPECT_THROW(module_rt::physical_generator_jet(2,r,ir,b,0.0),std::runtime_error);
}

TEST(PhysicalGeneratorJet, ArithmeticCommonPhaseStageFeedsCorrectedEndpoint)
{
    // R(alpha)=diag(r0 exp(beta alpha)); F=-i omega sigma_x.
    // Smooth A(t)=a0-E0 t-Edot t^2/2-Eddot t^3/6.
    // Saved-block model B(alpha,t)=i R(alpha) F R(alpha)
    //                           +i E(t) R(alpha) R_alpha(alpha).
    // This explicitly uses endpoint averaged B at common alpha, not L2=0.
    const double a0 = .31;
    const double e0 = .4;
    const double ed = .27;
    const double edd = -.19;
    const double beta[] = {.25,-.35};
    const double radii[] = {1.3,1.7};
    const double omega = .7;
    const Matrix f = {0.0,Complex(0.0,-omega),Complex(0.0,-omega),0.0};
    const Matrix zero(4);
    const auto root_at = [&](double a) {
        Matrix root(4);
        for (int j = 0; j < 2; ++j)
        {
            root[j+2*j] = radii[j]*std::exp(beta[j]*a);
        }
        return root;
    };
    const auto a_at = [&](double time) {
        return a0-e0*time-ed*time*time/2.0-edd*time*time*time/6.0;
    };
    const auto e_at = [&](double time) {
        return e0+ed*time+edd*time*time/2.0;
    };
    const auto b_at = [&](double a,double time) {
        const Matrix root = root_at(a);
        const Matrix left = multiply(root,f);
        Matrix b = multiply(left,root);
        const double field = e_at(time);
        for (auto& value : b)
        {
            value *= Complex(0.0,1.0);
        }
        for (int j = 0; j < 2; ++j)
        {
            const int index = j+2*j;
            b[index] += Complex(0.0,field*beta[j])*root[index]*root[index];
        }
        return b;
    };
    RootJets r;
    for (auto& matrix : r)
    {
        matrix = Matrix(4);
    }
    r[0] = root_at(a0);
    for (int j = 0; j < 2; ++j)
    {
        const int index = j+2*j;
        const double first = -e0*beta[j];
        r[1][index] = r[0][index]*first;
        r[2][index] = r[0][index]*(first*first-ed*beta[j]);
        r[3][index] = r[0][index]*(first*first*first-3.0*first*ed*beta[j]-edd*beta[j]);
    }
    const HamiltonianJets specified = {{f,zero,zero}};
    const auto total_b = coefficient_hamiltonians(r,specified);
    const Matrix ir = inverse(r[0]);
    const auto generator = module_rt::physical_generator_jet(2,r,ir,total_b,1e-11);
    module_rt::CommonPhaseStageInput input;
    input.overlap = multiply(r[0],r[0]);
    input.inverse_overlap = multiply(ir,ir);
    input.hamiltonian_ha = b_at(a0,0.0);
    input.overlap_phase_shift = zero;
    input.hamiltonian_phase_shift = zero;
    input.fixed_phase_hamiltonian_second_derivative = zero;
    for (int column = 0; column < 2; ++column)
    {
        for (int row = 0; row < 2; ++row)
        {
            const int index = row+2*column;
            input.hamiltonian_phase_shift[index] = ed*(beta[row]+beta[column])*input.hamiltonian_ha[index];
        }
        const int index = column+2*column;
        input.overlap_phase_shift[index] = 2.0*ed*beta[column]*input.overlap[index];
        input.fixed_phase_hamiltonian_second_derivative[index] = Complex(0.0,edd*beta[column])*input.overlap[index];
    }
    const auto stage = module_rt::common_phase_stage_jet(2,input,1e-11);
    EXPECT_LT(distance(stage.coefficient_generator,generator.coefficient_generator),2e-14);
    EXPECT_GT(distance(stage.stage_quadratic_coefficient,zero),.001);
    module_rt::ActualMapJet map;
    map.root_derivatives = r;
    map.inverse_root = ir;
    map.physical_derivatives = generator.physical_derivatives;
    map.coefficient_generator = stage.coefficient_generator;
    map.stage_quadratic_coefficient = stage.stage_quadratic_coefficient;
    const auto defect = module_rt::actual_map_defect_jet(2,map,1e-11);
    map.stage_quadratic_coefficient = zero;
    const auto omitted = module_rt::actual_map_defect_jet(2,map,1e-11);
    std::array<double,3> raw_error;
    std::array<double,3> fixed_error;
    std::array<double,3> omitted_error;
    const auto density = [](const Matrix& q) {
        return Matrix{q[0]*std::conj(q[0]),q[1]*std::conj(q[0]),
            q[0]*std::conj(q[1]),q[1]*std::conj(q[1])};
    };
    int counter = 0;
    for (double h : {.16,.08,.04})
    {
        const double tl = -h/2.0;
        const double tr = h/2.0;
        const double al = a_at(tl);
        const double ar = a_at(tr);
        const double as = (al+ar)/2.0;
        module_rt::ActualMapFrames frames;
        frames.left_root = root_at(al);
        frames.left_inverse_root = inverse(frames.left_root);
        frames.right_root = root_at(ar);
        frames.right_inverse_root = inverse(frames.right_root);
        frames.stage_root = root_at(as);
        frames.stage_inverse_root = inverse(frames.stage_root);
        Matrix bs = b_at(as,tl);
        const Matrix br = b_at(as,tr);
        for (int j = 0; j < 4; ++j)
        {
            bs[j] = (bs[j]+br[j])/2.0;
        }
        const Matrix sinv = multiply(frames.stage_inverse_root,frames.stage_inverse_root);
        Matrix lc = multiply(sinv,bs);
        for (auto& value : lc)
        {
            value *= Complex(0.0,-1.0);
        }
        const Matrix qleft = {std::cos(omega*tl),Complex(0.0,-std::sin(omega*tl))};
        const Matrix qexact = {std::cos(omega*tr),Complex(0.0,-std::sin(omega*tr))};
        module_rt::ActualMapDefectSettings settings;
        const auto raw = module_rt::actual_map_defect_step(2,1,qleft,lc,zero,frames,h,settings);
        const auto corrected = module_rt::actual_map_defect_step(2,1,qleft,lc,defect.defect,frames,h,settings);
        const auto wrong = module_rt::actual_map_defect_step(2,1,qleft,lc,omitted.defect,frames,h,settings);
        settings.solver = module_rt::ActualMapDefectSolver::LowRank;
        const auto thin = module_rt::actual_map_defect_step(2,1,qleft,lc,defect.defect,frames,h,settings);
        const Matrix target = density(qexact);
        const Matrix raw_density = density(raw.endpoint);
        const Matrix fixed_density = density(corrected.endpoint);
        const Matrix wrong_density = density(wrong.endpoint);
        raw_error[counter] = distance(raw_density,target);
        fixed_error[counter] = distance(fixed_density,target);
        omitted_error[counter] = distance(wrong_density,target);
        EXPECT_LT(distance(thin.endpoint,corrected.endpoint),4e-14);
        EXPECT_LT(corrected.max_cn_backward_error,1e-12);
        EXPECT_LT(corrected.endpoint_gram_error,1e-12);
        ++counter;
    }
    for (int j = 0; j < 2; ++j)
    {
        EXPECT_GT(raw_error[j]/raw_error[j+1],7.0);
        EXPECT_LT(raw_error[j]/raw_error[j+1],9.0);
        EXPECT_GT(fixed_error[j]/fixed_error[j+1],25.0);
        EXPECT_LT(fixed_error[j]/fixed_error[j+1],40.0);
        EXPECT_GT(omitted_error[j]/omitted_error[j+1],7.0);
        EXPECT_LT(omitted_error[j]/omitted_error[j+1],9.0);
    }
}
