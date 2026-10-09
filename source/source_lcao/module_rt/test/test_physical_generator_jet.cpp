#include "../physical_generator_jet.h"
#include "../metric_connection.h"
#include "../actual_map_defect_jet.h"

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
