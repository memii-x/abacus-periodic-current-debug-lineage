#include "../frozen_gap_preconditioner.h"
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

extern "C" void zgesv_(const int*,const int*,std::complex<double>*,const int*,int*,
    std::complex<double>*,const int*,int*);

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
Matrix product(const int rows, const int columns, const int inner,
    const Matrix& a, const Matrix& b)
{
    Matrix out(rows*columns);
    for (int col = 0; col < columns; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            for (int k = 0; k < inner; ++k) { out[row+rows*col] += a[row+rows*k]*b[k+inner*col]; }
        }
    }
    return out;
}
double distance(const Matrix& a, const Matrix& b)
{
    double error = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) { error = std::hypot(error,std::abs(a[i]-b[i])); }
    return error;
}
Matrix hamiltonian()
{
    return {-.7,Complex(.1,-.2),Complex(.02,.03),
        Complex(.1,.2),.4,Complex(0,-.15),Complex(.02,-.03),Complex(0,.15),6.0};
}
Matrix left()
{
    return {1.2,Complex(0,-.1),0.0,Complex(0,.1),.8,0.0};
}
Matrix residual()
{
    return {Complex(.2,.1),Complex(-.4,.2),Complex(.1,-.2),
        Complex(.3,-.2),Complex(.2,-.1),Complex(-.1,.3)};
}
}

TEST(FrozenGapPreconditioner, DiagonalGapActionAndScalarIdentity)
{
    const double h = 1.65;
    const Matrix input{Complex(.2,.1),Complex(-.3,.4),Complex(.5,-.2)};
    const Matrix q{1.3,0.0,0.0};
    const Matrix diagonal{-.7,0.0,0.0,0.0,.4,0.0,0.0,0.0,6.0};
    const module_rt::FrozenGapPreconditioner inverse(3,1,diagonal,q,h,1e-12,1e-11);
    const auto output = inverse.apply(input);
    double maximum = 0.0;
    for (int row = 0; row < 3; ++row)
    {
        const double gap = diagonal[row+3*row].real()+.7;
        const double phase = h*gap*(1+h*h*gap*gap/12)/2;
        EXPECT_NEAR(std::abs(output[row]-input[row]/Complex(1,phase)),0.0,2e-14);
        maximum = std::max(maximum,std::abs(phase));
    }
    EXPECT_NEAR(inverse.maximum_phase(),maximum,2e-12);
    Matrix scalar(9);
    for (int i = 0; i < 3; ++i) { scalar[i+3*i] = -2.35; }
    const module_rt::FrozenGapPreconditioner identity(3,2,scalar,left(),h,1e-12,1e-11);
    EXPECT_LT(distance(identity.apply(residual()),residual()),2e-14);
}

TEST(FrozenGapPreconditioner, ComplexNonunitGramMatchesIndependentKroneckerSolve)
{
    const int n = 3;
    const int m = 2;
    const int dimension = n*m;
    const double h = 1.65;
    const Matrix h0 = hamiltonian();
    const Matrix a{-.7,Complex(.1,-.2),Complex(.1,.2),.4};
    const Matrix t{1.2,Complex(0,-.1),Complex(0,.1),.8};
    Matrix inverse_t{.8,Complex(0,.1),Complex(0,-.1),1.2};
    for (auto& value : inverse_t) { value /= .95; }
    Matrix delta(dimension*dimension);
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j)
        {
            for (int row = 0; row < n; ++row)
            {
                for (int col = 0; col < n; ++col)
                {
                    delta[row+n*i+dimension*(col+n*j)] =
                        (i == j ? h0[row+n*col] : Complex(0,0))
                        -(row == col ? a[j+m*i] : Complex(0,0));
                }
            }
        }
    }
    const Matrix square = product(dimension,dimension,dimension,delta,delta);
    const Matrix cube = product(dimension,dimension,dimension,square,delta);
    Matrix system(delta.size());
    for (std::size_t i = 0; i < system.size(); ++i) { system[i] = Complex(0,h/2)*(delta[i]+h*h*cube[i]/12.0); }
    for (int i = 0; i < dimension; ++i) { system[i+dimension*i] += 1.0; }
    const Matrix original_system = system;
    Matrix white = product(n,m,m,residual(),inverse_t);
    const Matrix rhs = white;
    std::vector<int> pivots(dimension);
    const int nrhs = 1;
    int info = 0;
    zgesv_(&dimension,&nrhs,system.data(),&dimension,pivots.data(),white.data(),&dimension,&info);
    ASSERT_EQ(info,0);
    EXPECT_LT(distance(product(dimension,1,dimension,original_system,white),rhs),2e-12);
    const auto expected = product(n,m,m,white,t);
    const module_rt::FrozenGapPreconditioner inverse(n,m,h0,left(),h,1e-12,1e-11);
    const auto actual = inverse.apply(residual());
    EXPECT_LT(distance(actual,expected),2e-12);

    Matrix shifted = h0;
    for (int i = 0; i < n; ++i) { shifted[i+n*i] -= 2.35; }
    const module_rt::FrozenGapPreconditioner shifted_inverse(n,m,shifted,left(),h,1e-12,1e-11);
    EXPECT_LT(distance(actual,shifted_inverse.apply(residual())),2e-12);
    const double c = 1/std::sqrt(2.0);
    const Matrix rotation{c,Complex(0,c),Complex(0,c),c};
    const module_rt::FrozenGapPreconditioner rotated(n,m,h0,product(n,m,m,left(),rotation),h,1e-12,1e-11);
    EXPECT_LT(distance(rotated.apply(product(n,m,m,residual(),rotation)),
        product(n,m,m,actual,rotation)),2e-12);
}

TEST(FrozenGapPreconditioner, GeometrySplitLeavesStationaryOccupiedDirectionsUnscaled)
{
    const Matrix diagonal{-.7,0.0,0.0,0.0,.4,0.0,0.0,0.0,6.0};
    const Matrix q = left();
    const Matrix mixing{0.0,1.0,1.0,0.0};
    const Matrix direction = product(3,2,2,q,mixing);
    const module_rt::FrozenGapPreconditioner inverse(3,2,diagonal,q,4.13,1e-12,1e-11);
    EXPECT_GT(distance(inverse.apply(direction),direction),0.1);
    EXPECT_LT(distance(inverse.apply_geometry_split(direction),direction),3e-13);
    const Matrix transverse{0.0,0.0,Complex(.2,.1),0.0,0.0,Complex(-.3,.2)};
    EXPECT_LT(distance(inverse.apply_geometry_split(transverse),inverse.apply(transverse)),3e-13);
}

TEST(FrozenGapPreconditioner, GeometrySplitPreservesOccupiedBlockAndCovariance)
{
    const Matrix h = hamiltonian();
    const Matrix q = left();
    const Matrix input = residual();
    const module_rt::FrozenGapPreconditioner inverse(3,2,h,q,1.65,1e-12,1e-11);
    const Matrix output = inverse.apply_geometry_split(input);
    for (int column = 0; column < 2; ++column)
    {
        for (int row = 0; row < 2; ++row)
        {
            EXPECT_NEAR(std::abs(output[row+3*column]-input[row+3*column]),0.0,3e-13);
        }
    }
    Matrix shifted = h;
    for (int i = 0; i < 3; ++i) { shifted[i+3*i] -= 2.35; }
    const module_rt::FrozenGapPreconditioner shifted_inverse(3,2,shifted,q,1.65,1e-12,1e-11);
    EXPECT_LT(distance(output,shifted_inverse.apply_geometry_split(input)),3e-13);
    const double c = 1/std::sqrt(2.0);
    const Matrix rotation{c,Complex(0,c),Complex(0,c),c};
    const Matrix rotated_q = product(3,2,2,q,rotation);
    const Matrix rotated_input = product(3,2,2,input,rotation);
    const module_rt::FrozenGapPreconditioner rotated(3,2,h,rotated_q,1.65,1e-12,1e-11);
    const Matrix expected = product(3,2,2,output,rotation);
    EXPECT_LT(distance(rotated.apply_geometry_split(rotated_input),expected),3e-13);
}

TEST(FrozenGapPreconditioner, GeometrySplitIsIdentityForACompleteOccupiedSpace)
{
    const Matrix q{1.2,Complex(0,-.1),Complex(0,.1),.8};
    const Matrix h{-.7,Complex(.1,-.2),Complex(.1,.2),.4};
    const Matrix input{Complex(.2,.1),Complex(-.4,.2),Complex(.3,-.2),Complex(.2,-.1)};
    const module_rt::FrozenGapPreconditioner inverse(2,2,h,q,4.13,1e-12,1e-11);
    EXPECT_LT(distance(inverse.apply_geometry_split(input),input),3e-13);
    EXPECT_EQ(q,Matrix({1.2,Complex(0,-.1),Complex(0,.1),.8}));
}

TEST(FrozenGapPreconditioner, InvalidInputsAndApplyFailurePreserveTheInput)
{
    const auto h = hamiltonian();
    const auto q = left();
    EXPECT_THROW(module_rt::FrozenGapPreconditioner(0,2,h,q,1,1e-12,1e-11),std::invalid_argument);
    EXPECT_THROW(module_rt::FrozenGapPreconditioner(3,4,h,q,1,1e-12,1e-11),std::invalid_argument);
    EXPECT_THROW(module_rt::FrozenGapPreconditioner(3,2,h,q,0,1e-12,1e-11),std::invalid_argument);
    EXPECT_THROW(module_rt::FrozenGapPreconditioner(3,2,h,Matrix(6),1,1e-12,1e-11),std::exception);
    auto changed = h;
    changed[1] += .1;
    EXPECT_THROW(module_rt::FrozenGapPreconditioner(3,2,changed,q,1,1e-12,1e-11),std::invalid_argument);
    const module_rt::FrozenGapPreconditioner inverse(3,2,h,q,1,1e-12,1e-11);
    EXPECT_THROW(inverse.apply(Matrix(5)),std::invalid_argument);
    EXPECT_THROW(inverse.apply_geometry_split(Matrix(5)),std::invalid_argument);
    changed = residual();
    changed[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(inverse.apply(changed),std::invalid_argument);
    EXPECT_THROW(inverse.apply_geometry_split(changed),std::invalid_argument);
    EXPECT_EQ(h,hamiltonian());
    EXPECT_EQ(q,left());
}
