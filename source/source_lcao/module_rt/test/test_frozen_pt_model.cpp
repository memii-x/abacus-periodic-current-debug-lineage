#include "../frozen_pt_model.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Matrix = module_rt::FrozenPtMatrix;
using Source = std::array<Matrix,3>;

Matrix multiply(const int rows, const int inner, const int cols, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(rows)*cols);
    for (int j = 0; j < cols; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            for (int k = 0; k < inner; ++k)
            {
                result[i+rows*j] += a[i+rows*k]*b[k+inner*j];
            }
        }
    }
    return result;
}

Matrix cross(const int n, const int m, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(m)*m);
    for (int j = 0; j < m; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            for (int k = 0; k < n; ++k)
            {
                result[i+m*j] += std::conj(a[k+n*i])*b[k+n*j];
            }
        }
    }
    return result;
}

Matrix sum(const Matrix& a, const Matrix& b, const double factor)
{
    Matrix result(a);
    for (std::size_t i = 0; i < result.size(); ++i)
    {
        result[i] += factor*b[i];
    }
    return result;
}

Matrix scaled(const Matrix& a, const double factor)
{
    Matrix result(a);
    for (Complex& value : result)
    {
        value *= factor;
    }
    return result;
}

double norm(const Matrix& a)
{
    double result = 0.0;
    for (const Complex value : a)
    {
        result = std::hypot(result,std::abs(value));
    }
    return result;
}

double error(const Matrix& a, const Matrix& b)
{
    const Matrix difference = sum(a,b,-1.0);
    return norm(difference);
}

Matrix q_fixture()
{
    return {Complex(.6,.1),Complex(.1,.2),Complex(-.2,.1),
            Complex(.2,-.1),Complex(1.1,.05),Complex(.3,.2)};
}

Matrix generator(const double shift)
{
    Matrix result(9);
    result[0] = Complex(0,.3+shift);
    result[4] = Complex(0,-.2+.4*shift);
    result[8] = Complex(0,.7-.2*shift);
    result[1] = Complex(.2+.3*shift,.11);
    result[3] = -std::conj(result[1]);
    result[2] = Complex(-.13,.08+.2*shift);
    result[6] = -std::conj(result[2]);
    result[5] = Complex(.17-.1*shift,-.09);
    result[7] = -std::conj(result[5]);
    return result;
}

Source source_fixture()
{
    return {{generator(.2),generator(-.5),generator(.8)}};
}

// Independent 2x2 adjugate projector. Neither a production factorization nor
// any production derivative recurrence enters these finite-difference values.
Matrix oracle(const Matrix& q, const Matrix& l)
{
    const Matrix gram = cross(3,2,q,q);
    const Complex determinant = gram[0]*gram[3]-gram[1]*gram[2];
    Matrix inverse{gram[3],-gram[1],-gram[2],gram[0]};
    for (Complex& value : inverse)
    {
        value /= determinant;
    }
    const Matrix action = multiply(3,3,2,l,q);
    const Matrix moment = cross(3,2,q,action);
    const Matrix coefficients = multiply(2,2,2,inverse,moment);
    const Matrix projection = multiply(3,2,2,q,coefficients);
    return sum(action,projection,-1.0);
}

Matrix clock_source(const Source& source, const double t)
{
    const Matrix first = sum(source[0],source[1],t);
    return sum(first,source[2],t*t/2.0);
}

struct Differences
{
    Matrix first;
    Matrix second;
};

Differences differences(const Matrix& q, const Matrix& direction, const Source& source, const double epsilon)
{
    const Matrix qp = sum(q,direction,epsilon);
    const Matrix qm = sum(q,direction,-epsilon);
    const Matrix lp = clock_source(source,epsilon);
    const Matrix lm = clock_source(source,-epsilon);
    const Matrix plus = oracle(qp,lp);
    const Matrix minus = oracle(qm,lm);
    const Matrix center = oracle(q,source[0]);
    const Matrix difference = sum(plus,minus,-1.0);
    const Matrix second0 = sum(plus,center,-2.0);
    const Matrix second1 = sum(second0,minus,1.0);
    Differences result;
    result.first = scaled(difference,1.0/(2.0*epsilon));
    result.second = scaled(second1,1.0/(epsilon*epsilon));
    return result;
}

Matrix extrapolate(const Matrix& coarse, const Matrix& fine)
{
    const Matrix difference = sum(fine,coarse,-.25);
    return scaled(difference,4.0/3.0);
}

Matrix defect_oracle(const Matrix& q, const Source& source)
{
    const Matrix f = oracle(q,source[0]);
    const Differences coarse = differences(q,f,source,.002);
    const Differences fine = differences(q,f,source,.001);
    const Matrix a = extrapolate(coarse.first,fine.first);
    const Matrix b = extrapolate(coarse.second,fine.second);
    const Matrix zero(9);
    const Source fixed{{source[0],zero,zero}};
    const Differences ja_coarse = differences(q,a,fixed,.002);
    const Differences ja_fine = differences(q,a,fixed,.001);
    const Matrix ja = extrapolate(ja_coarse.first,ja_fine.first);
    const Matrix combination = sum(ja,b,-.5);
    return scaled(combination,1.0/12.0);
}
}

TEST(FrozenPtModel, MultipleOccupiedNonidentityGramMatchesIndependentDifferences)
{
    const Matrix q = q_fixture();
    const Source source = source_fixture();
    const Matrix zero(9);
    const module_rt::PtAffineActionSettings affine;
    const module_rt::FrozenPtModelValue result
        = module_rt::evaluate_frozen_pt_model(3,2,q,source,zero,.2,affine,1e-10);
    const Matrix identity{1.0,0.0,0.0,1.0};
    const Matrix gram = cross(3,2,q,q);
    EXPECT_GT(error(gram,identity),.1);
    const Matrix expected_f = oracle(q,source[0]);
    const Matrix expected_defect = defect_oracle(q,source);
    EXPECT_LT(error(result.f,expected_f),3e-15);
    EXPECT_GT(norm(expected_defect),1e-3);
    EXPECT_LT(error(result.frozen_defect,expected_defect),2e-9);
    EXPECT_EQ(result.primal.order,0);
    EXPECT_EQ(result.clock.order,2);
    EXPECT_EQ(result.directional.order,1);
}

TEST(FrozenPtModel, BothExplicitClockDerivativesAffectTheDefect)
{
    const Matrix q = q_fixture();
    const Matrix zero(9);
    const Source source = source_fixture();
    const Source first_only{{source[0],source[1],zero}};
    const Source second_only{{source[0],zero,source[2]}};
    const Source fixed{{source[0],zero,zero}};
    const std::array<Source,4> variants{{source,first_only,second_only,fixed}};
    const module_rt::PtAffineActionSettings affine;
    std::array<Matrix,4> defects;
    for (std::size_t i = 0; i < variants.size(); ++i)
    {
        const module_rt::FrozenPtModelValue result
            = module_rt::evaluate_frozen_pt_model(3,2,q,variants[i],zero,.2,affine,1e-10);
        const Matrix expected = defect_oracle(q,variants[i]);
        EXPECT_LT(error(result.frozen_defect,expected),2e-9);
        defects[i] = result.frozen_defect;
    }
    EXPECT_GT(error(defects[0],defects[1]),1e-3);
    EXPECT_GT(error(defects[0],defects[2]),1e-3);
    EXPECT_GT(error(defects[0],defects[3]),1e-3);
}

TEST(FrozenPtModel, CorrectionUsesTheCandidateAndStepSquaredWithoutChangingInputs)
{
    const Matrix q = q_fixture();
    const Matrix before_q = q;
    const Source source = source_fixture();
    const Source before_source = source;
    const Matrix correction = generator(.4);
    const Matrix before_correction = correction;
    const Matrix zero(9);
    const module_rt::PtAffineActionSettings affine;
    const module_rt::FrozenPtModelValue short_step
        = module_rt::evaluate_frozen_pt_model(3,2,q,source,correction,.2,affine,1e-10);
    const module_rt::FrozenPtModelValue long_step
        = module_rt::evaluate_frozen_pt_model(3,2,q,source,correction,.4,affine,1e-10);
    const module_rt::FrozenPtModelValue uncorrected
        = module_rt::evaluate_frozen_pt_model(3,2,q,source,zero,.2,affine,1e-10);
    const Matrix correction_action = multiply(3,3,2,correction,q);
    const Matrix expected_defect = sum(short_step.frozen_defect,correction_action,1.0);
    EXPECT_LT(error(short_step.defect,expected_defect),2e-15);
    const Matrix short_increment = sum(short_step.modified,short_step.f,-1.0);
    const Matrix long_increment = sum(long_step.modified,long_step.f,-1.0);
    const Matrix scaled_increment = scaled(short_increment,4.0);
    EXPECT_LT(error(long_increment,scaled_increment),4e-16);
    const Matrix expected_model = sum(uncorrected.modified,correction_action,-.04);
    EXPECT_LT(error(short_step.modified,expected_model),3e-16);
    EXPECT_EQ(short_step.f,uncorrected.f);
    EXPECT_EQ(short_step.frozen_defect,uncorrected.frozen_defect);
    EXPECT_EQ(q,before_q);
    EXPECT_EQ(source,before_source);
    EXPECT_EQ(correction,before_correction);
}

TEST(FrozenPtModel, SkewRepresentationReproducesGeneralTangentRemainder)
{
    const Matrix q = q_fixture();
    const Matrix before_q = q;
    const Matrix original = generator(.7);
    const Matrix remainder = multiply(3,3,2,original,q);
    const Matrix before_remainder = remainder;
    const Matrix representation
        = module_rt::frozen_pt_remainder_generator(3,2,q,remainder,1e-12,1e-12);
    const Matrix reconstructed = multiply(3,3,2,representation,q);
    EXPECT_LT(error(reconstructed,remainder),3e-15);
    for (int j = 0; j < 3; ++j)
    {
        for (int i = 0; i < 3; ++i)
        {
            const Complex skew_defect = representation[i+3*j]+std::conj(representation[j+3*i]);
            EXPECT_LT(std::abs(skew_defect),2e-16);
        }
    }
    const Matrix occupied_moment = cross(3,2,q,remainder);
    EXPECT_GT(norm(occupied_moment),.1);
    EXPECT_EQ(q,before_q);
    EXPECT_EQ(remainder,before_remainder);
}

TEST(FrozenPtModel, OneOccupiedAndFullyOccupiedLimits)
{
    const module_rt::PtAffineActionSettings affine;
    const Matrix q{Complex(1.2,.1),Complex(.3,-.2)};
    const Matrix l{Complex(0,.4),Complex(.2,.1),Complex(-.2,.1),Complex(0,-.3)};
    const Matrix zero(4);
    const Source source{{l,zero,zero}};
    const Matrix remainder = multiply(2,2,1,l,q);
    const Matrix representation
        = module_rt::frozen_pt_remainder_generator(2,1,q,remainder,1e-12,1e-12);
    const Matrix reconstructed = multiply(2,2,1,representation,q);
    EXPECT_LT(error(reconstructed,remainder),3e-15);
    const Matrix full_q{Complex(1.2,.1),Complex(.3,-.2),Complex(-.1,.1),Complex(.9,.2)};
    const module_rt::FrozenPtModelValue full
        = module_rt::evaluate_frozen_pt_model(2,2,full_q,source,zero,.2,affine,1e-10);
    EXPECT_LT(norm(full.f),3e-15);
    EXPECT_LT(norm(full.frozen_defect),3e-15);
    const Matrix q_zero(2);
    const Matrix k_zero
        = module_rt::frozen_pt_remainder_generator(2,1,q,q_zero,1e-12,1e-12);
    EXPECT_DOUBLE_EQ(norm(k_zero),0.0);
}

TEST(FrozenPtModel, RejectsNontangentAndRankDeficientRemaindersWithoutRepair)
{
    const Matrix q = q_fixture();
    EXPECT_THROW(module_rt::frozen_pt_remainder_generator(3,2,q,q,1e-12,1e-12),std::invalid_argument);
    Matrix dependent(q);
    for (int i = 0; i < 3; ++i)
    {
        dependent[i+3] = dependent[i];
    }
    const Matrix zero(6);
    EXPECT_THROW(module_rt::frozen_pt_remainder_generator(3,2,dependent,zero,1e-12,1e-12),std::exception);
    Matrix invalid(zero);
    invalid[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::frozen_pt_remainder_generator(3,2,q,invalid,1e-12,1e-12),std::invalid_argument);
    EXPECT_THROW(module_rt::frozen_pt_remainder_generator(3,2,q,zero,0.0,1e-12),std::invalid_argument);
    EXPECT_THROW(module_rt::frozen_pt_remainder_generator(3,2,q,zero,1e-12,0.0),std::invalid_argument);
}

TEST(FrozenPtModel, RejectsMalformedShapesNonfiniteValuesAndNonSkewSources)
{
    const Matrix q = q_fixture();
    const Source source = source_fixture();
    const Matrix zero(9);
    const module_rt::PtAffineActionSettings affine;
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(0,2,q,source,zero,.2,affine,1e-10),std::invalid_argument);
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(2,3,q,source,zero,.2,affine,1e-10),std::invalid_argument);
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,source,zero,0.0,affine,1e-10),std::invalid_argument);
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,source,zero,.2,affine,0.0),std::invalid_argument);
    const double infinity = std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,source,zero,infinity,affine,1e-10),std::invalid_argument);
    Matrix bad_q(q);
    bad_q.pop_back();
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,bad_q,source,zero,.2,affine,1e-10),std::invalid_argument);
    Source bad_source(source);
    bad_source[1][0] += .1;
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,bad_source,zero,.2,affine,1e-10),std::invalid_argument);
    bad_source = source;
    bad_source[2][0] = infinity;
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,bad_source,zero,.2,affine,1e-10),std::invalid_argument);
    Matrix bad_correction(zero);
    bad_correction[0] = .1;
    EXPECT_THROW(module_rt::evaluate_frozen_pt_model(3,2,q,source,bad_correction,.2,affine,1e-10),std::invalid_argument);
}
