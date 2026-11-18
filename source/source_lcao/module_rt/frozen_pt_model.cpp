#include "frozen_pt_model.h"
#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = FrozenPtMatrix;

void require(const bool valid, const char* message)
{
    if (!valid) { throw std::invalid_argument(message); }
}

void dimensions(const int n, const int m)
{
    const int maximum = std::numeric_limits<int>::max();
    const bool valid = n > 0 && m > 0 && m <= n && n <= maximum / n;
    require(valid,"Invalid frozen PT dimensions");
}

double norm(const Matrix& values)
{
    double result = 0.0;
    for (const Complex value : values)
    {
        const bool finite = std::isfinite(value.real()) && std::isfinite(value.imag());
        require(finite,"Nonfinite frozen PT matrix");
        result = std::hypot(result,std::abs(value));
    }
    require(std::isfinite(result),"Frozen PT matrix norm overflow");
    return result;
}

void shape(const Matrix& values, const int rows, const int cols)
{
    require(values.size() == static_cast<std::size_t>(rows)*cols,"Frozen PT matrix shape mismatch");
    norm(values);
}

Matrix adjoint(const int rows, const int cols, const Matrix& input)
{
    Matrix result(input.size());
    for (int col = 0; col < cols; ++col)
    {
        for (int row = 0; row < rows; ++row)
        {
            result[col+static_cast<std::size_t>(cols)*row]
                = std::conj(input[row+static_cast<std::size_t>(rows)*col]);
        }
    }
    return result;
}

Matrix product(const int rows, const int inner, const int cols, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(rows)*cols);
    const Complex one(1.0,0.0);
    const Complex zero(0.0,0.0);
    BlasConnector::gemm_cm('N','N',rows,cols,inner,one,a.data(),rows,b.data(),inner,
                           zero,result.data(),rows);
    norm(result);
    return result;
}

void add(Matrix& target, const Matrix& value, const double factor)
{
    require(target.size() == value.size(),"Frozen PT sum shape mismatch");
    for (std::size_t i = 0; i < target.size(); ++i) { target[i] += factor*value[i]; }
}

void skew(const int n, const Matrix& value, const double tolerance)
{
    const Matrix conjugate = adjoint(n,n,value);
    Matrix defect(value);
    add(defect,conjugate,1.0);
    const double scale = std::max(1.0,norm(value));
    const double residual = norm(defect)/scale;
    require(residual <= tolerance,"Frozen PT generator is not anti-Hermitian");
}
}

FrozenPtModelValue evaluate_frozen_pt_model(
    const int n, const int m, const Matrix& q, const std::array<Matrix,3>& source,
    const Matrix& correction, const double h, const PtAffineActionSettings& affine,
    const double generator_tolerance)
{
    dimensions(n,m);
    const bool valid = std::isfinite(h) && h > 0.0 && std::isfinite(h*h)
        && std::isfinite(generator_tolerance) && generator_tolerance > 0.0;
    require(valid,"Invalid frozen PT step or generator tolerance");
    shape(q,n,m);
    for (const Matrix& value : source)
    {
        shape(value,n,n);
        skew(n,value,generator_tolerance);
    }
    shape(correction,n,n);
    skew(n,correction,generator_tolerance);

    FrozenPtModelValue result;
    const Matrix action0 = product(n,n,m,source[0],q);
    const PtAffineActionJet primal = pt_affine_rhs(n,m,q,action0,affine);
    result.f = primal.value;
    result.primal = primal.report;
    Matrix action1 = product(n,n,m,source[0],result.f);
    const Matrix explicit_first = product(n,n,m,source[1],q);
    add(action1,explicit_first,1.0);
    Matrix action2 = product(n,n,m,source[2],q);
    const Matrix first_velocity = product(n,n,m,source[1],result.f);
    add(action2,first_velocity,2.0);
    const PtAffineActionJet clock = pt_affine_second(n,m,q,result.f,action0,action1,action2,affine);
    const Matrix ja_action = product(n,n,m,source[0],clock.first);
    const PtAffineActionJet ja = pt_affine_first(n,m,q,clock.first,action0,ja_action,affine);
    result.clock = clock.report;
    result.directional = ja.report;
    result.frozen_defect = ja.first;
    for (std::size_t i = 0; i < result.frozen_defect.size(); ++i)
    {
        result.frozen_defect[i] = ja.first[i]/12.0-clock.second[i]/24.0;
    }
    const Matrix remainder = product(n,n,m,correction,q);
    result.defect = result.frozen_defect;
    add(result.defect,remainder,1.0);
    result.modified = result.f;
    add(result.modified,result.defect,-h*h);
    norm(result.frozen_defect);
    norm(result.defect);
    norm(result.modified);
    return result;
}

Matrix frozen_pt_remainder_generator(
    const int n, const int m, const Matrix& q, const Matrix& remainder,
    const double eigenvalue_floor, const double tangent_tolerance)
{
    dimensions(n,m);
    const bool valid = std::isfinite(eigenvalue_floor) && eigenvalue_floor > 0.0
        && std::isfinite(tangent_tolerance) && tangent_tolerance > 0.0;
    require(valid,"Invalid frozen PT remainder tolerance");
    shape(q,n,m);
    shape(remainder,n,m);
    const Matrix qh = adjoint(n,m,q);
    const Matrix moment = product(m,n,m,qh,remainder);
    const Matrix moment_h = adjoint(m,m,moment);
    Matrix tangent(moment);
    add(tangent,moment_h,1.0);
    const double scale = std::max(1.0,norm(q)*norm(remainder));
    const double tangent_residual = norm(tangent)/scale;
    require(std::isfinite(scale) && tangent_residual <= tangent_tolerance,
            "Frozen PT remainder is not Gram-tangent");
    const Matrix gram = product(m,n,m,qh,q);
    const std::vector<double> equal_weights;
    const Matrix inverse_root = occupied_metric_transform(m,gram,equal_weights,eigenvalue_floor,true,nullptr);
    const Matrix z = product(n,m,m,q,inverse_root);
    const Matrix e = product(n,m,m,remainder,inverse_root);
    const Matrix zh = adjoint(n,m,z);
    const Matrix b = product(m,n,m,zh,e);
    const Matrix zb = product(n,m,m,z,b);
    Matrix y(e);
    add(y,zb,-0.5);
    const Matrix yh = adjoint(n,m,y);
    Matrix result = product(n,m,n,y,zh);
    const Matrix zy = product(n,m,n,z,yh);
    add(result,zy,-1.0);
    skew(n,result,tangent_tolerance);
    const Matrix reconstructed = product(n,n,m,result,q);
    Matrix residual(reconstructed);
    add(residual,remainder,-1.0);
    const double action_scale = std::max(1.0,norm(remainder));
    require(norm(residual)/action_scale <= tangent_tolerance,
            "Frozen PT remainder generator does not reproduce its action");
    return result;
}

PtSingleStageCorrection prepare_pt_single_stage_correction(
    const int n, const int m, const Matrix& midpoint, const Matrix& generator, const Matrix& full_defect,
    const double h, const PtAffineActionSettings& affine, const double generator_tolerance,
    const double gram_floor, const double tangent_tolerance)
{
    PtSingleStageCorrection result;
    const Matrix zero(generator.size(), Complex(0,0));
    result.static_source = {{generator, zero, zero}};
    const auto intrinsic = evaluate_frozen_pt_model(n, m, midpoint, result.static_source, zero,
                                                   h, affine, generator_tolerance);
    Matrix remainder = full_defect;
    add(remainder, intrinsic.frozen_defect, -1.0);
    result.remainder_generator = frozen_pt_remainder_generator(n, m, midpoint, remainder,
                                                              gram_floor, tangent_tolerance);
    return result;
}

Matrix pt_single_stage_velocity(
    const int n, const int m, const Matrix& midpoint, const Matrix& primal,
    const PtSingleStageCorrection& correction, const double h, const PtAffineActionSettings& affine,
    const double generator_tolerance)
{
    const auto local = evaluate_frozen_pt_model(n, m, midpoint, correction.static_source,
                                               correction.remainder_generator, h, affine, generator_tolerance);
    Matrix velocity = primal;
    add(velocity, local.defect, -h*h);
    return velocity;
}
}
