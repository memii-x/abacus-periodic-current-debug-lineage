#include "frozen_gap_preconditioner.h"
#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void require(const bool valid, const char* message)
{
    if (!valid) { throw std::invalid_argument(message); }
}
void validate(const Matrix& matrix, const std::size_t count)
{
    require(matrix.size() == count,"Frozen-gap matrix shape mismatch");
    for (const Complex value : matrix)
    {
        require(std::isfinite(value.real()) && std::isfinite(value.imag()),
            "Nonfinite frozen-gap matrix");
    }
}
Matrix product(const int rows, const int columns, const int inner,
    const Matrix& left, const Matrix& right)
{
    Matrix out(static_cast<std::size_t>(rows)*columns);
    BlasConnector::gemm_cm('N','N',rows,columns,inner,Complex(1,0),left.data(),rows,
        right.data(),inner,Complex(0,0),out.data(),rows);
    validate(out,out.size());
    return out;
}
Matrix cross(const int rows, const int left_columns, const int right_columns,
    const Matrix& left, const Matrix& right)
{
    Matrix out(static_cast<std::size_t>(left_columns)*right_columns);
    BlasConnector::gemm_cm('C','N',left_columns,right_columns,rows,Complex(1,0),
        left.data(),rows,right.data(),rows,Complex(0,0),out.data(),left_columns);
    validate(out,out.size());
    return out;
}
double norm(const Matrix& values)
{
    double value = 0.0;
    for (const Complex item : values) { value = std::hypot(value,std::abs(item)); }
    return value;
}
std::vector<double> eigensystem(const int n, const Matrix& input, Matrix& vectors,
    const double tolerance)
{
    double antihermitian = 0.0;
    for (int col = 0; col < n; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            antihermitian = std::hypot(antihermitian,
                std::abs(input[row+n*col]-std::conj(input[col+n*row])));
        }
    }
    require(antihermitian/std::max(1.0,norm(input)) <= tolerance,
        "Non-Hermitian frozen-gap Hamiltonian");
    vectors = input;
    std::vector<double> values(n);
    const int work_size = std::max(1,2*n-1);
    Matrix work(work_size);
    std::vector<double> real_work(std::max(1,3*n-2));
    const char job = 'V';
    const char triangle = 'U';
    int info = 0;
    zheev_(&job,&triangle,&n,vectors.data(),&n,values.data(),work.data(),&work_size,
        real_work.data(),&info);
    require(info == 0,"Frozen-gap eigensolve failed");
    validate(vectors,input.size());
    Matrix residual = product(n,n,n,input,vectors);
    for (int col = 0; col < n; ++col)
    {
        require(std::isfinite(values[col]),"Nonfinite frozen-gap eigenvalue");
        for (int row = 0; row < n; ++row) { residual[row+n*col] -= vectors[row+n*col]*values[col]; }
    }
    require(norm(residual)/std::max(1.0,norm(input)) <= tolerance,
        "Frozen-gap eigensolve residual failed");
    Matrix gram = cross(n,n,n,vectors,vectors);
    for (int i = 0; i < n; ++i) { gram[i+n*i] -= 1.0; }
    require(norm(gram)/std::max(1.0,std::sqrt(static_cast<double>(n))) <= tolerance,
        "Frozen-gap eigenvectors not orthonormal");
    return values;
}
}

FrozenGapPreconditioner::FrozenGapPreconditioner(const int n, const int m,
    const Matrix& hamiltonian, const Matrix& left, const double h,
    const double gram_floor, const double tolerance)
    : basis_size_(n), occupied_count_(m)
{
    const int maximum = std::numeric_limits<int>::max();
    require(n > 0 && n <= maximum/3 && n <= maximum/n && m > 0 && m <= n
        && std::isfinite(h) && h > 0 && std::isfinite(gram_floor) && gram_floor > 0
        && std::isfinite(tolerance) && tolerance > 0 && tolerance < 1,
        "Invalid frozen-gap dimensions/settings");
    validate(hamiltonian,static_cast<std::size_t>(n)*n);
    validate(left,static_cast<std::size_t>(n)*m);
    const Matrix gram = cross(n,m,m,left,left);
    gram_inverse_root_ = occupied_metric_transform(m,gram,{},gram_floor,true,nullptr);
    gram_root_ = product(m,m,m,gram,gram_inverse_root_);
    const Matrix z = product(n,m,m,left,gram_inverse_root_);
    orthonormal_left_ = z;
    const Matrix hz = product(n,m,n,hamiltonian,z);
    const Matrix occupied = cross(n,m,m,z,hz);
    const auto energies = eigensystem(n,hamiltonian,full_vectors_,tolerance);
    const auto occupied_energies = eigensystem(m,occupied,occupied_vectors_,tolerance);
    inverse_denominator_.resize(static_cast<std::size_t>(n)*m);
    gap_phase_.resize(inverse_denominator_.size());
    for (int col = 0; col < m; ++col)
    {
        for (int row = 0; row < n; ++row)
        {
            const double phase = 0.5*h*(energies[row]-occupied_energies[col]);
            gap_phase_[row+n*col] = phase;
            const double corrected_phase = phase*(1.0+phase*phase/3.0);
            require(std::isfinite(corrected_phase),"Frozen-gap phase overflow");
            inverse_denominator_[row+n*col] = Complex(1,0)/Complex(1,corrected_phase);
            maximum_phase_ = std::max(maximum_phase_,std::abs(corrected_phase));
        }
    }
    validate(inverse_denominator_,static_cast<std::size_t>(n)*m);
}

Matrix FrozenGapPreconditioner::apply(const Matrix& residual) const
{
    const int n = basis_size_;
    const int m = occupied_count_;
    validate(residual,static_cast<std::size_t>(n)*m);
    const Matrix white = product(n,m,m,residual,gram_inverse_root_);
    const Matrix output = apply_whitened(white,false);
    return product(n,m,m,output,gram_root_);
}

Matrix FrozenGapPreconditioner::apply_whitened(const Matrix& white, const bool primal) const
{
    const int n = basis_size_;
    const int m = occupied_count_;
    const Matrix full_basis = cross(n,n,m,full_vectors_,white);
    Matrix spectral = product(n,m,m,full_basis,occupied_vectors_);
    if (primal)
    {
        for (std::size_t i = 0; i < spectral.size(); ++i) { spectral[i] /= Complex(1,gap_phase_[i]); }
    }
    else
    {
        for (std::size_t i = 0; i < spectral.size(); ++i) { spectral[i] *= inverse_denominator_[i]; }
    }
    const Matrix left_basis = product(n,m,n,full_vectors_,spectral);
    Matrix occupied_basis(static_cast<std::size_t>(n)*m);
    BlasConnector::gemm_cm('N','C',n,m,m,Complex(1,0),left_basis.data(),n,
        occupied_vectors_.data(),m,Complex(0,0),occupied_basis.data(),n);
    validate(occupied_basis,occupied_basis.size());
    return occupied_basis;
}

Matrix FrozenGapPreconditioner::apply_geometry_split(const Matrix& residual) const
{
    return apply_split(residual,false);
}

Matrix FrozenGapPreconditioner::apply_primal_geometry_split(const Matrix& residual) const
{
    return apply_split(residual,true);
}

Matrix FrozenGapPreconditioner::apply_split(const Matrix& residual, const bool primal) const
{
    const int n = basis_size_;
    const int m = occupied_count_;
    validate(residual,static_cast<std::size_t>(n)*m);
    const Matrix white = product(n,m,m,residual,gram_inverse_root_);
    const Matrix coefficients = cross(n,m,m,orthonormal_left_,white);
    const Matrix parallel = product(n,m,m,orthonormal_left_,coefficients);
    Matrix transverse = white;
    for (std::size_t i = 0; i < transverse.size(); ++i) { transverse[i] -= parallel[i]; }
    Matrix output = apply_whitened(transverse,primal);
    const Matrix leakage_coefficients = cross(n,m,m,orthonormal_left_,output);
    const Matrix leakage = product(n,m,m,orthonormal_left_,leakage_coefficients);
    for (std::size_t i = 0; i < output.size(); ++i) { output[i] += parallel[i]-leakage[i]; }
    return product(n,m,m,output,gram_root_);
}
}
