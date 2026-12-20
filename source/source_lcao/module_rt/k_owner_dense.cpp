#include "rt_serial.h"
#include "k_owner_dense.h"

#include "occupied_lowdin.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>



namespace module_rt
{
DenseKWorkspace::DenseKWorkspace(int basis, int occupied) : n(basis), bands(occupied)
{
    if (n <= 0 || bands <= 0 || bands > n)
    {
        throw std::invalid_argument("Invalid dense k dimensions");
    }
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t block = static_cast<std::size_t>(n) * bands;
    input.resize(6 * square + block);
    result.resize(block);
    rhs.resize(block);
    tmp.resize(block);
    gram.resize(static_cast<std::size_t>(bands) * bands);
    pivots.resize(n);
}

void DenseKWorkspace::propagate(double dt_au, double* energy_ry)
{
    propagate_bound(dt_au, energy_ry, nullptr);
}

namespace
{
using Scalar = std::complex<double>;
using Values = DenseInterval::Values;

// For equal occupations only. Retain the raw Gram matrix for fallback.
// Eigenvalues of Herm(Gram) lie in [1-r, 1+r] with r <= ||Gram-I||_F.
// At r <= 5e-4, the tail after E^4 is below 7.70e-18 in spectral norm.
bool inverse_root_series(int n, const Scalar* gram, Scalar* e, Scalar* square, Scalar* transform,
                         Scalar* factor, double& defect_squared)
{
    defect_squared = 0.0;
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            const int p = i + j * n;
            const int q = j + i * n;
            const double diagonal = i == j ? 1.0 : 0.0;
            const Scalar x = gram[p] - diagonal;
            const Scalar y = gram[q] - diagonal;
            defect_squared += std::norm(x);
            if (i != j)
            {
                defect_squared += std::norm(y);
            }
            e[p] = 0.5 * (x + std::conj(y));
            e[q] = std::conj(e[p]);
        }
    }
    if (!(defect_squared <= 2.5e-7))
    {
        return false;
    }
    const Scalar one(1.0);
    const Scalar zero(0.0);
    BlasConnector::gemm_cm('N', 'N', n, n, n, one, e, n, e, n, zero, square, n);
    // Group the cubic and quartic terms so the whole polynomial uses two GEMMs.
    for (int i = 0; i < n * n; ++i)
    {
        transform[i] = 0.375 * square[i] - 0.5 * e[i];
        factor[i] = 0.2734375 * square[i] - 0.3125 * e[i];
    }
    for (int i = 0; i < n; ++i)
    {
        transform[i * (n + 1)] += one;
    }
    BlasConnector::gemm_cm('N', 'N', n, n, n, one, square, n, factor, n, one, transform, n);
    return true;
}

void store_metric(const Scalar* a, int n, Values& metric)
{
    const int m = n / 2;
    if (2 * m != n)
    {
        metric.assign(a, a + std::size_t(n) * n);
        return;
    }
    metric.resize(std::size_t(m) * m);
    for (int j = 0; j < m; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            const Scalar* p = a + 2 * (j * n + i);
            if (p[1] != Scalar{} || p[n] != Scalar{} || p[0] != p[n + 1])
            {
                metric.assign(a, a + std::size_t(n) * n);
                return;
            }
            metric[j * m + i] = p[0];
        }
    }
}

const Scalar* expand_metric(const Values& metric, int n, Scalar* destination)
{
    const std::size_t square = std::size_t(n) * n;
    if (metric.size() == square)
    {
        return metric.data();
    }
    if (n % 2 || metric.size() != square / 4)
    {
        throw std::invalid_argument("Invalid interval overlap size");
    }
    const int m = n / 2;
    for (int j = 0; j < m; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            Scalar* p = destination + 2 * (j * n + i);
            p[0] = p[n + 1] = metric[j * m + i];
            p[1] = p[n] = Scalar{};
        }
    }
    return destination;
}
} // namespace

void DenseKWorkspace::prepare_interval(const Scalar* left, bool fixed_right, DenseInterval& op) const
{
    const std::size_t square = std::size_t(n) * n;
    const Scalar* stage_s = input.data() + square;
    const Scalar* end_s = input.data() + 3 * square;
    const Scalar* left_h = input.data() + 4 * square;
    const Scalar* left_s = input.data() + 5 * square;
    op.h_left.assign(left_h, left_h + square);
    Values mid(square);
    for (std::size_t j = 0; j < square; ++j)
    {
        mid[j] = 0.5 * (left_s[j] + stage_s[j]);
    }
    store_metric(mid.data(), n, op.midpoint);
    store_metric(end_s, n, op.arrival);
    op.right.clear();
    if (fixed_right)
    {
        // A+B=2*S_mid. Store the shared right side, never the LU factors.
        op.right.resize(std::size_t(n) * bands);
        BlasConnector::gemm_cm('N', 'N', n, bands, n, Scalar(2), mid.data(), n, left, n, Scalar{}, op.right.data(), n);
    }
}

void DenseKWorkspace::propagate_interval(double dt_au, double* energy_ry, const Scalar* left,
                                         const DenseInterval& op)
{
    const std::size_t square = std::size_t(n) * n;
    const TrialHamiltonian h{input.data(), input.data() + 2 * square};
    propagate_interval(dt_au, energy_ry, left, op, h, nullptr);
}

void DenseKWorkspace::propagate_interval(double dt_au, double* energy_ry, const Scalar* left,
                                         const DenseInterval& op, const TrialHamiltonian& h,
                                         MetricResult* series)
{
    const std::size_t square = std::size_t(n) * n;
    if (op.h_left.size() != square || (!op.right.empty() && op.right.size() != rhs.size()))
    {
        throw std::invalid_argument("Invalid interval operator size");
    }
    // Both metrics have already passed an exact spin block test. Keep their
    // scalar layout through CN assembly and the subsequent occupied Gram product.
    if (series && n%2==0 && op.midpoint.size()==square/4 && op.arrival.size()==square/4 && op.right.empty()){
        const int m=n/2;
        auto* a=h.stage;
        auto* b=input.data()+square;
        const Scalar alpha(0.0,.125*dt_au);
        for(int j=0;j<m;++j)for(int i=0;i<m;++i){
            const int p=2*j*n+2*i;
            const Scalar s=op.midpoint[j*m+i];
            const Scalar v0=alpha*(op.h_left[p]+a[p]);
            const Scalar v1=alpha*(op.h_left[p+1]+a[p+1]);
            const Scalar v2=alpha*(op.h_left[p+n]+a[p+n]);
            const Scalar v3=alpha*(op.h_left[p+n+1]+a[p+n+1]);
            a[p]=s+v0;a[p+1]=v1;a[p+n]=v2;a[p+n+1]=s+v3;
            b[p]=s-v0;b[p+1]=-v1;b[p+n]=-v2;b[p+n+1]=s-v3;
        }
        const Scalar one(1.),zero(0.);
        BlasConnector::gemm_cm('N','N',n,bands,n,one,b,n,left,n,zero,rhs.data(),n);
        int info=0;
        rt_lapack::gesv(&n,&bands,a,&n,pivots.data(),rhs.data(),&n,&info);
        if(info!=0)throw std::runtime_error("CN solve failed");
        // Permute both factors by the same spin split. The two adjoining
        // columns of height m become one column of height n in the Gram sum.
        for(int j=0;j<bands;++j)for(int i=0;i<m;++i){
            result[j*n+i]=rhs[j*n+2*i];result[j*n+i+m]=rhs[j*n+2*i+1];
        }
        BlasConnector::gemm_cm('N','N',m,2*bands,m,one,op.arrival.data(),m,result.data(),m,zero,tmp.data(),m);
        BlasConnector::gemm_cm('C','N',bands,bands,n,one,result.data(),n,tmp.data(),n,zero,gram.data(),bands);
        series->used=inverse_root_series(bands,gram.data(),tmp.data(),a,b,result.data(),series->defect_squared);
        const Scalar* transform=b;
        Values spectral;
        if(!series->used){
            spectral=occupied_metric_transform(bands,gram,std::vector<double>{},1.e-12,true,nullptr);
            transform=spectral.data();
        }
        BlasConnector::gemm_cm('N','N',n,bands,bands,one,rhs.data(),n,transform,bands,zero,result.data(),n);
        if(!energy_ry)return;
        BlasConnector::gemm_cm('N','N',n,bands,n,one,h.arrival,n,result.data(),n,zero,tmp.data(),n);
        for(int j=0;j<bands;++j){
            double e=0.;
            for(int i=0;i<n;i++){
                const int p=j*n+i;
                e+=std::real(std::conj(result[p])*tmp[p]);
            }
            energy_ry[j]=e;
        }
        return;
    }

    const Scalar* mid = expand_metric(op.midpoint, n, input.data() + square);
    const Scalar* arrival = expand_metric(op.arrival, n, input.data() + 3 * square);
    const auto* right = op.right.empty() ? nullptr : op.right.data();
    advance(dt_au, energy_ry, left, op.h_left.data(), mid, arrival, right, h, series, nullptr);
}

void DenseKWorkspace::propagate_bound(double dt_au, double* energy_ry, const Scalar* fixed)
{
    const std::size_t square = std::size_t(n) * n;
    const Scalar* end_s = fixed ? fixed + square : input.data() + 3 * square;
    const Scalar* left_c = fixed ? fixed + 3 * square : input.data() + 6 * square;
    const TrialHamiltonian h{input.data(), input.data() + 2 * square};
    advance(dt_au, energy_ry, left_c, end_s + square, fixed, end_s, nullptr, h, nullptr, nullptr);
}

void DenseKWorkspace::propagate_weighted(double dt_au, double* energy_ry, const Scalar* left,
                                          const std::vector<double>& weights, const DenseInterval* fixed)
{
    if (weights.empty() || weights.size() > static_cast<std::size_t>(bands))
    {
        throw std::invalid_argument("Weighted dense k column count");
    }
    const std::size_t square = std::size_t(n) * n;
    const Scalar* left_h = input.data() + 4 * square;
    const Scalar* end_s = input.data() + 3 * square;
    const Scalar* mid = nullptr;
    if (fixed)
    {
        if (fixed->h_left.size() != square || !fixed->right.empty())
        {
            throw std::invalid_argument("Invalid variable-width interval");
        }
        left_h = fixed->h_left.data();
        mid = expand_metric(fixed->midpoint, n, input.data() + square);
        end_s = expand_metric(fixed->arrival, n, input.data() + 3 * square);
    }
    const TrialHamiltonian h{input.data(), input.data() + 2 * square};
    advance(dt_au, energy_ry, left, left_h, mid, end_s, nullptr, h, nullptr, &weights);
}

void DenseKWorkspace::advance(double dt_au, double* energy_ry, const Scalar* left_c, const Scalar* left_h,
                              const Scalar* midpoint, const Scalar* end_s, const Scalar* right,
                              const TrialHamiltonian& trial, MetricResult* series,
                              const std::vector<double>* weights)
{

    const int width = weights ? static_cast<int>(weights->size()) : bands;
    // Keep the maximum-width workspace valid when the next tile is wider.
    Values small_gram;
    if (width != bands) { small_gram.resize(std::size_t(width) * width); }
    auto& metric = width == bands ? gram : small_gram;
    const std::size_t square = std::size_t(n) * n;
    Scalar* a = trial.stage;
    Scalar* b = input.data() + square;
    const Scalar* end_h = trial.arrival;
    const Scalar* left_s = input.data() + 5 * square;
    // The Ry Hamiltonian contributes dt_au/4 times its midpoint average.
    // Both left operators already use this interval's propagation phase.
    const Scalar alpha(0.0, 0.125 * dt_au);
    for (std::size_t j = 0; j < square; ++j)
    {
        const Scalar h = alpha * (left_h[j] + a[j]);
        const Scalar s = midpoint ? midpoint[j] : 0.5 * (left_s[j] + b[j]);
        a[j] = s + h;
        if (!right)
        {
            b[j] = s - h;
        }
    }

    const Scalar one(1.0, 0.0);
    const Scalar zero(0.0, 0.0);
    if (right)
    {
        std::copy_n(right, rhs.size(), rhs.data());
    }
    else
    {
        BlasConnector::gemm_cm('N', 'N', n, width, n, one, b, n, left_c, n, zero, rhs.data(), n);
    }
    int info = 0;
    rt_lapack::gesv(&n, &width, a, &n, pivots.data(), rhs.data(), &n, &info);
    if (info != 0)
    {
        const std::string message = "Dense k CN ZGESV info=" + std::to_string(info);
        throw std::runtime_error(message);
    }

    if (right)
    {
        // Recover X from A(X+C_left)=2*S_mid*C_left before orthonormalizing.
        for (std::size_t i = 0; i < rhs.size(); ++i)
        {
            rhs[i] -= left_c[i];
        }
    }
    BlasConnector::gemm_cm('N', 'N', n, width, n, one, end_s, n, rhs.data(), n, zero, tmp.data(), n);
    BlasConnector::gemm_cm('C', 'N', width, width, n, one, rhs.data(), n, tmp.data(), n, zero, metric.data(), width);
    // The CN factorization and right operator are dead. Use their slots for
    // E^2 and the transform. The result columns are scratch until the last GEMM.
    if (series)
    {
        series->used = inverse_root_series(width, metric.data(), tmp.data(), a, b, result.data(),
                                           series->defect_squared);
    }
    const Scalar* transform = b;
    Values spectral;
    if (!series || !series->used)
    {
        const std::vector<double> equal_weights;
        const auto& occupations = weights ? *weights : equal_weights;
        spectral = occupied_metric_transform(width, metric, occupations, 1.0e-12, true, nullptr);
        transform = spectral.data();
    }
    BlasConnector::gemm_cm('N', 'N', n, width, width, one, rhs.data(), n, transform, width,
                           zero, result.data(), n);

    if(!energy_ry)return;
    // The caller excludes Eij output. Only its real diagonal is consumed.
    BlasConnector::gemm_cm('N', 'N', n, width, n, one, end_h, n, result.data(), n, zero, tmp.data(), n);
    for (int j = 0; j < width; ++j)
    {
        double e = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const std::size_t p = static_cast<std::size_t>(j) * n + i;
            e += (std::conj(result[p]) * tmp[p]).real();
        }
        energy_ry[j] = e;
    }

}
}
