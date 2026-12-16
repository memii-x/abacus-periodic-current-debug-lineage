#ifndef MODULE_RT_RT_SERIAL_H
#define MODULE_RT_RT_SERIAL_H
#include "source_base/module_external/lapack_connector.h"

#include <complex>
#include <vector>
#include <algorithm>

// LAPACK's pivot array is a different width from the host's public int interface.
// zgetrf, zheev, zgemm and zherk already use the ABACUS connectors.
#ifdef MKL_ILP64
#include <mkl_types.h>
static_assert(sizeof(MKL_INT) == 8, "RT requires the ILP64 library");

namespace rt_lapack
{
using C = std::complex<double>;
extern "C"
{
void mkl_solve(const char*, const MKL_INT*, const MKL_INT*, const C*, const MKL_INT*,
               const MKL_INT*, C*, const MKL_INT*, MKL_INT*) __asm__("zgetrs_");
void mkl_svd(const char*, const char*, const MKL_INT*, const MKL_INT*, C*, const MKL_INT*,
             double*, C*, const MKL_INT*, C*, const MKL_INT*, C*, const MKL_INT*,
             double*, MKL_INT*) __asm__("zgesvd_");
}

inline void getrs(const char* trans, const int* n, const int* nrhs, const C* a,
                  const int* lda, const int* pivot, C* b, const int* ldb, int* info)
{
    const MKL_INT size = *n, rhs = *nrhs, da = *lda, db = *ldb;
    MKL_INT status = 0;
    std::vector<MKL_INT> p(pivot, pivot + std::max(0, *n));
    mkl_solve(trans, &size, &rhs, a, &da, p.data(), b, &db, &status);
    *info = static_cast<int>(status);
}

// RT only calls gesv on valid square systems and fully materialized RHS blocks.
inline void gesv(const int* n, const int* nrhs, C* a, const int* lda, int* pivot,
                 C* b, const int* ldb, int* info)
{
    zgetrf_(n, n, a, lda, pivot, info);
    if (*info == 0)
    {
        getrs("N", n, nrhs, a, lda, pivot, b, ldb, info);
    }
}

inline void gesvd(const char* jobu, const char* jobvt, const int* m, const int* n, C* a, const int* lda,
                  double* s, C* u, const int* ldu, C* vt, const int* ldvt, C* work,
                  const int* lwork, double* rwork, int* info)
{
    const MKL_INT rows = *m, cols = *n, da = *lda, du = *ldu, dv = *ldvt, w = *lwork;
    MKL_INT status = 0;
    mkl_svd(jobu, jobvt, &rows, &cols, a, &da, s, u, &du, vt, &dv, work, &w, rwork, &status);
    *info = static_cast<int>(status);
}
} // namespace rt_lapack
#else
extern "C"
{
void zgetrs_(const char*, const int*, const int*, const std::complex<double>*, const int*,
             const int*, std::complex<double>*, const int*, int*);
void zgesv_(const int*, const int*, std::complex<double>*, const int*, int*,
            std::complex<double>*, const int*, int*);
void zgesvd_(const char*,const char*,const int*,const int*,std::complex<double>*,const int*,double*,
             std::complex<double>*,const int*,std::complex<double>*,const int*,std::complex<double>*,
             const int*,double*,int*);
}
namespace rt_lapack
{
constexpr auto getrs = zgetrs_;
constexpr auto gesv = zgesv_;
constexpr auto gesvd = zgesvd_;
}
#endif
#endif
