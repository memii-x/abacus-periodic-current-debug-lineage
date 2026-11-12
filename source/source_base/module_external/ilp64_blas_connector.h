#ifndef ABACUS_ILP64_BLAS_CONNECTOR_H
#define ABACUS_ILP64_BLAS_CONNECTOR_H

#include <complex>

extern "C"
{
    void abacus_ilp64_sscal_(const int* N, const float* alpha, float* X, const int* incX);
    void abacus_ilp64_dscal_(const int* N, const double* alpha, double* X, const int* incX);
    void abacus_ilp64_cscal_(const int* N, const std::complex<float>* alpha, std::complex<float>* X, const int* incX);
    void abacus_ilp64_zscal_(const int* N, const std::complex<double>* alpha, std::complex<double>* X, const int* incX);
    void abacus_ilp64_saxpy_(const int* N,
                             const float* alpha,
                             const float* X,
                             const int* incX,
                             float* Y,
                             const int* incY);
    void abacus_ilp64_daxpy_(const int* N,
                             const double* alpha,
                             const double* X,
                             const int* incX,
                             double* Y,
                             const int* incY);
    void abacus_ilp64_caxpy_(const int* N,
                             const std::complex<float>* alpha,
                             const std::complex<float>* X,
                             const int* incX,
                             std::complex<float>* Y,
                             const int* incY);
    void abacus_ilp64_zaxpy_(const int* N,
                             const std::complex<double>* alpha,
                             const std::complex<double>* X,
                             const int* incX,
                             std::complex<double>* Y,
                             const int* incY);
    void abacus_ilp64_scopy_(const int* n, const float* a, const int* incx, float* b, const int* incy);
    void abacus_ilp64_dcopy_(const int* n, const double* a, const int* incx, double* b, const int* incy);
    void abacus_ilp64_ccopy_(const int* n,
                             const std::complex<float>* a,
                             const int* incx,
                             std::complex<float>* b,
                             const int* incy);
    void abacus_ilp64_zcopy_(const int* n,
                             const std::complex<double>* a,
                             const int* incx,
                             std::complex<double>* b,
                             const int* incy);
    float abacus_ilp64_sdot_(const int* N, const float* X, const int* incX, const float* Y, const int* incY);
    double abacus_ilp64_ddot_(const int* N, const double* X, const int* incX, const double* Y, const int* incY);
    float abacus_ilp64_snrm2_(const int* n, const float* X, const int* incX);
    double abacus_ilp64_dnrm2_(const int* n, const double* X, const int* incX);
    float abacus_ilp64_scnrm2_(const int* n, const std::complex<float>* X, const int* incX);
    double abacus_ilp64_dznrm2_(const int* n, const std::complex<double>* X, const int* incX);
    void abacus_ilp64_sgemv_(const char* transa,
                             const int* m,
                             const int* n,
                             const float* alpha,
                             const float* a,
                             const int* lda,
                             const float* x,
                             const int* incx,
                             const float* beta,
                             float* y,
                             const int* incy);
    void abacus_ilp64_dgemv_(const char* transa,
                             const int* m,
                             const int* n,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             const double* x,
                             const int* incx,
                             const double* beta,
                             double* y,
                             const int* incy);
    void abacus_ilp64_cgemv_(const char* trans,
                             const int* m,
                             const int* n,
                             const std::complex<float>* alpha,
                             const std::complex<float>* a,
                             const int* lda,
                             const std::complex<float>* x,
                             const int* incx,
                             const std::complex<float>* beta,
                             std::complex<float>* y,
                             const int* incy);
    void abacus_ilp64_zgemv_(const char* trans,
                             const int* m,
                             const int* n,
                             const std::complex<double>* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             const std::complex<double>* x,
                             const int* incx,
                             const std::complex<double>* beta,
                             std::complex<double>* y,
                             const int* incy);
    void abacus_ilp64_dsymv_(const char* uplo,
                             const int* n,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             const double* x,
                             const int* incx,
                             const double* beta,
                             double* y,
                             const int* incy);
    void abacus_ilp64_dger_(const int* m,
                            const int* n,
                            const double* alpha,
                            const double* x,
                            const int* incx,
                            const double* y,
                            const int* incy,
                            double* a,
                            const int* lda);
    void abacus_ilp64_zgerc_(const int* m,
                             const int* n,
                             const std::complex<double>* alpha,
                             const std::complex<double>* x,
                             const int* incx,
                             const std::complex<double>* y,
                             const int* incy,
                             std::complex<double>* a,
                             const int* lda);
    void abacus_ilp64_sgemm_(const char* transa,
                             const char* transb,
                             const int* m,
                             const int* n,
                             const int* k,
                             const float* alpha,
                             const float* a,
                             const int* lda,
                             const float* b,
                             const int* ldb,
                             const float* beta,
                             float* c,
                             const int* ldc);
    void abacus_ilp64_dgemm_(const char* transa,
                             const char* transb,
                             const int* m,
                             const int* n,
                             const int* k,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             const double* b,
                             const int* ldb,
                             const double* beta,
                             double* c,
                             const int* ldc);
    void abacus_ilp64_cgemm_(const char* transa,
                             const char* transb,
                             const int* m,
                             const int* n,
                             const int* k,
                             const std::complex<float>* alpha,
                             const std::complex<float>* a,
                             const int* lda,
                             const std::complex<float>* b,
                             const int* ldb,
                             const std::complex<float>* beta,
                             std::complex<float>* c,
                             const int* ldc);
    void abacus_ilp64_zgemm_(const char* transa,
                             const char* transb,
                             const int* m,
                             const int* n,
                             const int* k,
                             const std::complex<double>* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             const std::complex<double>* b,
                             const int* ldb,
                             const std::complex<double>* beta,
                             std::complex<double>* c,
                             const int* ldc);
    void abacus_ilp64_ssymm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const float* alpha,
                             const float* a,
                             const int* lda,
                             const float* b,
                             const int* ldb,
                             const float* beta,
                             float* c,
                             const int* ldc);
    void abacus_ilp64_dsymm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             const double* b,
                             const int* ldb,
                             const double* beta,
                             double* c,
                             const int* ldc);
    void abacus_ilp64_csymm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const std::complex<float>* alpha,
                             const std::complex<float>* a,
                             const int* lda,
                             const std::complex<float>* b,
                             const int* ldb,
                             const std::complex<float>* beta,
                             std::complex<float>* c,
                             const int* ldc);
    void abacus_ilp64_zsymm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const std::complex<double>* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             const std::complex<double>* b,
                             const int* ldb,
                             const std::complex<double>* beta,
                             std::complex<double>* c,
                             const int* ldc);
    void abacus_ilp64_chemm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const std::complex<float>* alpha,
                             const std::complex<float>* a,
                             const int* lda,
                             const std::complex<float>* b,
                             const int* ldb,
                             const std::complex<float>* beta,
                             std::complex<float>* c,
                             const int* ldc);
    void abacus_ilp64_zhemm_(const char* side,
                             const char* uplo,
                             const int* m,
                             const int* n,
                             const std::complex<double>* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             const std::complex<double>* b,
                             const int* ldb,
                             const std::complex<double>* beta,
                             std::complex<double>* c,
                             const int* ldc);
    void abacus_ilp64_dtrsm_(const char* side,
                             const char* uplo,
                             const char* transa,
                             const char* diag,
                             const int* m,
                             const int* n,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             double* b,
                             const int* ldb);
    void abacus_ilp64_ztrsm_(const char* side,
                             const char* uplo,
                             const char* transa,
                             const char* diag,
                             const int* m,
                             const int* n,
                             const std::complex<double>* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             std::complex<double>* b,
                             const int* ldb);
    void abacus_ilp64_cherk_(const char* uplo,
                             const char* trans,
                             const int* n,
                             const int* k,
                             const float* alpha,
                             const std::complex<float>* a,
                             const int* lda,
                             const float* beta,
                             std::complex<float>* c,
                             const int* ldc);
    void abacus_ilp64_zherk_(const char* uplo,
                             const char* trans,
                             const int* n,
                             const int* k,
                             const double* alpha,
                             const std::complex<double>* a,
                             const int* lda,
                             const double* beta,
                             std::complex<double>* c,
                             const int* ldc);
    void abacus_ilp64_dsyrk_(const char* uplo,
                             const char* trans,
                             const int* n,
                             const int* k,
                             const double* alpha,
                             const double* a,
                             const int* lda,
                             const double* beta,
                             double* c,
                             const int* ldc);
}

// Route the legacy int interface through the MKL integer-ABI adapters.
#define sscal_ abacus_ilp64_sscal_
#define dscal_ abacus_ilp64_dscal_
#define cscal_ abacus_ilp64_cscal_
#define zscal_ abacus_ilp64_zscal_
#define saxpy_ abacus_ilp64_saxpy_
#define daxpy_ abacus_ilp64_daxpy_
#define caxpy_ abacus_ilp64_caxpy_
#define zaxpy_ abacus_ilp64_zaxpy_
#define scopy_ abacus_ilp64_scopy_
#define dcopy_ abacus_ilp64_dcopy_
#define ccopy_ abacus_ilp64_ccopy_
#define zcopy_ abacus_ilp64_zcopy_
#define sdot_ abacus_ilp64_sdot_
#define ddot_ abacus_ilp64_ddot_
#define snrm2_ abacus_ilp64_snrm2_
#define dnrm2_ abacus_ilp64_dnrm2_
#define scnrm2_ abacus_ilp64_scnrm2_
#define dznrm2_ abacus_ilp64_dznrm2_
#define sgemv_ abacus_ilp64_sgemv_
#define dgemv_ abacus_ilp64_dgemv_
#define cgemv_ abacus_ilp64_cgemv_
#define zgemv_ abacus_ilp64_zgemv_
#define dsymv_ abacus_ilp64_dsymv_
#define dger_ abacus_ilp64_dger_
#define zgerc_ abacus_ilp64_zgerc_
#define sgemm_ abacus_ilp64_sgemm_
#define dgemm_ abacus_ilp64_dgemm_
#define cgemm_ abacus_ilp64_cgemm_
#define zgemm_ abacus_ilp64_zgemm_
#define ssymm_ abacus_ilp64_ssymm_
#define dsymm_ abacus_ilp64_dsymm_
#define csymm_ abacus_ilp64_csymm_
#define zsymm_ abacus_ilp64_zsymm_
#define chemm_ abacus_ilp64_chemm_
#define zhemm_ abacus_ilp64_zhemm_
#define dtrsm_ abacus_ilp64_dtrsm_
#define ztrsm_ abacus_ilp64_ztrsm_
#define cherk_ abacus_ilp64_cherk_
#define zherk_ abacus_ilp64_zherk_
#define dsyrk_ abacus_ilp64_dsyrk_

#endif
