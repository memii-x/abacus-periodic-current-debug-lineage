#ifndef ABACUS_ILP64_LAPACK_CONNECTOR_H
#define ABACUS_ILP64_LAPACK_CONNECTOR_H

#include <complex>

extern "C"
{
    void abacus_ilp64_dsygvd_(const int* itype,
                              const char* jobz,
                              const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              double* b,
                              const int* ldb,
                              double* w,
                              double* work,
                              const int* lwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_chegvd_(const int* itype,
                              const char* jobz,
                              const char* uplo,
                              const int* n,
                              std::complex<float>* a,
                              const int* lda,
                              std::complex<float>* b,
                              const int* ldb,
                              float* w,
                              std::complex<float>* work,
                              const int* lwork,
                              float* rwork,
                              const int* lrwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_zhegvd_(const int* itype,
                              const char* jobz,
                              const char* uplo,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              std::complex<double>* b,
                              const int* ldb,
                              double* w,
                              std::complex<double>* work,
                              const int* lwork,
                              double* rwork,
                              const int* lrwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_dsyevx_(const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              const double* vl,
                              const double* vu,
                              const int* il,
                              const int* iu,
                              const double* abstol,
                              int* m,
                              double* w,
                              double* z,
                              const int* ldz,
                              double* work,
                              const int* lwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_cheevx_(const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              std::complex<float>* a,
                              const int* lda,
                              const float* vl,
                              const float* vu,
                              const int* il,
                              const int* iu,
                              const float* abstol,
                              int* m,
                              float* w,
                              std::complex<float>* z,
                              const int* ldz,
                              std::complex<float>* work,
                              const int* lwork,
                              float* rwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_zheevx_(const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              const double* vl,
                              const double* vu,
                              const int* il,
                              const int* iu,
                              const double* abstol,
                              int* m,
                              double* w,
                              std::complex<double>* z,
                              const int* ldz,
                              std::complex<double>* work,
                              const int* lwork,
                              double* rwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_dsygvx_(const int* itype,
                              const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              double* b,
                              const int* ldb,
                              const double* vl,
                              const double* vu,
                              const int* il,
                              const int* iu,
                              const double* abstol,
                              int* m,
                              double* w,
                              double* z,
                              const int* ldz,
                              double* work,
                              const int* lwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_chegvx_(const int* itype,
                              const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              std::complex<float>* a,
                              const int* lda,
                              std::complex<float>* b,
                              const int* ldb,
                              const float* vl,
                              const float* vu,
                              const int* il,
                              const int* iu,
                              const float* abstol,
                              int* m,
                              float* w,
                              std::complex<float>* z,
                              const int* ldz,
                              std::complex<float>* work,
                              const int* lwork,
                              float* rwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_zhegvx_(const int* itype,
                              const char* jobz,
                              const char* range,
                              const char* uplo,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              std::complex<double>* b,
                              const int* ldb,
                              const double* vl,
                              const double* vu,
                              const int* il,
                              const int* iu,
                              const double* abstol,
                              int* m,
                              double* w,
                              std::complex<double>* z,
                              const int* ldz,
                              std::complex<double>* work,
                              const int* lwork,
                              double* rwork,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_dsygv_(const int* itype,
                             const char* jobz,
                             const char* uplo,
                             const int* n,
                             double* a,
                             const int* lda,
                             double* b,
                             const int* ldb,
                             double* w,
                             double* work,
                             const int* lwork,
                             int* info);
    void abacus_ilp64_chegv_(const int* itype,
                             const char* jobz,
                             const char* uplo,
                             const int* n,
                             std::complex<float>* a,
                             const int* lda,
                             std::complex<float>* b,
                             const int* ldb,
                             float* w,
                             std::complex<float>* work,
                             const int* lwork,
                             float* rwork,
                             int* info);
    void abacus_ilp64_zhegv_(const int* itype,
                             const char* jobz,
                             const char* uplo,
                             const int* n,
                             std::complex<double>* a,
                             const int* lda,
                             std::complex<double>* b,
                             const int* ldb,
                             double* w,
                             std::complex<double>* work,
                             const int* lwork,
                             double* rwork,
                             int* info);
    void abacus_ilp64_ssyev_(const char* jobz,
                             const char* uplo,
                             const int* n,
                             float* a,
                             const int* lda,
                             float* w,
                             float* work,
                             const int* lwork,
                             int* info);
    void abacus_ilp64_dsyev_(const char* jobz,
                             const char* uplo,
                             const int* n,
                             double* a,
                             const int* lda,
                             double* w,
                             double* work,
                             const int* lwork,
                             int* info);
    void abacus_ilp64_cheev_(const char* jobz,
                             const char* uplo,
                             const int* n,
                             std::complex<float>* a,
                             const int* lda,
                             float* w,
                             std::complex<float>* work,
                             const int* lwork,
                             float* rwork,
                             int* info);
    void abacus_ilp64_zheev_(const char* jobz,
                             const char* uplo,
                             const int* n,
                             std::complex<double>* a,
                             const int* lda,
                             double* w,
                             std::complex<double>* work,
                             const int* lwork,
                             double* rwork,
                             int* info);
    void abacus_ilp64_ssyevd_(const char* jobz,
                              const char* uplo,
                              const int* n,
                              float* a,
                              const int* lda,
                              float* w,
                              float* work,
                              const int* lwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_dsyevd_(const char* jobz,
                              const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              double* w,
                              double* work,
                              const int* lwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_cheevd_(const char* jobz,
                              const char* uplo,
                              const int* n,
                              std::complex<float>* a,
                              const int* lda,
                              float* w,
                              std::complex<float>* work,
                              const int* lwork,
                              float* rwork,
                              const int* lrwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_zheevd_(const char* jobz,
                              const char* uplo,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              double* w,
                              std::complex<double>* work,
                              const int* lwork,
                              double* rwork,
                              const int* lrwork,
                              int* iwork,
                              const int* liwork,
                              int* info);
    void abacus_ilp64_dgeev_(const char* jobvl,
                             const char* jobvr,
                             const int* n,
                             double* a,
                             const int* lda,
                             double* wr,
                             double* wi,
                             double* vl,
                             const int* ldvl,
                             double* vr,
                             const int* ldvr,
                             double* work,
                             const int* lwork,
                             int* info);
    void abacus_ilp64_zgeev_(const char* jobvl,
                             const char* jobvr,
                             const int* n,
                             std::complex<double>* a,
                             const int* lda,
                             std::complex<double>* w,
                             std::complex<double>* vl,
                             const int* ldvl,
                             std::complex<double>* vr,
                             const int* ldvr,
                             std::complex<double>* work,
                             const int* lwork,
                             double* rwork,
                             int* info);
    void abacus_ilp64_dgetrf_(const int* m, const int* n, double* a, const int* lda, int* ipiv, int* info);
    void abacus_ilp64_dgetri_(const int* n,
                              double* a,
                              const int* lda,
                              const int* ipiv,
                              double* work,
                              const int* lwork,
                              int* info);
    void abacus_ilp64_dsytrf_(const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              int* ipiv,
                              double* work,
                              const int* lwork,
                              int* info);
    void abacus_ilp64_dsytri_(const char* uplo,
                              const int* n,
                              double* a,
                              const int* lda,
                              const int* ipiv,
                              double* work,
                              int* info);
    void abacus_ilp64_spotrf_(const char* uplo, const int* n, float* a, const int* lda, int* info);
    void abacus_ilp64_dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void abacus_ilp64_cpotrf_(const char* uplo, const int* n, std::complex<float>* a, const int* lda, int* info);
    void abacus_ilp64_zpotrf_(const char* uplo, const int* n, std::complex<double>* a, const int* lda, int* info);
    void abacus_ilp64_spotri_(const char* uplo, const int* n, float* a, const int* lda, int* info);
    void abacus_ilp64_dpotri_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void abacus_ilp64_cpotri_(const char* uplo, const int* n, std::complex<float>* a, const int* lda, int* info);
    void abacus_ilp64_zpotri_(const char* uplo, const int* n, std::complex<double>* a, const int* lda, int* info);
    void abacus_ilp64_zgetrf_(const int* m,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              int* ipiv,
                              int* info);
    void abacus_ilp64_zgetri_(const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              const int* ipiv,
                              std::complex<double>* work,
                              const int* lwork,
                              int* info);
    void abacus_ilp64_dsterf_(const int* n, double* d, double* e, int* info);
    void abacus_ilp64_dstein_(const int* n,
                              const double* d,
                              const double* e,
                              const int* m,
                              const double* w,
                              const int* iblock,
                              const int* isplit,
                              double* z,
                              const int* ldz,
                              double* work,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_zstein_(const int* n,
                              const double* d,
                              const double* e,
                              const int* m,
                              const double* w,
                              const int* iblock,
                              const int* isplit,
                              std::complex<double>* z,
                              const int* ldz,
                              double* work,
                              int* iwork,
                              int* ifail,
                              int* info);
    void abacus_ilp64_dpotf2_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void abacus_ilp64_zpotf2_(const char* uplo, const int* n, std::complex<double>* a, const int* lda, int* info);
    void abacus_ilp64_dgtsv_(const int* n,
                             const int* nrhs,
                             double* dl,
                             double* d,
                             double* du,
                             double* b,
                             const int* ldb,
                             int* info);
    void abacus_ilp64_dsysv_(const char* uplo,
                             const int* n,
                             const int* nrhs,
                             double* a,
                             const int* lda,
                             int* ipiv,
                             double* b,
                             const int* ldb,
                             double* work,
                             const int* lwork,
                             int* info);
    double abacus_ilp64_dlange_(const char* norm,
                                const int* m,
                                const int* n,
                                const double* A,
                                const int* lda,
                                double* work);
    double abacus_ilp64_zlange_(const char* norm,
                                const int* m,
                                const int* n,
                                const std::complex<double>* A,
                                const int* lda,
                                double* work);
    void abacus_ilp64_strtri_(const char* uplo, const char* diag, const int* n, float* a, const int* lda, int* info);
    void abacus_ilp64_dtrtri_(const char* uplo, const char* diag, const int* n, double* a, const int* lda, int* info);
    void abacus_ilp64_ctrtri_(const char* uplo,
                              const char* diag,
                              const int* n,
                              std::complex<float>* a,
                              const int* lda,
                              int* info);
    void abacus_ilp64_ztrtri_(const char* uplo,
                              const char* diag,
                              const int* n,
                              std::complex<double>* a,
                              const int* lda,
                              int* info);
}

// Route the legacy int interface through the MKL integer-ABI adapters.
#define dsygvd_ abacus_ilp64_dsygvd_
#define chegvd_ abacus_ilp64_chegvd_
#define zhegvd_ abacus_ilp64_zhegvd_
#define dsyevx_ abacus_ilp64_dsyevx_
#define cheevx_ abacus_ilp64_cheevx_
#define zheevx_ abacus_ilp64_zheevx_
#define dsygvx_ abacus_ilp64_dsygvx_
#define chegvx_ abacus_ilp64_chegvx_
#define zhegvx_ abacus_ilp64_zhegvx_
#define dsygv_ abacus_ilp64_dsygv_
#define chegv_ abacus_ilp64_chegv_
#define zhegv_ abacus_ilp64_zhegv_
#define ssyev_ abacus_ilp64_ssyev_
#define dsyev_ abacus_ilp64_dsyev_
#define cheev_ abacus_ilp64_cheev_
#define zheev_ abacus_ilp64_zheev_
#define ssyevd_ abacus_ilp64_ssyevd_
#define dsyevd_ abacus_ilp64_dsyevd_
#define cheevd_ abacus_ilp64_cheevd_
#define zheevd_ abacus_ilp64_zheevd_
#define dgeev_ abacus_ilp64_dgeev_
#define zgeev_ abacus_ilp64_zgeev_
#define dgetrf_ abacus_ilp64_dgetrf_
#define dgetri_ abacus_ilp64_dgetri_
#define dsytrf_ abacus_ilp64_dsytrf_
#define dsytri_ abacus_ilp64_dsytri_
#define spotrf_ abacus_ilp64_spotrf_
#define dpotrf_ abacus_ilp64_dpotrf_
#define cpotrf_ abacus_ilp64_cpotrf_
#define zpotrf_ abacus_ilp64_zpotrf_
#define spotri_ abacus_ilp64_spotri_
#define dpotri_ abacus_ilp64_dpotri_
#define cpotri_ abacus_ilp64_cpotri_
#define zpotri_ abacus_ilp64_zpotri_
#define zgetrf_ abacus_ilp64_zgetrf_
#define zgetri_ abacus_ilp64_zgetri_
#define strtri_ abacus_ilp64_strtri_
#define dtrtri_ abacus_ilp64_dtrtri_
#define ctrtri_ abacus_ilp64_ctrtri_
#define ztrtri_ abacus_ilp64_ztrtri_
#define dsterf_ abacus_ilp64_dsterf_
#define dstein_ abacus_ilp64_dstein_
#define zstein_ abacus_ilp64_zstein_
#define dpotf2_ abacus_ilp64_dpotf2_
#define zpotf2_ abacus_ilp64_zpotf2_
#define dgtsv_ abacus_ilp64_dgtsv_
#define dsysv_ abacus_ilp64_dsysv_
#define dlange_ abacus_ilp64_dlange_
#define zlange_ abacus_ilp64_zlange_

#endif
