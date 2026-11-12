#include "ilp64_blacs_connector.h"

#include <complex>
#include <mkl_types.h>
#include <vector>

#ifdef __MPI
#include <mpi.h>
#endif

static_assert(sizeof(MKL_INT) == 8, "ABACUS MKL ILP64 requires 8-byte MKL_INT");

extern "C"
{

    void abacus_mkl_Cblacs_gridmap(MKL_INT*, MKL_INT*, MKL_INT, MKL_INT, MKL_INT) __asm__("Cblacs_gridmap");
    void abacus_mkl_Cigamx2d(MKL_INT,
                             char*,
                             char*,
                             MKL_INT,
                             MKL_INT,
                             MKL_INT*,
                             MKL_INT,
                             MKL_INT*,
                             MKL_INT*,
                             MKL_INT,
                             MKL_INT,
                             MKL_INT) __asm__("Cigamx2d");
    void abacus_mkl_Cdgamx2d(MKL_INT,
                             char*,
                             char*,
                             MKL_INT,
                             MKL_INT,
                             double*,
                             MKL_INT,
                             MKL_INT*,
                             MKL_INT*,
                             MKL_INT,
                             MKL_INT,
                             MKL_INT) __asm__("Cdgamx2d");
    void abacus_mkl_Cdgsum2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, double*, MKL_INT, MKL_INT, MKL_INT) __asm__(
        "Cdgsum2d");

    void abacus_mkl_Cblacs_pinfo(MKL_INT*, MKL_INT*) __asm__("Cblacs_pinfo");
    void abacus_mkl_Cblacs_get(MKL_INT, MKL_INT, MKL_INT*) __asm__("Cblacs_get");
    void abacus_mkl_Cblacs_gridinfo(MKL_INT, MKL_INT*, MKL_INT*, MKL_INT*, MKL_INT*) __asm__("Cblacs_gridinfo");
    void abacus_mkl_Cblacs_gridinit(MKL_INT*, char*, MKL_INT, MKL_INT) __asm__("Cblacs_gridinit");
    void abacus_mkl_Cblacs_gridexit(MKL_INT) __asm__("Cblacs_gridexit");
    void abacus_mkl_Cblacs_exit(MKL_INT) __asm__("Cblacs_exit");
    MKL_INT abacus_mkl_Cblacs_pnum(MKL_INT, MKL_INT, MKL_INT) __asm__("Cblacs_pnum");
    void abacus_mkl_Cblacs_pcoord(MKL_INT, MKL_INT, MKL_INT*, MKL_INT*) __asm__("Cblacs_pcoord");
    void abacus_mkl_Cblacs_barrier(MKL_INT, char*) __asm__("Cblacs_barrier");

    void abacus_mkl_Cigebs2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, MKL_INT*, MKL_INT) __asm__("Cigebs2d");
    void abacus_mkl_Cigebr2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, MKL_INT*, MKL_INT, MKL_INT, MKL_INT) __asm__(
        "Cigebr2d");
    void abacus_mkl_Csgebs2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, float*, MKL_INT) __asm__("Csgebs2d");
    void abacus_mkl_Csgebr2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, float*, MKL_INT, MKL_INT, MKL_INT) __asm__(
        "Csgebr2d");
    void abacus_mkl_Cdgebs2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, double*, MKL_INT) __asm__("Cdgebs2d");
    void abacus_mkl_Cdgebr2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, double*, MKL_INT, MKL_INT, MKL_INT) __asm__(
        "Cdgebr2d");
    void abacus_mkl_Ccgebs2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, std::complex<float>*, MKL_INT) __asm__(
        "Ccgebs2d");
    void abacus_mkl_Ccgebr2d(MKL_INT,
                             char*,
                             char*,
                             MKL_INT,
                             MKL_INT,
                             std::complex<float>*,
                             MKL_INT,
                             MKL_INT,
                             MKL_INT) __asm__("Ccgebr2d");
    void abacus_mkl_Czgebs2d(MKL_INT, char*, char*, MKL_INT, MKL_INT, std::complex<double>*, MKL_INT) __asm__(
        "Czgebs2d");
    void abacus_mkl_Czgebr2d(MKL_INT,
                             char*,
                             char*,
                             MKL_INT,
                             MKL_INT,
                             std::complex<double>*,
                             MKL_INT,
                             MKL_INT,
                             MKL_INT) __asm__("Czgebr2d");

#ifdef __MPI
    MKL_INT abacus_mkl_Csys2blacs_handle(MPI_Comm) __asm__("Csys2blacs_handle");
    MPI_Comm abacus_mkl_Cblacs2sys_handle(MKL_INT) __asm__("Cblacs2sys_handle");
#endif
}

#ifdef __MPI

#endif

void abacus_ilp64_Cblacs_pinfo(int* myid, int* nprocs)
{
    MKL_INT myid64 = 0, nprocs64 = 0;
    abacus_mkl_Cblacs_pinfo(&myid64, &nprocs64);
    *myid = static_cast<int>(myid64);
    *nprocs = static_cast<int>(nprocs64);
}

void abacus_ilp64_Cblacs_get(int icontxt, int what, int* val)
{
    MKL_INT val64 = 0;
    abacus_mkl_Cblacs_get(static_cast<MKL_INT>(icontxt), static_cast<MKL_INT>(what), &val64);
    *val = static_cast<int>(val64);
}

void abacus_ilp64_Cblacs_gridinfo(int icontxt, int* nprow, int* npcol, int* myprow, int* mypcol)
{
    MKL_INT nprow64 = 0, npcol64 = 0, myprow64 = 0, mypcol64 = 0;
    abacus_mkl_Cblacs_gridinfo(static_cast<MKL_INT>(icontxt), &nprow64, &npcol64, &myprow64, &mypcol64);
    *nprow = static_cast<int>(nprow64);
    *npcol = static_cast<int>(npcol64);
    *myprow = static_cast<int>(myprow64);
    *mypcol = static_cast<int>(mypcol64);
}

void abacus_ilp64_Cblacs_gridinit(int* icontxt, char* layout, int nprow, int npcol)
{
    MKL_INT context64 = static_cast<MKL_INT>(*icontxt);
    abacus_mkl_Cblacs_gridinit(&context64, layout, static_cast<MKL_INT>(nprow), static_cast<MKL_INT>(npcol));
    *icontxt = static_cast<int>(context64);
}

void abacus_ilp64_Cblacs_gridexit(int icontxt)
{
    abacus_mkl_Cblacs_gridexit(static_cast<MKL_INT>(icontxt));
}

void abacus_ilp64_Cblacs_exit(int icontxt)
{
    abacus_mkl_Cblacs_exit(static_cast<MKL_INT>(icontxt));
}

int abacus_ilp64_Cblacs_pnum(int icontxt, int prow, int pcol)
{
    return static_cast<int>(
        abacus_mkl_Cblacs_pnum(static_cast<MKL_INT>(icontxt), static_cast<MKL_INT>(prow), static_cast<MKL_INT>(pcol)));
}

void abacus_ilp64_Cblacs_pcoord(int icontxt, int pnum, int* prow, int* pcol)
{
    MKL_INT prow64 = 0, pcol64 = 0;
    abacus_mkl_Cblacs_pcoord(static_cast<MKL_INT>(icontxt), static_cast<MKL_INT>(pnum), &prow64, &pcol64);
    *prow = static_cast<int>(prow64);
    *pcol = static_cast<int>(pcol64);
}

void abacus_ilp64_Cblacs_barrier(int icontxt, char* scope)
{
    abacus_mkl_Cblacs_barrier(static_cast<MKL_INT>(icontxt), scope);
}

int abacus_ilp64_Csys2blacs_handle(MPI_Comm sys_ctxt)
{
    return static_cast<int>(abacus_mkl_Csys2blacs_handle(sys_ctxt));
}

MPI_Comm abacus_ilp64_Cblacs2sys_handle(int blacs_ctxt)
{
    return abacus_mkl_Cblacs2sys_handle(static_cast<MKL_INT>(blacs_ctxt));
}

void abacus_ilp64_Cigebs2d(int ctxt, char* scope, char* top, int m, int n, int* a, int lda)
{
    // Integer payloads, not only dimensions, use MKL_INT in ILP64 BLACS.
    std::vector<MKL_INT> buffer(static_cast<std::size_t>(m) * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i)
            buffer[static_cast<std::size_t>(j) * m + i] = a[static_cast<std::size_t>(j) * lda + i];
    abacus_mkl_Cigebs2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        buffer.data(),
                        static_cast<MKL_INT>(m));
}

void abacus_ilp64_Cigebr2d(int ctxt, char* scope, char* top, int m, int n, int* a, int lda, int rsrc, int csrc)
{
    std::vector<MKL_INT> buffer(static_cast<std::size_t>(m) * n);
    abacus_mkl_Cigebr2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        buffer.data(),
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(rsrc),
                        static_cast<MKL_INT>(csrc));
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i)
            a[static_cast<std::size_t>(j) * lda + i] = static_cast<int>(buffer[static_cast<std::size_t>(j) * m + i]);
}

void abacus_ilp64_Csgebs2d(int ctxt, char* scope, char* top, int m, int n, float* a, int lda)
{
    abacus_mkl_Csgebs2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda));
}

void abacus_ilp64_Csgebr2d(int ctxt, char* scope, char* top, int m, int n, float* a, int lda, int rsrc, int csrc)
{
    abacus_mkl_Csgebr2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda),
                        static_cast<MKL_INT>(rsrc),
                        static_cast<MKL_INT>(csrc));
}

void abacus_ilp64_Cdgebs2d(int ctxt, char* scope, char* top, int m, int n, double* a, int lda)
{
    abacus_mkl_Cdgebs2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda));
}

void abacus_ilp64_Cdgebr2d(int ctxt, char* scope, char* top, int m, int n, double* a, int lda, int rsrc, int csrc)
{
    abacus_mkl_Cdgebr2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda),
                        static_cast<MKL_INT>(rsrc),
                        static_cast<MKL_INT>(csrc));
}

void abacus_ilp64_Ccgebs2d(int ctxt, char* scope, char* top, int m, int n, std::complex<float>* a, int lda)
{
    abacus_mkl_Ccgebs2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda));
}

void abacus_ilp64_Ccgebr2d(int ctxt,
                           char* scope,
                           char* top,
                           int m,
                           int n,
                           std::complex<float>* a,
                           int lda,
                           int rsrc,
                           int csrc)
{
    abacus_mkl_Ccgebr2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda),
                        static_cast<MKL_INT>(rsrc),
                        static_cast<MKL_INT>(csrc));
}

void abacus_ilp64_Czgebs2d(int ctxt, char* scope, char* top, int m, int n, std::complex<double>* a, int lda)
{
    abacus_mkl_Czgebs2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda));
}

void abacus_ilp64_Czgebr2d(int ctxt,
                           char* scope,
                           char* top,
                           int m,
                           int n,
                           std::complex<double>* a,
                           int lda,
                           int rsrc,
                           int csrc)
{
    abacus_mkl_Czgebr2d(static_cast<MKL_INT>(ctxt),
                        scope,
                        top,
                        static_cast<MKL_INT>(m),
                        static_cast<MKL_INT>(n),
                        a,
                        static_cast<MKL_INT>(lda),
                        static_cast<MKL_INT>(rsrc),
                        static_cast<MKL_INT>(csrc));
}

void abacus_ilp64_Cblacs_gridmap(int* context, int* map, int ld, int rows, int cols)
{
    MKL_INT context64 = *context;
    std::vector<MKL_INT> map64(static_cast<std::size_t>(ld) * cols);
    for (int j = 0; j < cols; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            map64[static_cast<std::size_t>(j) * ld + i] = map[static_cast<std::size_t>(j) * ld + i];
        }
    }
    abacus_mkl_Cblacs_gridmap(&context64, map64.data(), ld, rows, cols);
    *context = static_cast<int>(context64);
}

void abacus_ilp64_Cigamx2d(int context,
                           char* scope,
                           char* top,
                           int m,
                           int n,
                           int* a,
                           int lda,
                           int* ra,
                           int* ca,
                           int rcflag,
                           int rdest,
                           int cdest)
{
    std::vector<MKL_INT> a64(static_cast<std::size_t>(m) * n);
    const std::size_t coord_size = rcflag == -1 ? 0 : static_cast<std::size_t>(rcflag) * n;
    std::vector<MKL_INT> ra64(coord_size);
    std::vector<MKL_INT> ca64(coord_size);
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            a64[static_cast<std::size_t>(j) * m + i] = a[static_cast<std::size_t>(j) * lda + i];
        }
    }
    abacus_mkl_Cigamx2d(context, scope, top, m, n, a64.data(), m, ra64.data(), ca64.data(), rcflag, rdest, cdest);
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            a[static_cast<std::size_t>(j) * lda + i] = static_cast<int>(a64[static_cast<std::size_t>(j) * m + i]);
            if (rcflag != -1)
            {
                const std::size_t offset = static_cast<std::size_t>(j) * rcflag + i;
                ra[offset] = static_cast<int>(ra64[offset]);
                ca[offset] = static_cast<int>(ca64[offset]);
            }
        }
    }
}

void abacus_ilp64_Cdgamx2d(int context,
                           char* scope,
                           char* top,
                           int m,
                           int n,
                           double* a,
                           int lda,
                           int* ra,
                           int* ca,
                           int rcflag,
                           int rdest,
                           int cdest)
{
    const std::size_t coord_size = rcflag == -1 ? 0 : static_cast<std::size_t>(rcflag) * n;
    std::vector<MKL_INT> ra64(coord_size);
    std::vector<MKL_INT> ca64(coord_size);
    abacus_mkl_Cdgamx2d(context, scope, top, m, n, a, lda, ra64.data(), ca64.data(), rcflag, rdest, cdest);
    if (rcflag != -1)
    {
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < m; ++i)
            {
                const std::size_t offset = static_cast<std::size_t>(j) * rcflag + i;
                ra[offset] = static_cast<int>(ra64[offset]);
                ca[offset] = static_cast<int>(ca64[offset]);
            }
        }
    }
}

void abacus_ilp64_Cdgsum2d(int context, char* scope, char* top, int m, int n, double* a, int lda, int rdest, int cdest)
{
    abacus_mkl_Cdgsum2d(context, scope, top, m, n, a, lda, rdest, cdest);
}
