#ifndef ABACUS_ILP64_BLACS_CONNECTOR_H
#define ABACUS_ILP64_BLACS_CONNECTOR_H

#include <complex>
#include <mpi.h>

extern "C"
{
    void abacus_ilp64_Cblacs_pinfo(int* myid, int* nprocs);
    void abacus_ilp64_Cblacs_get(int icontxt, int what, int* val);
    void abacus_ilp64_Cblacs_gridinfo(int icontxt, int* nprow, int* npcol, int* myprow, int* mypcol);
    void abacus_ilp64_Cblacs_gridinit(int* icontxt, char* layout, int nprow, int npcol);
    void abacus_ilp64_Cblacs_gridexit(int icontxt);
    void abacus_ilp64_Cblacs_exit(int icontxt);
    int abacus_ilp64_Cblacs_pnum(int icontxt, int prow, int pcol);
    void abacus_ilp64_Cblacs_pcoord(int icontxt, int pnum, int* prow, int* pcol);
    void abacus_ilp64_Cblacs_barrier(int icontxt, char* scope);
    int abacus_ilp64_Csys2blacs_handle(MPI_Comm sys_ctxt);
    MPI_Comm abacus_ilp64_Cblacs2sys_handle(int blacs_ctxt);
    void abacus_ilp64_Cigebs2d(int ctxt, char* scope, char* top, int m, int n, int* a, int lda);
    void abacus_ilp64_Cigebr2d(int ctxt, char* scope, char* top, int m, int n, int* a, int lda, int rsrc, int csrc);
    void abacus_ilp64_Csgebs2d(int ctxt, char* scope, char* top, int m, int n, float* a, int lda);
    void abacus_ilp64_Csgebr2d(int ctxt, char* scope, char* top, int m, int n, float* a, int lda, int rsrc, int csrc);
    void abacus_ilp64_Cdgebs2d(int ctxt, char* scope, char* top, int m, int n, double* a, int lda);
    void abacus_ilp64_Cdgebr2d(int ctxt, char* scope, char* top, int m, int n, double* a, int lda, int rsrc, int csrc);
    void abacus_ilp64_Ccgebs2d(int ctxt, char* scope, char* top, int m, int n, std::complex<float>* a, int lda);
    void abacus_ilp64_Ccgebr2d(int ctxt,
                               char* scope,
                               char* top,
                               int m,
                               int n,
                               std::complex<float>* a,
                               int lda,
                               int rsrc,
                               int csrc);
    void abacus_ilp64_Czgebs2d(int ctxt, char* scope, char* top, int m, int n, std::complex<double>* a, int lda);
    void abacus_ilp64_Czgebr2d(int ctxt,
                               char* scope,
                               char* top,
                               int m,
                               int n,
                               std::complex<double>* a,
                               int lda,
                               int rsrc,
                               int csrc);
    void abacus_ilp64_Cblacs_gridmap(int* context, int* map, int ld, int rows, int cols);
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
                               int cdest);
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
                               int cdest);
    void abacus_ilp64_Cdgsum2d(int context,
                               char* scope,
                               char* top,
                               int m,
                               int n,
                               double* a,
                               int lda,
                               int rdest,
                               int cdest);
}

// Route the legacy int interface through the MKL integer-ABI adapters.
#define Cblacs_pinfo abacus_ilp64_Cblacs_pinfo
#define Cblacs_get abacus_ilp64_Cblacs_get
#define Cblacs_gridinfo abacus_ilp64_Cblacs_gridinfo
#define Cblacs_gridinit abacus_ilp64_Cblacs_gridinit
#define Cblacs_gridexit abacus_ilp64_Cblacs_gridexit
#define Cblacs_exit abacus_ilp64_Cblacs_exit
#define Cblacs_pnum abacus_ilp64_Cblacs_pnum
#define Cblacs_pcoord abacus_ilp64_Cblacs_pcoord
#define Cblacs_barrier abacus_ilp64_Cblacs_barrier
#define Csys2blacs_handle abacus_ilp64_Csys2blacs_handle
#define Cblacs2sys_handle abacus_ilp64_Cblacs2sys_handle
#define Cigebs2d abacus_ilp64_Cigebs2d
#define Cigebr2d abacus_ilp64_Cigebr2d
#define Csgebs2d abacus_ilp64_Csgebs2d
#define Csgebr2d abacus_ilp64_Csgebr2d
#define Cdgebs2d abacus_ilp64_Cdgebs2d
#define Cdgebr2d abacus_ilp64_Cdgebr2d
#define Ccgebs2d abacus_ilp64_Ccgebs2d
#define Ccgebr2d abacus_ilp64_Ccgebr2d
#define Czgebs2d abacus_ilp64_Czgebs2d
#define Czgebr2d abacus_ilp64_Czgebr2d
#define Cblacs_gridmap abacus_ilp64_Cblacs_gridmap
#define Cigamx2d abacus_ilp64_Cigamx2d
#define Cdgamx2d abacus_ilp64_Cdgamx2d
#define Cdgsum2d abacus_ilp64_Cdgsum2d

#endif
