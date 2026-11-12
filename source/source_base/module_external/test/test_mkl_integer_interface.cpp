#include <type_traits>
#include <mpi.h>
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_container/base/third_party/blas.h"
#include "source_base/module_container/base/third_party/lapack.h"
#include "source_base/module_external/scalapack_connector.h"
#include <cmath>
#include <cstdlib>
#include <complex>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
void require(bool condition, const char* message)
{
    if (!condition)
    {
        throw std::runtime_error(message);
    }
}

void serial_algebra()
{
    const int n = 2;
    const char no = 'N';
    const double one = 1.0;
    const double zero = 0.0;
    const double a[] = {1, 2, 3, 4};
    double c[4] = {};
    dgemm_(&no, &no, &n, &n, &n, &one, a, &n, a, &n, &zero, c, &n);
    require(c[0] == 7 && c[1] == 10 && c[2] == 15 && c[3] == 22, "dgemm result");

    const int type = 1;
    const char vectors = 'V';
    const char upper = 'U';
    double h[] = {2, 0, 0, 6};
    double s[] = {1, 0, 0, 2};
    double w[2] = {};
    double work_query = 0;
    int query = -1;
    struct GuardedInteger
    {
        int value;
        int guard;
    };
    GuardedInteger iw = {0, 0x12345678};
    GuardedInteger info = {0, 0x23456789};
    dsygvd_(&type, &vectors, &upper, &n, h, &n, s, &n, w, &work_query, &query, &iw.value, &query, &info.value);
    require(info.value == 0 && iw.value > 0, "dsygvd workspace query");
    require(iw.guard == 0x12345678 && info.guard == 0x23456789, "integer output overwrite");
    const int lwork = static_cast<int>(work_query);
    const int liwork = iw.value;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsygvd_(&type, &vectors, &upper, &n, h, &n, s, &n, w, work.data(), &lwork, iwork.data(), &liwork, &info.value);
    require(info.value == 0 && std::abs(w[0] - 2) < 1e-12 && std::abs(w[1] - 3) < 1e-12, "generalized eigenvalues");
}

void communication(int context, int row, int col, int size, int rank)
{
    char scope[] = "A";
    char top[] = " ";
    const int sentinel = 0x13572468;
    int values[] = {0, 0, sentinel, 0, 0, sentinel};
    if (row == 0 && col == 0)
    {
        values[0] = 7;
        values[1] = std::numeric_limits<int>::min() + 1;
        values[3] = std::numeric_limits<int>::max();
        values[4] = -3;
        Cigebs2d(context, scope, top, 2, 2, values, 3);
    }
    else
    {
        Cigebr2d(context, scope, top, 2, 2, values, 3, 0, 0);
    }
    require(values[0] == 7 && values[1] == std::numeric_limits<int>::min() + 1
                && values[3] == std::numeric_limits<int>::max() && values[4] == -3,
            "integer broadcast payload");
    require(values[2] == sentinel && values[5] == sentinel, "broadcast padding");
    int maxima[] = {rank + 1, sentinel, 2 * rank + 1, sentinel};
    int rows[] = {-1, sentinel, -1, sentinel};
    int cols[] = {-1, sentinel, -1, sentinel};
    Cigamx2d(context, scope, top, 1, 2, maxima, 2, rows, cols, 2, -1, -1);
    require(maxima[0] == size && maxima[2] == 2 * size - 1, "integer max reduction");
    require(maxima[1] == sentinel && rows[1] == sentinel && cols[3] == sentinel, "reduction padding");
    require(Cblacs_pnum(context, rows[0], cols[0]) == size - 1, "reduction coordinates");
    double dmax[] = {static_cast<double>(rank + 1)};
    Cdgamx2d(context, scope, top, 1, 1, dmax, 1, rows, cols, 1, -1, -1);
    require(dmax[0] == size && Cblacs_pnum(context, rows[0], cols[0]) == size - 1, "double max reduction coordinates");
    Cigamx2d(context, scope, top, 1, 1, maxima, 1, nullptr, nullptr, -1, -1, -1);
    double sum = rank + 1;
    Cdgsum2d(context, scope, top, 1, 1, &sum, 1, -1, -1);
    require(sum == size * (size + 1) / 2, "double sum reduction");
}

int global_index(int local, int block, int process, int count)
{
    return (local / block * count + process) * block + local % block;
}

void distributed_algebra(int context, int row, int col, int rows, int cols)
{
    const int n = 4;
    const int block = 2;
    const int first = 1;
    const int zero = 0;
    const int local_rows = numroc_(&n, &block, &row, &zero, &rows);
    const int local_cols = numroc_(&n, &block, &col, &zero, &cols);
    const int lld = local_rows + 1;
    int desc[9] = {};
    int info = 0;
    descinit_(desc, &n, &n, &block, &block, &zero, &zero, &context, &lld, &info);
    require(info == 0, "descriptor initialization");
    std::vector<std::complex<double>> a(lld * local_cols);
    std::vector<std::complex<double>> z(a.size());
    for (int j = 0; j < local_cols; ++j)
    {
        for (int i = 0; i < local_rows; ++i)
        {
            const int gi = global_index(i, block, row, rows);
            const int gj = global_index(j, block, col, cols);
            a[j * lld + i] = gi == gj ? gi + 1 : 0;
        }
    }
    const std::vector<std::complex<double>> original = a;
    std::vector<double> w(n);
    const char vectors = 'V';
    const char upper = 'U';
    int query = -1;
    std::complex<double> work_query;
    double rwork_query = 0;
    int iwork_query = 0;
    pzheevd_(&vectors,
             &upper,
             &n,
             a.data(),
             &first,
             &first,
             desc,
             w.data(),
             z.data(),
             &first,
             &first,
             desc,
             &work_query,
             &query,
             &rwork_query,
             &query,
             &iwork_query,
             &query,
             &info);
    require(info == 0 && iwork_query > 0, "pzheevd workspace query");
    const int lwork = static_cast<int>(work_query.real());
    const int lrwork = static_cast<int>(rwork_query);
    std::vector<std::complex<double>> work(lwork);
    std::vector<double> rwork(lrwork);
    std::vector<int> iwork(iwork_query);
    pzheevd_(&vectors,
             &upper,
             &n,
             a.data(),
             &first,
             &first,
             desc,
             w.data(),
             z.data(),
             &first,
             &first,
             desc,
             work.data(),
             &lwork,
             rwork.data(),
             &lrwork,
             iwork.data(),
             &iwork_query,
             &info);
    require(info == 0, "pzheevd solve");
    for (int i = 0; i < n; ++i)
    {
        require(std::abs(w[i] - i - 1) < 1e-11, "distributed eigenvalues");
    }
    a = original;
    std::vector<std::complex<double>> vt(a.size());
    std::vector<double> svd_rwork(1 + 4 * n * n + 8 * n);
    pzgesvd_(&vectors,
             &vectors,
             &n,
             &n,
             a.data(),
             &first,
             &first,
             desc,
             w.data(),
             z.data(),
             &first,
             &first,
             desc,
             vt.data(),
             &first,
             &first,
             desc,
             &work_query,
             &query,
             svd_rwork.data(),
             &info);
    require(info == 0, "pzgesvd workspace query");
    const int svd_lwork = static_cast<int>(work_query.real());
    work.resize(svd_lwork);
    pzgesvd_(&vectors,
             &vectors,
             &n,
             &n,
             a.data(),
             &first,
             &first,
             desc,
             w.data(),
             z.data(),
             &first,
             &first,
             desc,
             vt.data(),
             &first,
             &first,
             desc,
             work.data(),
             &svd_lwork,
             svd_rwork.data(),
             &info);
    require(info == 0, "pzgesvd solve");
    for (int i = 0; i < n; ++i)
    {
        require(std::abs(w[i] - (n - i)) < 1e-11, "distributed singular values");
    }
    a = original;
    std::vector<int> pivots(local_rows + block);
    pzgetrf_(&n, &n, a.data(), &first, &first, desc, pivots.data(), &info);
    require(info == 0, "distributed LU");
    pzgetri_(&n, a.data(), &first, &first, desc, pivots.data(), &work_query, &query, &iwork_query, &query, &info);
    require(info == 0 && iwork_query > 0, "pzgetri workspace query");
    const int inverse_lwork = static_cast<int>(work_query.real());
    work.resize(inverse_lwork);
    iwork.resize(iwork_query);
    const std::vector<std::complex<double>> factors = a;
    int integer_query = 0;
    pzgetri_(&n, a.data(), &first, &first, desc, pivots.data(), work.data(), &inverse_lwork,
             &integer_query, &query, &info);
    require(info == 0 && integer_query == iwork_query && a == factors,
            "integer-only inverse workspace query changed matrix");
    const int expected_iwork = iwork_query;
    iwork_query = 0;
    pzgetri_(&n, a.data(), &first, &first, desc, pivots.data(), &work_query, &query,
             iwork.data(), &expected_iwork, &info);
    require(info == 0 && iwork[0] == expected_iwork && a == factors,
            "complex-only inverse workspace query");
    iwork_query = expected_iwork;
    pzgetri_(&n,
             a.data(),
             &first,
             &first,
             desc,
             pivots.data(),
             work.data(),
             &inverse_lwork,
             iwork.data(),
             &iwork_query,
             &info);
    require(info == 0, "distributed inverse");
    for (int j = 0; j < local_cols; ++j)
    {
        for (int i = 0; i < local_rows; ++i)
        {
            const int gi = global_index(i, block, row, rows);
            const int gj = global_index(j, block, col, cols);
            const double expected = gi == gj ? 1.0 / (gi + 1) : 0;
            require(std::abs(a[j * lld + i] - expected) < 1e-11, "inverse matrix values");
        }
    }

    const int dest_block = 1;
    const int dest_rows = numroc_(&n, &dest_block, &row, &zero, &rows);
    const int dest_cols = numroc_(&n, &dest_block, &col, &zero, &cols);
    const int dest_lld = dest_rows + 1;
    int dest_desc[9] = {};
    descinit_(dest_desc, &n, &n, &dest_block, &dest_block, &zero, &zero, &context, &dest_lld, &info);
    std::vector<int> integers(lld * local_cols, -777);
    std::vector<int> moved(dest_lld * dest_cols, -777);
    for (int j = 0; j < local_cols; ++j)
    {
        for (int i = 0; i < local_rows; ++i)
        {
            integers[j * lld + i] = 100 * global_index(i, block, row, rows) + global_index(j, block, col, cols);
        }
    }
    const int submatrix_size = n - 1;
    Cpigemr2d(submatrix_size, submatrix_size, integers.data(), 2, 2, desc, moved.data(), 1, 1, dest_desc, context);
    for (int j = 0; j < dest_cols; ++j)
    {
        for (int i = 0; i < dest_lld; ++i)
        {
            const int gi = global_index(i, dest_block, row, rows);
            const int gj = global_index(j, dest_block, col, cols);
            const bool copied = i < dest_rows && gi < n - 1 && gj < n - 1;
            const int expected = copied ? 100 * (gi + 1) + gj + 1 : -777;
            require(moved[j * dest_lld + i] == expected, "integer redistribution or padding");
        }
    }
}
} // namespace

int main()
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    try
    {
        serial_algebra();
        const int rows = size == 4 ? 2 : 1;
        const int cols = size / rows;
        int context = Csys2blacs_handle(MPI_COMM_WORLD);
        std::vector<int> mapping(size);
        for (int i = 0; i < size; ++i)
        {
            mapping[i] = i;
        }
        Cblacs_gridmap(&context, mapping.data(), rows, rows, cols);
        int myrow = 0;
        int mycol = 0;
        int actual_rows = 0;
        int actual_cols = 0;
        Cblacs_gridinfo(context, &actual_rows, &actual_cols, &myrow, &mycol);
        require(actual_rows == rows && actual_cols == cols, "BLACS grid mapping");
        communication(context, myrow, mycol, size, rank);
        distributed_algebra(context, myrow, mycol, rows, cols);
        Cblacs_gridexit(context);
        if (rank == 0)
        {
            std::cout << "MKL integer-interface regression passed on " << size << " ranks\n";
        }
    }
    catch (const std::exception& error)
    {
        std::cerr << "rank " << rank << ": " << error.what() << '\n';
        std::abort();
    }
    Cblacs_exit(0);
    return 0;
}
