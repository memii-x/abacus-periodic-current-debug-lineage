#include "norm_psi.h"

#include "source_base/global_function.h" // ModuleBase::GlobalFunc::ZEROS
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/timer.h"

#ifdef __CUBLASMP
#include "kernels/cuda/norm_psi_kernel.cuh"
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace module_rt
{
bool should_verify_lowdin_post(const int istep, const int frequency)
{
    return frequency > 0 && istep > 0 && istep % frequency == 0;
}

int active_band_count(const ModuleBase::matrix& occupations,
                      const int ik,
                      const int total_bands,
                      const double zero_tolerance)
{
    if (ik < 0 || ik >= occupations.nr || total_bands <= 0
        || total_bands > occupations.nc || zero_tolerance < 0.0)
    {
        throw std::invalid_argument("invalid occupation matrix dimensions");
    }

    int active_bands = 0;
    for (int iband = 0; iband < total_bands; ++iband)
    {
        if (std::abs(occupations(ik, iband)) > zero_tolerance)
        {
            active_bands = iband + 1;
        }
    }
    return active_bands;
}

#ifdef __MPI

inline int globalIndex(int localindex, int nblk, int nprocs, int myproc)
{
    int iblock = 0, gIndex = 0;
    iblock = localindex / nblk;
    gIndex = (iblock * nprocs + myproc) * nblk + localindex % nblk;
    return gIndex;
}

namespace
{
int local_matrix_rows(const Parallel_Orbitals* pv,
                      const int nband,
                      const int* descriptor)
{
    const int row_source = descriptor[6];
    const int process_row = pv->get_coord_row();
    return numroc_(&nband,
                   &descriptor[4],
                   &process_row,
                   &row_source,
                   &pv->dim0);
}

int local_matrix_cols(const Parallel_Orbitals* pv,
                      const int nband,
                      const int* descriptor)
{
    const int col_source = descriptor[7];
    const int process_col = pv->get_coord_col();
    return numroc_(&nband,
                   &descriptor[5],
                   &process_col,
                   &col_source,
                   &pv->dim1);
}

std::size_t local_matrix_size(const Parallel_Orbitals* pv,
                              const int nband,
                              const int* descriptor)
{
    return static_cast<std::size_t>(std::max(1, descriptor[8]))
           * static_cast<std::size_t>(std::max(1,
                                               local_matrix_cols(pv,
                                                                 nband,
                                                                 descriptor)));
}

std::array<int, 9> make_metric_descriptor(const Parallel_Orbitals* pv,
                                          const int nband)
{
    std::array<int, 9> descriptor{};
    int rows = nband;
    int cols = nband;
    int row_block = pv->desc_Eij[4];
    int col_block = pv->desc_Eij[5];
    int row_source = pv->desc_Eij[6];
    int col_source = pv->desc_Eij[7];
    int context = pv->desc_Eij[1];
    int leading_dimension = std::max(1,
                                     local_matrix_rows(pv,
                                                       nband,
                                                       pv->desc_Eij));
    int info = 0;
    descinit_(descriptor.data(),
              &rows,
              &cols,
              &row_block,
              &col_block,
              &row_source,
              &col_source,
              &context,
              &leading_dimension,
              &info);
    if (info != 0)
    {
        throw std::runtime_error("failed to initialize active Loewdin descriptor");
    }
    return descriptor;
}

double communicator_max(const double local_value, const MPI_Comm communicator)
{
    double global_value = 0.0;
    MPI_Allreduce(&local_value, &global_value, 1, MPI_DOUBLE, MPI_MAX, communicator);
    return global_value;
}

double communicator_min(const double local_value, const MPI_Comm communicator)
{
    double global_value = 0.0;
    MPI_Allreduce(&local_value, &global_value, 1, MPI_DOUBLE, MPI_MIN, communicator);
    return global_value;
}

int communicator_max(const int local_value, const MPI_Comm communicator)
{
    int global_value = 0;
    MPI_Allreduce(&local_value, &global_value, 1, MPI_INT, MPI_MAX, communicator);
    return global_value;
}

struct LowdinCaptureHeader
{
    char magic[8];
    std::int32_t version;
    std::int64_t call_index;
    std::int32_t nband;
    std::int32_t nprow;
    std::int32_t npcol;
    std::int32_t myrow;
    std::int32_t mycol;
    std::int32_t local_rows;
    std::int32_t local_cols;
    std::int32_t leading_dimension;
    std::int32_t descriptor[9];
    std::uint64_t storage_size;
};

struct FullNormCaptureHeader
{
    char magic[8];
    std::int32_t version;
    std::int64_t call_index;
    std::int32_t nband;
    std::int32_t nlocal;
    std::int32_t nprow;
    std::int32_t npcol;
    std::int32_t myrow;
    std::int32_t mycol;
    std::int32_t descriptor[9];
    std::int32_t wfc_descriptor[9];
    std::int32_t metric_descriptor[9];
    std::uint64_t overlap_size;
    std::uint64_t psi_size;
};

void capture_full_norm_input(const Parallel_Orbitals* pv,
                             const std::complex<double>* overlap,
                             const std::complex<double>* psi,
                             const int nband,
                             const int nlocal,
                             const int* metric_descriptor,
                             const MPI_Comm communicator)
{
    static std::int64_t call_index = 0;
    static bool initialized = false;
    static std::int64_t capture_count = 0;
    static std::ofstream stream;

    if (!initialized)
    {
        initialized = true;
        const char* directory = std::getenv("ABACUS_FULL_NORM_CAPTURE_DIR");
        const char* count_text = std::getenv("ABACUS_FULL_NORM_CAPTURE_COUNT");
        capture_count = count_text == nullptr ? 0 : std::atoll(count_text);

        int rank = 0;
        MPI_Comm_rank(communicator, &rank);
        int local_open_failed = 0;
        if (capture_count > 0 && directory != nullptr && directory[0] != '\0')
        {
            char path[1024];
            std::snprintf(path,
                          sizeof(path),
                          "%s/full_norm_rank%05d.bin",
                          directory,
                          rank);
            stream.open(path, std::ios::binary | std::ios::out | std::ios::trunc);
            local_open_failed = stream ? 0 : 1;
        }
        else if (capture_count > 0)
        {
            local_open_failed = 1;
        }
        if (communicator_max(local_open_failed, communicator) != 0)
        {
            throw std::runtime_error("failed to open full norm_psi capture file");
        }
    }

    if (call_index < capture_count)
    {
        FullNormCaptureHeader header{};
        const char magic[8] = {'A', 'B', 'L', 'N', 'R', 'M', '1', '\0'};
        std::copy(magic, magic + 8, header.magic);
        header.version = 1;
        header.call_index = call_index;
        header.nband = nband;
        header.nlocal = nlocal;
        header.nprow = pv->dim0;
        header.npcol = pv->dim1;
        header.myrow = pv->get_coord_row();
        header.mycol = pv->get_coord_col();
        std::copy(pv->desc, pv->desc + 9, header.descriptor);
        std::copy(pv->desc_wfc, pv->desc_wfc + 9, header.wfc_descriptor);
        std::copy(metric_descriptor,
                  metric_descriptor + 9,
                  header.metric_descriptor);
        header.overlap_size = static_cast<std::uint64_t>(pv->nloc);
        header.psi_size = static_cast<std::uint64_t>(pv->nloc_wfc);
        stream.write(reinterpret_cast<const char*>(&header), sizeof(header));
        stream.write(reinterpret_cast<const char*>(overlap),
                     static_cast<std::streamsize>(pv->nloc
                                                  * sizeof(std::complex<double>)));
        stream.write(reinterpret_cast<const char*>(psi),
                     static_cast<std::streamsize>(pv->nloc_wfc
                                                  * sizeof(std::complex<double>)));
        if ((call_index + 1) % 16 == 0 || call_index + 1 == capture_count)
        {
            stream.flush();
        }
        if (!stream)
        {
            throw std::runtime_error("failed to write full norm_psi capture file");
        }
    }
    ++call_index;
}

void capture_distributed_lowdin_metric(
    const Parallel_Orbitals* pv,
    const std::vector<std::complex<double>>& metric,
    const int nband,
    const int local_rows,
    const int local_cols,
    const int leading_dimension,
    const int* descriptor,
    const MPI_Comm communicator)
{
    static std::int64_t call_index = 0;
    static bool initialized = false;
    static std::int64_t capture_count = 0;
    static std::ofstream stream;

    if (!initialized)
    {
        initialized = true;
        const char* directory = std::getenv("ABACUS_LOWDIN_CAPTURE_DIR");
        const char* count_text = std::getenv("ABACUS_LOWDIN_CAPTURE_COUNT");
        capture_count = count_text == nullptr ? 0 : std::atoll(count_text);

        int rank = 0;
        MPI_Comm_rank(communicator, &rank);
        int local_open_failed = 0;
        if (capture_count > 0 && directory != nullptr && directory[0] != '\0')
        {
            char path[1024];
            std::snprintf(path,
                          sizeof(path),
                          "%s/metric_rank%05d.bin",
                          directory,
                          rank);
            stream.open(path, std::ios::binary | std::ios::out | std::ios::trunc);
            local_open_failed = stream ? 0 : 1;
        }
        else if (capture_count > 0)
        {
            local_open_failed = 1;
        }
        if (communicator_max(local_open_failed, communicator) != 0)
        {
            throw std::runtime_error("failed to open distributed Lowdin capture file");
        }
    }

    if (call_index < capture_count)
    {
        LowdinCaptureHeader header{};
        const char magic[8] = {'A', 'B', 'L', 'M', 'E', 'T', '1', '\0'};
        std::copy(magic, magic + 8, header.magic);
        header.version = 1;
        header.call_index = call_index;
        header.nband = nband;
        header.nprow = pv->dim0;
        header.npcol = pv->dim1;
        header.myrow = pv->get_coord_row();
        header.mycol = pv->get_coord_col();
        header.local_rows = local_rows;
        header.local_cols = local_cols;
        header.leading_dimension = leading_dimension;
        std::copy(descriptor, descriptor + 9, header.descriptor);
        header.storage_size = static_cast<std::uint64_t>(metric.size());
        stream.write(reinterpret_cast<const char*>(&header), sizeof(header));
        stream.write(reinterpret_cast<const char*>(metric.data()),
                     static_cast<std::streamsize>(metric.size()
                                                  * sizeof(std::complex<double>)));
        if ((call_index + 1) % 32 == 0 || call_index + 1 == capture_count)
        {
            stream.flush();
        }
        if (!stream)
        {
            throw std::runtime_error("failed to write distributed Lowdin capture file");
        }
    }
    ++call_index;
}
} // namespace

LowdinStats build_lowdin_transform(std::vector<std::complex<double>>& metric,
                                   const int nband,
                                   const double eigenvalue_floor)
{
    if (nband <= 0 || metric.size() != static_cast<std::size_t>(nband * nband))
    {
        throw std::runtime_error("invalid Loewdin metric dimensions");
    }

    LowdinStats stats;
    stats.valid = true;
    stats.active_bands_min = nband;
    stats.active_bands_max = nband;
    stats.total_bands = nband;

    // Explicitly Hermitize M before diagonalization. The anti-Hermitian part
    // is roundoff from the distributed GEMMs, not part of the metric.
    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            const std::complex<double> value
                = 0.5 * (metric[j * nband + i] + std::conj(metric[i * nband + j]));
            metric[j * nband + i] = value;
            metric[i * nband + j] = std::conj(value);
        }
    }

    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i < nband; ++i)
        {
            const std::complex<double> value = metric[j * nband + i];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                throw std::runtime_error("non-finite element in Loewdin metric");
            }
            if (i == j)
            {
                stats.pre_max_diag_deviation
                    = std::max(stats.pre_max_diag_deviation,
                               std::abs(value - std::complex<double>(1.0, 0.0)));
            }
            else
            {
                stats.pre_max_offdiag = std::max(stats.pre_max_offdiag, std::abs(value));
            }
        }
    }

    std::vector<double> eigenvalues(nband);
    const int lwork = std::max(1, 2 * nband - 1);
    std::vector<std::complex<double>> work(lwork);
    std::vector<double> rwork(std::max(1, 3 * nband - 2));
    int info = 0;
    const char jobz = 'V';
    const char uplo = 'U';
    zheev_(&jobz,
           &uplo,
           &nband,
           metric.data(),
           &nband,
           eigenvalues.data(),
           work.data(),
           &lwork,
           rwork.data(),
           &info);
    if (info != 0)
    {
        throw std::runtime_error("zheev failed while building Loewdin transform");
    }

    stats.lambda_min = eigenvalues.front();
    stats.lambda_max = eigenvalues.back();
    if (!std::isfinite(stats.lambda_min) || !std::isfinite(stats.lambda_max)
        || stats.lambda_min <= eigenvalue_floor)
    {
        throw std::runtime_error("Loewdin metric is not positive definite above the safety floor");
    }

    // zheev stores eigenvectors as columns of metric. Construct
    // X = U diag(lambda^-1/2) U^dagger in column-major storage.
    std::vector<std::complex<double>> transform(nband * nband, {0.0, 0.0});
    for (int j = 0; j < nband; ++j)
    {
        for (int i = 0; i < nband; ++i)
        {
            std::complex<double> value = 0.0;
            for (int k = 0; k < nband; ++k)
            {
                value += metric[k * nband + i] * (1.0 / std::sqrt(eigenvalues[k]))
                         * std::conj(metric[k * nband + j]);
            }
            transform[j * nband + i] = value;
            const std::complex<double> identity = (i == j) ? 1.0 : 0.0;
            stats.max_transform_deviation
                = std::max(stats.max_transform_deviation, std::abs(value - identity));
        }
    }
    metric.swap(transform);
    return stats;
}

LowdinStats build_distributed_lowdin_transform(
    const Parallel_Orbitals* pv,
    std::vector<std::complex<double>>& metric,
    const int nband,
    const double eigenvalue_floor,
    const int* metric_descriptor)
{
    if (pv == nullptr)
    {
        throw std::runtime_error("invalid distributed Loewdin metric dimensions");
    }

    const MPI_Comm communicator = pv->comm();
    const int* descriptor
        = metric_descriptor == nullptr ? pv->desc_Eij : metric_descriptor;
    const int local_invalid_dimensions
        = nband <= 0
          || metric.size() < local_matrix_size(pv, nband, descriptor);
    if (communicator_max(local_invalid_dimensions, communicator) != 0)
    {
        throw std::runtime_error("invalid distributed Loewdin metric dimensions");
    }
    const int local_rows = local_matrix_rows(pv, nband, descriptor);
    const int local_cols = local_matrix_cols(pv, nband, descriptor);
    const int leading_dimension = descriptor[8];
    const std::size_t storage_size = local_matrix_size(pv, nband, descriptor);
    const std::complex<double> zero(0.0, 0.0);
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> half(0.5, 0.0);

    // Remove the roundoff-level anti-Hermitian part without redistributing M.
    std::vector<std::complex<double>> hermitian_adjoint(storage_size, zero);
    ScalapackConnector::tranc(nband,
                              nband,
                              one,
                              metric.data(),
                              1,
                              1,
                              descriptor,
                              zero,
                              hermitian_adjoint.data(),
                              1,
                              1,
                              descriptor);
    ScalapackConnector::geadd('N',
                              nband,
                              nband,
                              half,
                              metric.data(),
                              1,
                              1,
                              descriptor,
                              half,
                              hermitian_adjoint.data(),
                              1,
                              1,
                              descriptor);
    metric.swap(hermitian_adjoint);

    capture_distributed_lowdin_metric(pv,
                                      metric,
                                      nband,
                                      local_rows,
                                      local_cols,
                                      leading_dimension,
                                      descriptor,
                                      communicator);

    LowdinStats stats;
    stats.valid = true;
    stats.active_bands_min = nband;
    stats.active_bands_max = nband;
    stats.total_bands = nband;
    double local_diag_deviation = 0.0;
    double local_offdiag = 0.0;
    int local_non_finite = 0;
    for (int local_col = 0; local_col < local_cols; ++local_col)
    {
        const int global_col = globalIndex(local_col,
                                           descriptor[5],
                                           pv->dim1,
                                           pv->get_coord_col());
        if (global_col >= nband)
        {
            continue;
        }
        for (int local_row = 0; local_row < local_rows; ++local_row)
        {
            const int global_row = globalIndex(local_row,
                                               descriptor[4],
                                               pv->dim0,
                                               pv->get_coord_row());
            if (global_row >= nband)
            {
                continue;
            }
            const std::complex<double> value
                = metric[local_col * leading_dimension + local_row];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                local_non_finite = 1;
                continue;
            }
            if (global_row == global_col)
            {
                local_diag_deviation
                    = std::max(local_diag_deviation, std::abs(value - one));
            }
            else
            {
                local_offdiag = std::max(local_offdiag, std::abs(value));
            }
        }
    }
    if (communicator_max(local_non_finite, communicator) != 0)
    {
        throw std::runtime_error("non-finite element in distributed Loewdin metric");
    }
    stats.pre_max_diag_deviation = communicator_max(local_diag_deviation, communicator);
    stats.pre_max_offdiag = communicator_max(local_offdiag, communicator);

    std::vector<double> eigenvalues(nband, 0.0);
    std::vector<std::complex<double>> eigenvectors(storage_size, zero);
    std::complex<double> work_query(0.0, 0.0);
    double rwork_query = 0.0;
    int iwork_query = 0;
    int lwork = -1;
    int lrwork = -1;
    int liwork = -1;
    int info = 0;
    ScalapackConnector::heevd('V',
                              'U',
                              nband,
                              metric.data(),
                              1,
                              1,
                              descriptor,
                              eigenvalues.data(),
                              eigenvectors.data(),
                              1,
                              1,
                              descriptor,
                              &work_query,
                              lwork,
                              &rwork_query,
                              lrwork,
                              &iwork_query,
                              liwork,
                              &info);

    int local_query_failed = info != 0 || !std::isfinite(work_query.real())
                             || !std::isfinite(rwork_query) || work_query.real() < 1.0
                             || rwork_query < 1.0 || iwork_query < 1;
    if (communicator_max(local_query_failed, communicator) != 0)
    {
        throw std::runtime_error("PZHEEVD workspace query failed");
    }

    lwork = std::max(1, static_cast<int>(std::ceil(work_query.real())));
    lrwork = std::max(1, static_cast<int>(std::ceil(rwork_query)));
    liwork = std::max(1, iwork_query);
    std::vector<std::complex<double>> work(lwork, zero);
    std::vector<double> rwork(lrwork, 0.0);
    std::vector<int> iwork(liwork, 0);
    ScalapackConnector::heevd('V',
                              'U',
                              nband,
                              metric.data(),
                              1,
                              1,
                              descriptor,
                              eigenvalues.data(),
                              eigenvectors.data(),
                              1,
                              1,
                              descriptor,
                              work.data(),
                              lwork,
                              rwork.data(),
                              lrwork,
                              iwork.data(),
                              liwork,
                              &info);
    if (communicator_max(info != 0, communicator) != 0)
    {
        throw std::runtime_error("PZHEEVD failed while building distributed Loewdin transform");
    }

    int local_bad_eigenvalue = 0;
    for (int iband = 0; iband < nband; ++iband)
    {
        if (!std::isfinite(eigenvalues[iband]) || eigenvalues[iband] <= eigenvalue_floor)
        {
            local_bad_eigenvalue = 1;
        }
    }
    if (communicator_max(local_bad_eigenvalue, communicator) != 0)
    {
        throw std::runtime_error("distributed Loewdin metric is not positive definite above the safety floor");
    }
    stats.lambda_min = communicator_min(eigenvalues.front(), communicator);
    stats.lambda_max = communicator_max(eigenvalues.back(), communicator);

    // X = (U Lambda^{-1/2}) U^dagger. Each process scales only the
    // eigenvector columns it owns in the existing block-cyclic layout.
    std::vector<std::complex<double>> scaled_eigenvectors(eigenvectors);
    for (int local_col = 0; local_col < local_cols; ++local_col)
    {
        const int global_col = globalIndex(local_col,
                                           descriptor[5],
                                           pv->dim1,
                                           pv->get_coord_col());
        if (global_col >= nband)
        {
            continue;
        }
        const double scale = 1.0 / std::sqrt(eigenvalues[global_col]);
        for (int local_row = 0; local_row < local_rows; ++local_row)
        {
            scaled_eigenvectors[local_col * leading_dimension + local_row] *= scale;
        }
    }

    std::fill(metric.begin(), metric.end(), zero);
    ScalapackConnector::gemm('N',
                             'C',
                             nband,
                             nband,
                             nband,
                             one,
                             scaled_eigenvectors.data(),
                             1,
                             1,
                             descriptor,
                             eigenvectors.data(),
                             1,
                             1,
                             descriptor,
                             zero,
                             metric.data(),
                             1,
                             1,
                             descriptor);

    double local_transform_deviation = 0.0;
    int local_non_finite_transform = 0;
    for (int local_col = 0; local_col < local_cols; ++local_col)
    {
        const int global_col = globalIndex(local_col,
                                           descriptor[5],
                                           pv->dim1,
                                           pv->get_coord_col());
        if (global_col >= nband)
        {
            continue;
        }
        for (int local_row = 0; local_row < local_rows; ++local_row)
        {
            const int global_row = globalIndex(local_row,
                                               descriptor[4],
                                               pv->dim0,
                                               pv->get_coord_row());
            if (global_row >= nband)
            {
                continue;
            }
            const std::complex<double> value
                = metric[local_col * leading_dimension + local_row];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                local_non_finite_transform = 1;
                continue;
            }
            const std::complex<double> identity
                = global_row == global_col ? one : zero;
            local_transform_deviation
                = std::max(local_transform_deviation, std::abs(value - identity));
        }
    }
    if (communicator_max(local_non_finite_transform, communicator) != 0)
    {
        throw std::runtime_error("non-finite distributed Loewdin transform");
    }
    stats.max_transform_deviation
        = communicator_max(local_transform_deviation, communicator);
    return stats;
}

PsiMetric measure_psi_metric(const Parallel_Orbitals* pv,
                             const int nband,
                             const int nlocal,
                             const std::complex<double>* overlap,
                             const std::complex<double>* psi_k,
                             const std::vector<bool>& initial_occupied)
{
    assert(pv->nloc_wfc > 0 && pv->nloc > 0);
    assert(initial_occupied.size() >= static_cast<std::size_t>(nband));

    std::complex<double>* overlap_psi = new std::complex<double>[pv->nloc_wfc];
    ModuleBase::GlobalFunc::ZEROS(overlap_psi, pv->nloc_wfc);

    const int metric_local_rows = local_matrix_rows(pv, nband, pv->desc_Eij);
    const int metric_local_cols = local_matrix_cols(pv, nband, pv->desc_Eij);
    const int metric_leading_dimension = pv->desc_Eij[8];
    std::vector<std::complex<double>> metric(local_matrix_size(pv,
                                                               nband,
                                                               pv->desc_Eij),
                                             std::complex<double>(0.0, 0.0));

    ScalapackConnector::gemm('N',
                             'N',
                             nlocal,
                             nband,
                             nlocal,
                             1.0,
                             overlap,
                             1,
                             1,
                             pv->desc,
                             psi_k,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                             overlap_psi,
                             1,
                             1,
                             pv->desc_wfc);

    ScalapackConnector::gemm('C',
                             'N',
                             nband,
                             nband,
                             nlocal,
                             1.0,
                             psi_k,
                             1,
                             1,
                             pv->desc_wfc,
                             overlap_psi,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                             metric.data(),
                             1,
                             1,
                             pv->desc_Eij);

    PsiMetric result;
    double trace_real = 0.0;
    double trace_imag = 0.0;
    int local_non_finite = 0;
    for (int j = 0; j < metric_local_cols; ++j)
    {
        const int global_col
            = globalIndex(j, pv->desc_Eij[5], pv->dim1, pv->get_coord_col());
        if (global_col >= nband)
        {
            continue;
        }
        for (int i = 0; i < metric_local_rows; ++i)
        {
            const int global_row
                = globalIndex(i, pv->desc_Eij[4], pv->dim0, pv->get_coord_row());
            if (global_row >= nband)
            {
                continue;
            }
            const std::complex<double> value
                = metric[j * metric_leading_dimension + i];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                local_non_finite = 1;
                continue;
            }
            if (global_row == global_col)
            {
                result.max_diag_deviation
                    = std::max(result.max_diag_deviation, std::abs(value - std::complex<double>(1.0, 0.0)));
                trace_real += value.real();
                trace_imag += value.imag();
            }
            else
            {
                result.max_offdiag = std::max(result.max_offdiag, std::abs(value));
                const bool row_occupied = initial_occupied[global_row];
                const bool col_occupied = initial_occupied[global_col];
                if (row_occupied && col_occupied)
                {
                    result.max_offdiag_initial_occ_oo
                        = std::max(result.max_offdiag_initial_occ_oo, std::abs(value));
                }
                else if (row_occupied || col_occupied)
                {
                    result.max_offdiag_initial_occ_ou
                        = std::max(result.max_offdiag_initial_occ_ou, std::abs(value));
                }
                else
                {
                    result.max_offdiag_zero_weight_uu
                        = std::max(result.max_offdiag_zero_weight_uu, std::abs(value));
                }
            }
        }
    }

    result.max_diag_deviation
        = communicator_max(result.max_diag_deviation, pv->comm());
    result.max_offdiag = communicator_max(result.max_offdiag, pv->comm());
    result.max_offdiag_initial_occ_oo
        = communicator_max(result.max_offdiag_initial_occ_oo, pv->comm());
    result.max_offdiag_initial_occ_ou
        = communicator_max(result.max_offdiag_initial_occ_ou, pv->comm());
    result.max_offdiag_zero_weight_uu
        = communicator_max(result.max_offdiag_zero_weight_uu, pv->comm());
    double trace_values[2] = {trace_real, trace_imag};
    double trace_sums[2] = {0.0, 0.0};
    MPI_Allreduce(trace_values, trace_sums, 2, MPI_DOUBLE, MPI_SUM, pv->comm());
    result.trace_real_deviation = trace_sums[0] - nband;
    result.trace_imag = trace_sums[1];
    if (communicator_max(local_non_finite, pv->comm()) != 0)
    {
        const double infinity = std::numeric_limits<double>::infinity();
        result.max_diag_deviation = infinity;
        result.max_offdiag = infinity;
        result.max_offdiag_initial_occ_oo = infinity;
        result.max_offdiag_initial_occ_ou = infinity;
        result.max_offdiag_zero_weight_uu = infinity;
        result.trace_real_deviation = infinity;
        result.trace_imag = infinity;
    }

    delete[] overlap_psi;
    return result;
}

LowdinStats norm_psi(const Parallel_Orbitals* pv,
                     const int nband,
                     const int nlocal,
                     const std::complex<double>* Stmp,
                     std::complex<double>* psi_k,
                     std::ofstream& ofs_running,
                     const int print_matrix,
                     const bool verify_full_post)
{
    const auto time_start = std::chrono::steady_clock::now();
    assert(pv->nloc_wfc > 0 && pv->nloc > 0);

    std::complex<double>* tmp1 = new std::complex<double>[pv->nloc_wfc];
    ModuleBase::GlobalFunc::ZEROS(tmp1, pv->nloc_wfc);

    const std::array<int, 9> metric_descriptor
        = make_metric_descriptor(pv, nband);
    const int metric_local_rows
        = local_matrix_rows(pv, nband, metric_descriptor.data());
    const int metric_local_cols
        = local_matrix_cols(pv, nband, metric_descriptor.data());
    const int metric_leading_dimension = metric_descriptor[8];
    capture_full_norm_input(pv,
                            Stmp,
                            psi_k,
                            nband,
                            nlocal,
                            metric_descriptor.data(),
                            pv->comm());
    std::vector<std::complex<double>> Cij(local_matrix_size(pv,
                                                            nband,
                                                            metric_descriptor.data()),
                                          std::complex<double>(0.0, 0.0));

    ScalapackConnector::gemm('N',
                             'N',
                             nlocal,
                             nband,
                             nlocal,
                             1.0,
                             Stmp,
                             1,
                             1,
                             pv->desc,
                             psi_k,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                             tmp1,
                             1,
                             1,
                             pv->desc_wfc);

    ScalapackConnector::gemm('C',
                             'N',
                             nband,
                             nband,
                             nlocal,
                             1.0,
                             psi_k,
                             1,
                             1,
                             pv->desc_wfc,
                             tmp1,
                             1,
                             1,
                             pv->desc_wfc,
                             0.0,
                             Cij.data(),
                             1,
                             1,
                             metric_descriptor.data());

    if (print_matrix)
    {
        ofs_running << "original Cij :" << std::endl;
        for (int i = 0; i < metric_local_cols; i++)
        {
            const int in = i * metric_leading_dimension;
            for (int j = 0; j < metric_local_rows; j++)
            {
                double aa = Cij[in + j].real();
                double bb = Cij[in + j].imag();
                if (std::abs(aa) < 1e-8)
                {
                    aa = 0.0;
                }
                if (std::abs(bb) < 1e-8)
                {
                    bb = 0.0;
                }
                ofs_running << aa << "+" << bb << "i ";
            }
            ofs_running << std::endl;
        }
        ofs_running << std::endl;
    }

    LowdinStats stats;
    try
    {
        stats = build_distributed_lowdin_transform(pv,
                                                   Cij,
                                                   nband,
                                                   1.0e-12,
                                                   metric_descriptor.data());
    }
    catch (const std::exception& error)
    {
        int communicator_rank = 0;
        MPI_Comm_rank(pv->comm(), &communicator_rank);
        if (communicator_rank == 0)
        {
            ofs_running << "Loewdin orthonormalization failed: " << error.what()
                        << std::endl;
        }
        ModuleBase::WARNING_QUIT("module_rt::norm_psi",
                                 "active-subspace Loewdin orthonormalization failed");
    }

    BlasConnector::copy(pv->nloc_wfc, psi_k, 1, tmp1, 1);

    ScalapackConnector::gemm('N',
                             'N',
                             nlocal,
                             nband,
                             nband,
                             1.0,
                             tmp1,
                             1,
                             1,
                             pv->desc_wfc,
                             Cij.data(),
                             1,
                             1,
                             metric_descriptor.data(),
                             0.0,
                             psi_k,
                             1,
                             1,
                             pv->desc_wfc);

    int local_non_finite_psi = 0;
    for (long index = 0; index < pv->nloc_wfc; ++index)
    {
        if (!std::isfinite(psi_k[index].real()) || !std::isfinite(psi_k[index].imag()))
        {
            local_non_finite_psi = 1;
            break;
        }
    }
    if (communicator_max(local_non_finite_psi, pv->comm()) != 0)
    {
        ModuleBase::WARNING_QUIT("module_rt::norm_psi",
                                 "non-finite wave function after Loewdin transform");
    }

    stats.full_post_verified = verify_full_post;
    if (verify_full_post)
    {
        const std::vector<bool> all_bands(nband, true);
        const PsiMetric post_metric
            = measure_psi_metric(pv, nband, nlocal, Stmp, psi_k, all_bands);
        stats.post_max_diag_deviation = post_metric.max_diag_deviation;
        stats.post_max_offdiag = post_metric.max_offdiag;
        if (stats.post_max_diag_deviation > 1.0e-10 || stats.post_max_offdiag > 1.0e-10)
        {
            ModuleBase::WARNING_QUIT("module_rt::norm_psi",
                                     "post-Loewdin active metric verification exceeded 1e-10");
        }
    }

    if (print_matrix)
    {
        ofs_running << " Cij:" << std::endl;
        for (int i = 0; i < metric_local_cols; i++)
        {
            const int in = i * metric_leading_dimension;
            for (int j = 0; j < metric_local_rows; j++)
            {
                ofs_running << Cij[in + j].real() << "+" << Cij[in + j].imag() << "i ";
            }
            ofs_running << std::endl;
        }
        ofs_running << std::endl;
        ofs_running << std::endl;
        ofs_running << " psi_k:" << std::endl;
        for (int i = 0; i < pv->ncol_bands; i++)
        {
            const int in = i * pv->ncol;
            for (int j = 0; j < pv->ncol; j++)
            {
                double aa = psi_k[in + j].real();
                double bb = psi_k[in + j].imag();
                if (std::abs(aa) < 1e-8)
                {
                    aa = 0.0;
                }
                if (std::abs(bb) < 1e-8)
                {
                    bb = 0.0;
                }
                ofs_running << aa << "+" << bb << "i ";
            }
            ofs_running << std::endl;
        }
        ofs_running << std::endl;
        ofs_running << " psi_k before normalization:" << std::endl;
        for (int i = 0; i < pv->ncol_bands; i++)
        {
            const int in = i * pv->ncol;
            for (int j = 0; j < pv->ncol; j++)
            {
                double aa = tmp1[in + j].real();
                double bb = tmp1[in + j].imag();
                if (std::abs(aa) < 1e-8)
                {
                    aa = 0.0;
                }
                if (std::abs(bb) < 1e-8)
                {
                    bb = 0.0;
                }
                ofs_running << aa << "+" << bb << "i ";
            }
            ofs_running << std::endl;
        }
        ofs_running << std::endl;
        ofs_running << std::endl;
    }

    delete[] tmp1;
    stats.elapsed_seconds
        = std::chrono::duration<double>(std::chrono::steady_clock::now() - time_start).count();
    return stats;
}

void norm_psi_tensor(const Parallel_Orbitals* pv,
                     const int nband,
                     const int nlocal,
                     const ct::Tensor& Stmp,
                     ct::Tensor& psi_k,
                     std::ofstream& ofs_running,
                     const int print_matrix,
                     CublasMpResources& cublas_res)
{
#ifdef __CUBLASMP
    if (!cublas_res.is_initialized || cublas_res.cublasmp_grid == nullptr)
    {
        return;
    }

    void* d_S = static_cast<void*>(const_cast<std::complex<double>*>(Stmp.data<std::complex<double>>()));
    void* d_Psi = static_cast<void*>(psi_k.data<std::complex<double>>());
    int64_t psi_elems = psi_k.NumElements();

    ct::Tensor Tmp1_gpu(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, ct::TensorShape({psi_elems}));
    void* d_Tmp1 = static_cast<void*>(Tmp1_gpu.data<std::complex<double>>());

    int64_t cij_elems = pv->nloc;
    ct::Tensor Cij_gpu(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, ct::TensorShape({cij_elems}));
    void* d_Cij = static_cast<void*>(Cij_gpu.data<std::complex<double>>());

    cudaMemsetAsync(d_Cij, 0, cij_elems * sizeof(std::complex<double>), cublas_res.stream);

    std::complex<double> alpha = {1.0, 0.0};
    std::complex<double> beta = {0.0, 0.0};

    cublasMpMatrixDescriptor_t desc_S, desc_Psi, desc_Cij;

    cublasMpMatrixDescriptorCreate(nlocal,
                                   nlocal,
                                   pv->desc[4],
                                   pv->desc[5],
                                   0,
                                   0,
                                   pv->desc[8],
                                   CUDA_C_64F,
                                   cublas_res.cublasmp_grid,
                                   &desc_S);

    cublasMpMatrixDescriptorCreate(nlocal,
                                   nband,
                                   pv->desc_wfc[4],
                                   pv->desc_wfc[5],
                                   0,
                                   0,
                                   pv->desc_wfc[8],
                                   CUDA_C_64F,
                                   cublas_res.cublasmp_grid,
                                   &desc_Psi);

    cublasMpMatrixDescriptorCreate(nband,
                                   nband,
                                   pv->desc_Eij[4],
                                   pv->desc_Eij[5],
                                   0,
                                   0,
                                   pv->desc_Eij[8],
                                   CUDA_C_64F,
                                   cublas_res.cublasmp_grid,
                                   &desc_Cij);

    size_t ws_dev = 0, ws_host = 0;
    void *d_work = nullptr, *h_work = nullptr;

    // GEMM 1: S * Psi -> Tmp1
    cublasMpGemm_bufferSize(cublas_res.cublasmp_handle,
                            CUBLAS_OP_N,
                            CUBLAS_OP_N,
                            nlocal,
                            nband,
                            nlocal,
                            &alpha,
                            d_S,
                            1,
                            1,
                            desc_S,
                            d_Psi,
                            1,
                            1,
                            desc_Psi,
                            &beta,
                            d_Tmp1,
                            1,
                            1,
                            desc_Psi,
                            CUBLAS_COMPUTE_64F,
                            &ws_dev,
                            &ws_host);

    cudaMallocAsync(&d_work, ws_dev, cublas_res.stream);
    h_work = malloc(ws_host);

    cublasMpGemm(cublas_res.cublasmp_handle,
                 CUBLAS_OP_N,
                 CUBLAS_OP_N,
                 nlocal,
                 nband,
                 nlocal,
                 &alpha,
                 d_S,
                 1,
                 1,
                 desc_S,
                 d_Psi,
                 1,
                 1,
                 desc_Psi,
                 &beta,
                 d_Tmp1,
                 1,
                 1,
                 desc_Psi,
                 CUBLAS_COMPUTE_64F,
                 d_work,
                 ws_dev,
                 h_work,
                 ws_host);

    cudaFreeAsync(d_work, cublas_res.stream);
    free(h_work);

    // GEMM 2: Psi^H * Tmp1 -> Cij
    cublasMpGemm_bufferSize(cublas_res.cublasmp_handle,
                            CUBLAS_OP_C,
                            CUBLAS_OP_N,
                            nband,
                            nband,
                            nlocal,
                            &alpha,
                            d_Psi,
                            1,
                            1,
                            desc_Psi,
                            d_Tmp1,
                            1,
                            1,
                            desc_Psi,
                            &beta,
                            d_Cij,
                            1,
                            1,
                            desc_Cij,
                            CUBLAS_COMPUTE_64F,
                            &ws_dev,
                            &ws_host);

    cudaMallocAsync(&d_work, ws_dev, cublas_res.stream);
    h_work = malloc(ws_host);

    cublasMpGemm(cublas_res.cublasmp_handle,
                 CUBLAS_OP_C,
                 CUBLAS_OP_N,
                 nband,
                 nband,
                 nlocal,
                 &alpha,
                 d_Psi,
                 1,
                 1,
                 desc_Psi,
                 d_Tmp1,
                 1,
                 1,
                 desc_Psi,
                 &beta,
                 d_Cij,
                 1,
                 1,
                 desc_Cij,
                 CUBLAS_COMPUTE_64F,
                 d_work,
                 ws_dev,
                 h_work,
                 ws_host);

    cudaFreeAsync(d_work, cublas_res.stream);
    free(h_work);

    // Launch GPU In-place Normalization using the C++ wrapper
    module_rt::gpu::launch_normalize_cij_kernel(reinterpret_cast<cuDoubleComplex*>(d_Cij),
                                                pv->desc_Eij[8],
                                                pv->nloc,
                                                pv->desc_Eij[4],
                                                pv->dim0,
                                                pv->dim1,
                                                pv->get_coord_row(),
                                                pv->get_coord_col(),
                                                nband,
                                                cublas_res.stream);

    // GEMM 3: Tmp1 * Cij -> Psi
    cudaMemcpyAsync(d_Tmp1,
                    d_Psi,
                    psi_elems * sizeof(std::complex<double>),
                    cudaMemcpyDeviceToDevice,
                    cublas_res.stream);

    cublasMpGemm_bufferSize(cublas_res.cublasmp_handle,
                            CUBLAS_OP_N,
                            CUBLAS_OP_N,
                            nlocal,
                            nband,
                            nband,
                            &alpha,
                            d_Tmp1,
                            1,
                            1,
                            desc_Psi,
                            d_Cij,
                            1,
                            1,
                            desc_Cij,
                            &beta,
                            d_Psi,
                            1,
                            1,
                            desc_Psi,
                            CUBLAS_COMPUTE_64F,
                            &ws_dev,
                            &ws_host);

    cudaMallocAsync(&d_work, ws_dev, cublas_res.stream);
    h_work = malloc(ws_host);

    cublasMpGemm(cublas_res.cublasmp_handle,
                 CUBLAS_OP_N,
                 CUBLAS_OP_N,
                 nlocal,
                 nband,
                 nband,
                 &alpha,
                 d_Tmp1,
                 1,
                 1,
                 desc_Psi,
                 d_Cij,
                 1,
                 1,
                 desc_Cij,
                 &beta,
                 d_Psi,
                 1,
                 1,
                 desc_Psi,
                 CUBLAS_COMPUTE_64F,
                 d_work,
                 ws_dev,
                 h_work,
                 ws_host);

    cudaStreamSynchronize(cublas_res.stream);

    cublasMpMatrixDescriptorDestroy(desc_S);
    cublasMpMatrixDescriptorDestroy(desc_Psi);
    cublasMpMatrixDescriptorDestroy(desc_Cij);

    cudaFreeAsync(d_work, cublas_res.stream);
    free(h_work);
#endif // __CUBLASMP
}

template <typename Device>
void norm_psi_tensor_lapack(const Parallel_Orbitals* pv,
                            const int nband,
                            const int nlocal,
                            const ct::Tensor& Stmp,
                            ct::Tensor& psi_k,
                            std::ofstream& ofs_running,
                            const int print_matrix)
{
    // ct_device_type = ct::DeviceType::CpuDevice or ct::DeviceType::GpuDevice
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    // ct_Device = ct::DEVICE_CPU or ct::DEVICE_GPU
    using ct_Device = typename ct::PsiToContainer<Device>::type;

    // Create Tensor objects for temporary data
    ct::Tensor tmp1(
        ct::DataType::DT_COMPLEX_DOUBLE,
        ct_device_type,
        ct::TensorShape({nlocal * nband})); // tmp1 shape: nlocal * nband (under 2D block cyclic is pv->nloc_wfc)
    tmp1.zero();

    ct::Tensor Cij(ct::DataType::DT_COMPLEX_DOUBLE,
                   ct_device_type,
                   ct::TensorShape({nlocal * nlocal})); // Cij shape: nlocal * nlocal
    Cij.zero();

    std::complex<double> alpha = {1.0, 0.0};
    std::complex<double> beta = {0.0, 0.0};

    // Perform matrix multiplication: tmp1 = Stmp * psi_k
    ct::kernels::blas_gemm<std::complex<double>, ct_Device>()('N',
                                                              'N',
                                                              nlocal,
                                                              nband,
                                                              nlocal,
                                                              &alpha,
                                                              Stmp.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of Stmp
                                                              psi_k.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of psi_k
                                                              &beta,
                                                              tmp1.data<std::complex<double>>(),
                                                              nlocal); // Leading dimension of tmp1

    // Perform matrix multiplication: Cij = psi_k^dagger * tmp1
    ct::kernels::blas_gemm<std::complex<double>, ct_Device>()('C',
                                                              'N',
                                                              nband,
                                                              nband,
                                                              nlocal,
                                                              &alpha,
                                                              psi_k.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of psi_k
                                                              tmp1.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of tmp1
                                                              &beta,
                                                              Cij.data<std::complex<double>>(),
                                                              nlocal); // Leading dimension of Cij

    // Normalize Cij: set diagonal elements to 1/sqrt(Cij[i][i]), off-diagonal elements to 0
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        // Step 1: Copy Cij from GPU to CPU
        ct::Tensor Cij_cpu = Cij.to_device<ct::DEVICE_CPU>();

        // Step 2: Perform normalization on CPU
        for (int i = 0; i < nband; ++i)
        {
            const int in = i * nlocal;
            for (int j = 0; j < nband; ++j)
            {
                if (i == j)
                {
                    Cij_cpu.data<std::complex<double>>()[in + j]
                        = {1.0 / sqrt(Cij_cpu.data<std::complex<double>>()[in + j].real()), 0.0};
                }
                else
                {
                    Cij_cpu.data<std::complex<double>>()[in + j] = {0.0, 0.0};
                }
            }
        }

        // Step 3: Copy normalized Cij back to GPU
        Cij = Cij_cpu.to_device<ct_Device>();
    }
    else
    {
        // CPU implementation
        for (int i = 0; i < nband; ++i)
        {
            const int in = i * nlocal;
            for (int j = 0; j < nband; ++j)
            {
                if (i == j)
                {
                    Cij.data<std::complex<double>>()[in + j]
                        = {1.0 / sqrt(Cij.data<std::complex<double>>()[in + j].real()), 0.0};
                }
                else
                {
                    Cij.data<std::complex<double>>()[in + j] = {0.0, 0.0};
                }
            }
        }
    }

    // Copy psi_k to tmp1 (using deep copy)
    // tmp1.CopyFrom(psi_k); // Does not work because this will cause tmp1 and psi_k to share the same data
    tmp1 = psi_k; // operator= overload for Tensor class

    // Perform matrix multiplication: psi_k = tmp1 * Cij
    ct::kernels::blas_gemm<std::complex<double>, ct_Device>()('N',
                                                              'N',
                                                              nlocal,
                                                              nband,
                                                              nband,
                                                              &alpha,
                                                              tmp1.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of tmp1
                                                              Cij.data<std::complex<double>>(),
                                                              nlocal, // Leading dimension of Cij
                                                              &beta,
                                                              psi_k.data<std::complex<double>>(),
                                                              nlocal); // Leading dimension of psi_k
}

// Explicit instantiation of template functions
template void norm_psi_tensor_lapack<base_device::DEVICE_CPU>(const Parallel_Orbitals* pv,
                                                              const int nband,
                                                              const int nlocal,
                                                              const ct::Tensor& Stmp,
                                                              ct::Tensor& psi_k,
                                                              std::ofstream& ofs_running,
                                                              const int print_matrix);
#if ((defined __CUDA) /* || (defined __ROCM) */)
template void norm_psi_tensor_lapack<base_device::DEVICE_GPU>(const Parallel_Orbitals* pv,
                                                              const int nband,
                                                              const int nlocal,
                                                              const ct::Tensor& Stmp,
                                                              ct::Tensor& psi_k,
                                                              std::ofstream& ofs_running,
                                                              const int print_matrix);
#endif // __CUDA
#endif // __MPI
} // namespace module_rt
